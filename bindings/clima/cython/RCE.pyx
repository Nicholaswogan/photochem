from dataclasses import dataclass, field, replace
from collections import namedtuple

RCESample = namedtuple("RCESample", "step pseudo_time dt T_surf flux_error top_imbalance")

# Read the Fortran defaults once, before the dataclass constructor is generated.
cdef int _rce_max_steps
cdef double _rce_flux_atol, _rce_dt_initial, _rce_jacobian_eps, _rce_max_dlnp
cdef double _rce_dt_growth, _rce_dt_reduction, _rce_max_temperature_change, _rce_max_temperature_error
cdef double _rce_thermal_atol, _rce_flux_rtol
cdef cbool _rce_full_jacobian
wa_pxd.clima_rce_defaults(&_rce_max_steps, &_rce_flux_atol, &_rce_dt_initial,
                          &_rce_jacobian_eps, &_rce_max_dlnp, &_rce_dt_growth,
                          &_rce_dt_reduction, &_rce_max_temperature_change, &_rce_max_temperature_error,
                          &_rce_thermal_atol, &_rce_full_jacobian, &_rce_flux_rtol)


@dataclass
class RCEOptions:
  """Options copied when a new integration starts. Fluxes use W/m².

  flux_rtol scales with absorbed stellar plus internal power. Set it to
  zero to use flux_atol alone. A zero max_temperature_change selects the
  local temperature-dependent limit. Positive values set a fixed cap in K.
  """
  max_steps: int = _rce_max_steps
  flux_atol: float = _rce_flux_atol
  dt_initial: float = _rce_dt_initial
  jacobian_eps: float = _rce_jacobian_eps
  max_dlnp: float = _rce_max_dlnp
  dt_growth: float = _rce_dt_growth
  dt_reduction: float = _rce_dt_reduction
  max_temperature_change: float = _rce_max_temperature_change
  max_temperature_error: float = _rce_max_temperature_error
  thermal_atol: float = _rce_thermal_atol
  full_jacobian: bool = _rce_full_jacobian
  flux_rtol: float = _rce_flux_rtol


@dataclass(frozen=True, eq=False)
class RCEResult:
  """Snapshot of the last accepted state. Fluxes in W/m², gaps in K.

  The top imbalance is positive downward and includes internal heat.
  flux_tolerance is the effective limit on flux_error at this state.
  Convective transport is the last linearized step's upward flux, or the
  required equilibrium transport at convergence. It is unavailable before
  the first step unless the initial state already satisfies equilibrium.
  """
  status: str
  steps: int
  rejected: int
  radiation_calls: int
  linear_solves: int
  pseudo_time: float
  dt: float
  flux_error: float
  top_imbalance: float
  temperature_gap: object
  convective_flux: object
  history: tuple = ()
  jacobian_columns: int = 0
  max_constraint_iterations: int = 0
  rejections: dict = field(default_factory=dict)
  thermal_error: float = 0.
  thermal_block: int = 0
  radiation_columns: int = 0
  thermal_responses: int = 0
  jacobian_retries: int = 0
  full_jacobian_steps: int = 0
  flux_tolerance: float = 0.

  @property
  def running(self):
    """Whether the solver was ready for another step at this snapshot."""
    return self.status == 'running'

  @property
  def converged(self):
    return self.status == 'converged'


cdef void _start_rce(wa_pxd.AdiabatClimate *ptr, P_i_surf, double T_surf_guess,
                     T_guess, options, custom_dry_mix, cbool solve) except *:
  if options is None:
    options = RCEOptions()
  elif not isinstance(options, RCEOptions):
    raise TypeError("options must be an RCEOptions instance or None")

  cdef ndarray[double, ndim=1, mode='c'] p = np.require(P_i_surf, dtype=np.double, requirements=['C','A'])
  cdef ndarray[double, ndim=1, mode='c'] t = np.require(T_guess, dtype=np.double, requirements=['C','A'])
  cdef list species = []
  cdef ndarray pressures = np.empty(0)
  cdef ndarray weights = np.empty((0, 0))
  cdef ndarray names
  if custom_dry_mix is not None:
    if not isinstance(custom_dry_mix, dict) or 'pressure' not in custom_dry_mix:
      raise ClimaException("custom_dry_mix requires a dictionary with a pressure grid")
    species = [name for name in custom_dry_mix if name != 'pressure']
    if not species or any(not isinstance(name, str) or not name.isascii() for name in species):
      raise ClimaException("Expected dry gas names in custom_dry_mix")
    pressures = np.require(custom_dry_mix['pressure'], dtype=np.double, requirements=['C','A'])
    if pressures.ndim != 1 or pressures.size == 0:
      raise ClimaException("Expected a nonempty 1D pressure grid in custom_dry_mix")
    weights = np.empty((pressures.size, len(species)), order='F')
    for i, name in enumerate(species):
      values = np.asarray(custom_dry_mix[name], dtype=np.double)
      if values.ndim != 1 or values.size != pressures.size:
        raise ClimaException("Expected one weight per pressure for " + name)
      weights[:, i] = values
  names = list2cstring(species, S_STR_LEN)
  cdef char err[ERR_LEN+1]
  wa_pxd.clima_rce_start(ptr, p.shape[0], <double *>p.data, T_surf_guess,
                         t.shape[0], <double *>t.data, options.max_steps, options.flux_atol,
                         options.dt_initial, options.jacobian_eps, options.max_dlnp,
                         options.dt_growth, options.dt_reduction,
                         options.max_temperature_change, options.max_temperature_error,
                         options.thermal_atol, options.full_jacobian, options.flux_rtol,
                         len(species), <char *>names.data,
                         pressures.size, <double *>pressures.data, <double *>weights.data, solve, err)
  if err[0]:
    raise ClimaException(err.decode())


cdef _rce_result(wa_pxd.AdiabatClimate *ptr):
  cdef int n, steps, rejected, calls, solves, columns, max_iterations
  cdef int counts[8]
  cdef int thermal_block, radiation_columns, thermal_responses, jacobian_retries, full_jacobian_steps
  cdef double thermal_error
  cdef double time, dt, flux_error, top_imbalance, flux_tolerance
  cdef cbool has_flux
  cdef char status[33]
  wa_pxd.adiabatclimate_t_get_size(ptr, &n)
  cdef ndarray temperature_gap = np.empty(n)
  cdef ndarray flux = np.empty(n)
  wa_pxd.clima_rce_result(ptr, status, &steps, &rejected, &calls, &solves,
                          &columns, &max_iterations, counts, &time, &dt, &flux_error,
                          &top_imbalance, <double *>temperature_gap.data,
                          <double *>flux.data, &has_flux, &thermal_error, &thermal_block,
                          &radiation_columns, &thermal_responses, &jacobian_retries, &full_jacobian_steps,
                          &flux_tolerance)
  if status == b'uninitialized':
    raise ClimaException('No RCE stepper result is available.')
  return RCEResult(status.decode(), steps, rejected, calls, solves, time, dt,
                   flux_error, top_imbalance, temperature_gap, flux if has_flux else None,
                   jacobian_columns=columns, max_constraint_iterations=max_iterations,
                   thermal_error=thermal_error, thermal_block=thermal_block, flux_tolerance=flux_tolerance,
                   radiation_columns=radiation_columns, thermal_responses=thermal_responses,
                   jacobian_retries=jacobian_retries, full_jacobian_steps=full_jacobian_steps,
                   rejections=dict(cycle=counts[0], iteration_limit=counts[1],
                                   linear_solve=counts[2], orientation=counts[3],
                                   predicted_change=counts[4], reconstruction=counts[5],
                                   temperature_change=counts[6], temperature_error=counts[7]))
