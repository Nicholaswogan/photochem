from dataclasses import dataclass, field, replace
from collections import namedtuple

RCESample = namedtuple("RCESample", "step pseudo_time dt T_surf flux_error top_imbalance")

@dataclass
class RCEOptions:
  """Options copied when a new integration starts. Fluxes use W/m²."""
  max_steps: int = 180
  flux_atol: float = 0.002
  dt_initial: float = 1.e5
  jacobian_eps: float = 0.02
  max_dlnp: float = 0.01
  dt_growth: float = 2.0
  dt_reduction: float = 0.25
  max_temperature_change: float = 40.0
  max_temperature_error: float = 5.0


@dataclass(frozen=True, eq=False)
class RCEResult:
  """Snapshot of the last accepted state. Fluxes in W/m², gaps in K.

  The top imbalance is positive downward and includes internal heat.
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

  @property
  def converged(self):
    return self.status == 'converged'


cdef class RCE:
  """Constrained radiative-convective equilibrium solver.

  The solver publishes each accepted column on its parent, including the
  last accepted iterate on nonconvergence. Do not modify the physical
  model or run other profile calculations until destroy_stepper().
  """
  cdef AdiabatClimate model

  def __init__(self, AdiabatClimate model not None):
    self.model = model

  @property
  def options(self):
    return self.model._rce_options

  @property
  def active(self):
    return bool(wa_pxd.clima_rce_active(self.model._ptr))

  @property
  def result(self):
    """Return an independent snapshot, including copies of array diagnostics."""
    cdef int n, steps, rejected, calls, solves, columns, max_iterations
    cdef int counts[8]
    cdef double time, dt, residual, top
    cdef cbool has_flux
    cdef char status[33]
    wa_pxd.adiabatclimate_t_get_size(self.model._ptr, &n)
    cdef ndarray gaps = np.empty(n)
    cdef ndarray flux = np.empty(n)
    wa_pxd.clima_rce_result(self.model._ptr, status, &steps, &rejected, &calls, &solves,
                            &columns, &max_iterations, counts, &time, &dt, &residual, &top, <double *>gaps.data,
                            <double *>flux.data, &has_flux)
    if status == b'uninitialized':
      raise ClimaException('No RCE stepper result is available.')
    return RCEResult(status.decode(), steps, rejected, calls, solves, time, dt,
                     residual, top, gaps, flux if has_flux else None,
                     jacobian_columns=columns, max_constraint_iterations=max_iterations,
                     rejections=dict(cycle=counts[0], iteration_limit=counts[1],
                                     linear_solve=counts[2], orientation=counts[3],
                                     predicted_change=counts[4], reconstruction=counts[5],
                                     temperature_change=counts[6], temperature_error=counts[7]))

  @property
  def converged(self):
    return self.result.converged

  cdef _start(self, P_i_surf, double ts, T_guess, cbool solve):
    cdef ndarray[double, ndim=1, mode='c'] p = np.require(P_i_surf, dtype=np.double, requirements=['C','A'])
    cdef ndarray[double, ndim=1, mode='c'] t = np.require(T_guess, dtype=np.double, requirements=['C','A'])
    cdef char err[ERR_LEN+1]
    o = self.options
    wa_pxd.clima_rce_start(self.model._ptr, p.shape[0], <double *>p.data, ts,
                           t.shape[0], <double *>t.data, o.max_steps, o.flux_atol,
                           o.dt_initial, o.jacobian_eps, o.max_dlnp, o.dt_growth, o.dt_reduction,
                           o.max_temperature_change, o.max_temperature_error, solve, err)
    if err[0]:
      raise ClimaException(err.decode())

  def solve(self, P_i_surf, T_surf_guess, T_guess, *, save_history=False):
    """Integrate to equilibrium and return an RCEResult.

    P_i_surf contains one pressure budget in dyn/cm² per gas. Temperatures
    are in K, with T_guess ordered from lowest layer to highest. Set
    save_history=True to record scalar diagnostics at initialization and
    after each accepted step in the returned result.history.
    """
    if save_history:
      self.initialize_stepper(P_i_surf, T_surf_guess, T_guess)
      try:
        samples = []
        while True:
          r = self.result
          if not samples or r.steps != samples[-1].step:
            samples.append(RCESample(r.steps, r.pseudo_time, r.dt, self.model.T_surf,
                                     r.flux_error, r.top_imbalance))
          if r.status != 'running':
            return replace(r, history=tuple(samples))
          self.step()
      finally:
        self.destroy_stepper()
    self._start(P_i_surf, T_surf_guess, T_guess, True)
    return self.result

  def initialize_stepper(self, P_i_surf, T_surf_guess, T_guess):
    """Prepare an integration and publish the feasible initial profile."""
    self._start(P_i_surf, T_surf_guess, T_guess, False)

  def step(self):
    """Advance one accepted step and return accumulated pseudo-time.

    Check result.status after each call. A stalled step leaves time unchanged.
    Pseudo-time is a numerical continuation parameter, not a climate age.
    """
    cdef char err[ERR_LEN+1]
    wa_pxd.clima_rce_step(self.model._ptr, err)
    if err[0]:
      raise ClimaException(err.decode())
    return self.result.pseudo_time

  def destroy_stepper(self):
    """Release integration work arrays. The last result remains readable."""
    wa_pxd.clima_rce_destroy(self.model._ptr)
