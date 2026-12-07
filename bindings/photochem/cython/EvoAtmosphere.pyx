
cimport EvoAtmosphere_pxd as ea_pxd
from cpython.number cimport PyNumber_Index

cdef class EvoAtmosphere:
  """A one-dimensional photochemical model.

  Construction loads the static mechanism and model configuration. The
  atmosphere may be initialized during construction or later with one of the
  explicit atmosphere initialization methods. Once initialized, the model can
  prepare chemical rates and integrate toward steady state.

  Attributes
  ----------
  dat : PhotochemData
      Static mechanism, species, reaction, and optical data.
  var : PhotochemVars
      Prepared model configuration and atmospheric profiles.
  wrk : PhotochemWrk
      Mutable integration and atmospheric work state.
  atmosphere_initialized : bool
      Whether atmosphere-dependent initialization and preparation succeeded.
  """

  cdef ea_pxd.EvoAtmosphere *_ptr
  cdef bool _init_called

  def __cinit__(self, *args, **kwargs):
    self._init_called = False
    self._ptr = ea_pxd.allocate_evoatmosphere()

  def __dealloc__(self):
    ea_pxd.deallocate_evoatmosphere(self._ptr)

  def __getattribute__(self, name):
    if not self._init_called:
      raise PhotoException('The "__init__" method of EvoAtmosphere has not been called.')
    return super().__getattribute__(name)

  def __setattr__(self, name, value):
    if not self._init_called:
      raise PhotoException('The "__init__" method of EvoAtmosphere has not been called.')
    PyObject_GenericSetAttr(self, name, value)

  def __init__(self, str mechanism_file, str settings_file,
               str flux_file, str atmosphere_txt=None, data_dir=None):
    """Configure a photochemical model and optionally initialize its atmosphere.

    When ``atmosphere_txt`` is omitted, static model setup is completed but
    atmospheric operations remain unavailable until one of the explicit
    atmosphere initialization methods succeeds.

    Parameters
    ----------
    mechanism_file : str
        Path to the reaction mechanism file (yaml format).
    settings_file : str
        Path to the settings file (yaml format).
    flux_file : str
        Path to the file describing the stellar flux.
    atmosphere_txt : str, optional
        Path to the file containing altitude, total number density, temperature, 
        eddy diffusion, initial concentrations of each gas (mixing ratios), 
        and particle radii. If omitted, the model is left uninitialized.
    data_dir : str, optional
        Path to the data directory containing photolysis cross sections and other data
        needed to run the model
    """
    self._init_called = True

    if data_dir == None:
      data_dir_ = photochem_clima_data.DATA_DIR
    else:
      data_dir_ = data_dir
    
    # convert strings to char
    cdef bytes mechanism_file_b = pystring2cstring(mechanism_file)
    cdef char *mechanism_file_c = mechanism_file_b
    cdef bytes settings_file_b = pystring2cstring(settings_file)
    cdef char *settings_file_c = settings_file_b
    cdef bytes flux_file_b = pystring2cstring(flux_file)
    cdef char *flux_file_c = flux_file_b
    cdef bytes atmosphere_txt_b = b''
    cdef char *atmosphere_txt_c = atmosphere_txt_b
    cdef bool atmosphere_txt_present = atmosphere_txt is not None
    cdef bytes data_dir_b = pystring2cstring(data_dir_)
    cdef char *data_dir_c = data_dir_b
    cdef char err[ERR_LEN+1]
    
    # Configure static model state and optionally initialize the atmosphere.
    if atmosphere_txt_present:
      atmosphere_txt_b = pystring2cstring(atmosphere_txt)
      atmosphere_txt_c = atmosphere_txt_b
    ea_pxd.evoatmosphere_create_wrapper(
      self._ptr, mechanism_file_c, settings_file_c, flux_file_c,
      atmosphere_txt_c, &atmosphere_txt_present, data_dir_c, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def model_state(self):
    """Capture an independent atmospheric snapshot without changing the model.

    Current profile mismatch is preserved. Solver history, integration time,
    callbacks, boundary conditions, and general solver settings are excluded.

    Returns
    -------
    EvoAtmosphereState
        Owned snapshot of the initialized atmosphere.
    """
    cdef EvoAtmosphereState state = EvoAtmosphereState.__new__(EvoAtmosphereState)
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_model_state_wrapper(self._ptr, state._ptr, err)
    if err[0] != 0:
      raise PhotoException(err.decode('utf-8'))
    state._ready = True
    return state

  def initialize_from_state(self, EvoAtmosphereState state not None):
    """Restore a compatible atmospheric snapshot and invalidate the stepper.

    Derived properties are rebuilt without resynchronizing the saved profile.
    Destination boundary conditions, callbacks, and general solver settings
    remain in effect. Normal boundary and density-clipping rules apply.
    Initialize a new stepper before taking further steps.

    Parameters
    ----------
    state : EvoAtmosphereState
        Snapshot with compatible species ordering, counts, layers, and mass.

    Returns
    -------
    None
    """
    state._require_ready()
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_initialize_from_state_wrapper(self._ptr, state._ptr, err)
    if err[0] != 0:
      raise PhotoException(err.decode('utf-8'))

  property atmosphere_initialized:
    """Whether atmosphere-dependent model state has been initialized."""
    def __get__(self):
      cdef bool val
      ea_pxd.evoatmosphere_atmosphere_initialized_get(self._ptr, &val)
      return val

  cdef tuple _prepare_atmosphere_composition(self, int nprofile, mix,
                                              particle_radius,
                                              double default_mix,
                                              double default_particle_radius):
    """Convert species-keyed profiles to arrays in Fortran species order."""
    cdef int nq = self.dat.nq
    cdef int nparticles = self.dat.np
    cdef ndarray mix_ = np.full((nq,nprofile), default_mix, dtype=np.double,
                                order='F')
    cdef ndarray particle_radius_ = np.full(
        (nparticles,nprofile), default_particle_radius, dtype=np.double,
        order='F'
    )
    cdef ndarray explicit_gas_total = np.zeros(nprofile, dtype=np.double)
    cdef ndarray profile
    cdef int i

    if mix is not None and not isinstance(mix, dict):
      raise PhotoException('mix must be a dictionary or None.')
    if mix is not None and (not np.isfinite(default_mix) or default_mix < 0.0):
      raise PhotoException('default_mix must be finite and nonnegative.')
    if nparticles > 0 and (not np.isfinite(default_particle_radius) or
                           default_particle_radius <= 0.0):
      raise PhotoException('default_particle_radius must be finite and positive.')

    species_names = self.dat.species_names[:nq]
    particle_names = species_names[:nparticles]
    gas_names = species_names[nparticles:]
    if mix is not None:
      unknown_mix = set(mix) - set(species_names)
      if unknown_mix:
        raise PhotoException('Unknown species in mix: '+', '.join(sorted(unknown_mix)))
      if not (set(mix) & set(gas_names)):
        raise PhotoException('mix must explicitly contain at least one gas species.')

      for i, name in enumerate(species_names):
        if name in mix:
          profile = np.asarray(mix[name], dtype=np.double)
          if profile.ndim != 1 or profile.size != nprofile:
            raise PhotoException("Mixing-ratio profile for '"+name+"' has the wrong shape.")
          if not np.all(np.isfinite(profile)) or np.any(profile < 0.0):
            raise PhotoException("Mixing-ratio profile for '"+name+"' must be finite and nonnegative.")
          mix_[i,:] = profile
          if i >= nparticles:
            explicit_gas_total += profile
      if np.any(explicit_gas_total <= 0.0):
        raise PhotoException('Explicitly supplied gases must have a positive total mixing ratio at every profile point.')

    if particle_radius is not None:
      unknown_radii = set(particle_radius) - set(particle_names)
      if unknown_radii:
        raise PhotoException('Unknown particles in particle_radius: '+', '.join(sorted(unknown_radii)))
      for i, name in enumerate(particle_names):
        if name in particle_radius:
          profile = np.asarray(particle_radius[name], dtype=np.double)
          if profile.ndim != 1 or profile.size != nprofile:
            raise PhotoException("Particle-radius profile for '"+name+"' has the wrong shape.")
          if not np.all(np.isfinite(profile)) or np.any(profile <= 0.0):
            raise PhotoException("Particle-radius profile for '"+name+"' must be finite and positive.")
          particle_radius_[i,:] = profile

    return mix_, particle_radius_

  def initialize_atmosphere_z(self, ndarray[double, ndim=1] z,
                              ndarray[double, ndim=1] temperature,
                              ndarray[double, ndim=1] edd,
                              double surface_pressure, mix=None,
                              particle_radius=None,
                              double default_mix=1.0e-40,
                              double default_particle_radius=1.0e-4):
    """Initialize the atmosphere from altitude-based profiles.

    Temperature is interpolated linearly in altitude. Eddy diffusion,
    mixing ratios, and particle radii are interpolated in log10 space. Gas
    mixing ratios are normalized internally, and total number density is
    derived by hydrostatic integration upward from ``surface_pressure``.

    The first altitude must be zero, and the final altitude defines the top of
    the model domain. If ``mix`` is supplied, it may contain any subset of
    evolved species; omitted species use ``default_mix``. At least one gas
    must be supplied explicitly and the explicitly supplied gases must have a
    positive total mixing ratio at every altitude.

    If ``mix`` is None, gas composition is inferred from fixed-partial-pressure
    lower boundary conditions. A potentially condensing gas participates in
    the background mixture while below its configured relative-humidity limit;
    upon reaching that limit it is capped and cold trapped upward. Remaining
    uncapped gases are renormalized to complete the atmosphere. Pressure and
    composition are solved together one altitude interval at a time with
    bracketed scalar solves. At least one gas must have a positive fixed
    partial pressure, and the condensation limits must permit a complete
    atmosphere. Other gases and all particles receive a negligible abundance.

    ``particle_radius`` may contain any subset of particles, with omitted
    radii using ``default_particle_radius``.

    Fixed-density and fixed-partial-pressure lower boundary conditions
    override the corresponding bottom-layer mixing ratios. Successful
    initialization destroys any active integrator and disables a persistent
    pressure-based temperature--eddy profile. If initialization fails, the
    existing atmospheric state and integrator are retained.

    Parameters
    ----------
    z : ndarray, shape (nprofile,)
        Altitude profile knots in cm, including both domain edges.
    temperature : ndarray, shape (nprofile,)
        Temperature at each altitude knot in K.
    edd : ndarray, shape (nprofile,)
        Eddy diffusion at each altitude knot in cm^2/s.
    surface_pressure : float
        Total pressure at the lower domain edge in dyn/cm^2.
    mix : dict[str, ndarray], optional
        Mixing-ratio profiles keyed by species name. Unspecified species use
        ``default_mix``. If None, composition is inferred from the lower
        boundary conditions.
    particle_radius : dict[str, ndarray], optional
        Particle-radius profiles in cm, keyed by particle name. Unspecified
        particles use ``default_particle_radius``.
    default_mix : float, optional
        Mixing ratio assigned to species omitted from ``mix``. The default is
        1.0e-40.
    default_particle_radius : float, optional
        Radius in cm assigned to particles omitted from ``particle_radius``.
        The default is 1.0e-4 cm (1 micron), matching legacy atmosphere-file behavior.
    """
    cdef ndarray z_ = np.ascontiguousarray(z, dtype=np.double)
    cdef ndarray temperature_ = np.ascontiguousarray(temperature, dtype=np.double)
    cdef ndarray edd_ = np.ascontiguousarray(edd, dtype=np.double)
    cdef int nprofile = z_.size
    cdef int nq
    cdef int nparticles
    cdef bool mix_present = mix is not None
    cdef ndarray mix_
    cdef ndarray particle_radius_
    cdef char err[ERR_LEN+1]

    if temperature_.size != nprofile or edd_.size != nprofile:
      raise PhotoException('z, temperature, and edd must have the same length.')

    mix_, particle_radius_ = self._prepare_atmosphere_composition(
      nprofile, mix, particle_radius, default_mix, default_particle_radius
    )
    nq = mix_.shape[0]
    nparticles = particle_radius_.shape[0]

    ea_pxd.evoatmosphere_initialize_atmosphere_z_wrapper(
      self._ptr, &nprofile, <double *>z_.data,
      <double *>temperature_.data, <double *>edd_.data, &surface_pressure,
      &nq, <double *>mix_.data, &mix_present, &nparticles,
      <double *>particle_radius_.data, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def initialize_atmosphere_p(self, ndarray[double, ndim=1] pressure,
                              ndarray[double, ndim=1] temperature,
                              ndarray[double, ndim=1] edd, mix=None,
                              particle_radius=None, bint persistent=False,
                              double tropopause_pressure=-1.0, int mode=1, bint hydro_pressure=True,
                              maintain_toa_pressure=None, double target_pressure=0.1,
                              double default_mix=1.0e-40,
                              double default_particle_radius=1.0e-4):
    """Initialize the atmosphere from pressure-based profiles.

    The pressure profile must be strictly decreasing. Its first and last
    points define the lower and upper boundaries of the model domain, and the
    configured planet radius is interpreted at the lower boundary. Altitude
    is constructed hydrostatically using gas composition only.

    ``mix`` and ``particle_radius`` use the same conventions as
    [initialize_atmosphere_z][photochem.EvoAtmosphere.initialize_atmosphere_z].
    If ``mix`` is None, gas composition is inferred from fixed-partial-pressure
    lower boundary conditions. Potentially condensing gases participate in the
    background mixture while undersaturated, then are capped at their
    configured relative humidity and cold trapped upward. Remaining uncapped
    gases are renormalized to complete the atmosphere. At least one gas must
    have a positive fixed partial pressure, and the condensation limits must
    permit a complete atmosphere. When an explicit composition is supplied,
    omitted species use ``default_mix``. Omitted particle radii use
    ``default_particle_radius`` in either mode.

    By default, pressure is used only to construct the initial atmosphere. If
    ``persistent`` is true, temperature and eddy diffusion are retained as
    functions of pressure using ``hydro_pressure`` and synchronized according
    to ``mode``. Continuous synchronization is the default. Composition
    remains part of the evolving ODE state. When gas
    rainout and persistence are both enabled, ``tropopause_pressure`` is
    required.

    With ``maintain_toa_pressure=None``, TOA-pressure maintenance follows
    ``persistent``. Use false to disable it, or true to enable it explicitly.
    Maintenance requires persistence and the robust stepper.
    ``target_pressure`` has no effect when maintenance is disabled.

    The requested initial pressure grid is retained even when its TOA pressure
    lies outside the maintenance band. If a robust stepper is initialized,
    its startup preflight performs any required regrid before CVODE starts.

    Successful initialization destroys any active integrator. Initial mapping
    failures leave the existing atmosphere and integrator unchanged. Later
    preparation failures restore the existing atmosphere and profile, but an
    integrator already destroyed during initialization must be initialized again.

    Parameters
    ----------
    pressure : ndarray, shape (nprofile,)
        Strictly decreasing pressure knots in dyn/cm^2, including both domain
        boundaries.
    temperature : ndarray, shape (nprofile,)
        Temperature at each pressure knot in K.
    edd : ndarray, shape (nprofile,)
        Eddy diffusion at each pressure knot in cm^2/s.
    mix : dict[str, ndarray], optional
        Mixing-ratio profiles keyed by species name. Unspecified species use
        ``default_mix``. If None, composition is inferred from the lower
        boundary conditions.
    particle_radius : dict[str, ndarray], optional
        Particle-radius profiles in cm, keyed by particle name. Unspecified
        particles use ``default_particle_radius``.
    persistent : bool, optional
        Retain temperature and eddy diffusion as functions of pressure.
        The default is false.
    tropopause_pressure : float, default=-1.0
        Tropopause pressure in dyn/cm^2. May be supplied when gas rainout is
        enabled and overrides the settings-file tropopause for the initial
        state. Nonpositive values use the settings-file tropopause initially.
        A positive value is required when persistence and gas rainout are enabled.
    mode : int, default=1
        Persistent profile synchronization: 1 for continuous, 0 for periodic.
        Periodic mode requires the robust stepper. Used only when
        ``persistent=True``.
    hydro_pressure : bool, default=True
        Use hydrostatic pressure for persistent profile mapping. If false,
        use actual gas pressure. Used only when ``persistent=True``.
    maintain_toa_pressure : bool, optional
        Enable approximate TOA-pressure maintenance when ``persistent`` is
        true. If None (default), follows ``persistent``.
    target_pressure : float, default=0.1
        Target TOA pressure for approximate maintenance in dyn/cm^2. The
        default is 0.1 dyn/cm^2.
    default_mix : float, optional
        Mixing ratio assigned to species omitted from ``mix``. The default is
        1.0e-40.
    default_particle_radius : float, optional
        Radius in cm assigned to particles omitted from ``particle_radius``.
        The default is 1.0e-4 cm (1 micron), matching legacy atmosphere-file behavior.
    """
    cdef ndarray pressure_ = np.ascontiguousarray(pressure, dtype=np.double)
    cdef ndarray temperature_ = np.ascontiguousarray(temperature, dtype=np.double)
    cdef ndarray edd_ = np.ascontiguousarray(edd, dtype=np.double)
    cdef int nprofile = pressure_.size
    cdef int nq
    cdef int nparticles
    cdef bool mix_present = mix is not None
    cdef ndarray mix_
    cdef ndarray particle_radius_
    cdef bool persistent_ = persistent
    cdef bool hydro_pressure_ = hydro_pressure
    cdef bool maintain_toa_pressure_ = persistent
    cdef char err[ERR_LEN+1]

    if temperature_.size != nprofile or edd_.size != nprofile:
      raise PhotoException('pressure, temperature, and edd must have the same length.')
    if maintain_toa_pressure is not None:
      maintain_toa_pressure_ = maintain_toa_pressure

    mix_, particle_radius_ = self._prepare_atmosphere_composition(
      nprofile, mix, particle_radius, default_mix, default_particle_radius
    )
    nq = mix_.shape[0]
    nparticles = particle_radius_.shape[0]

    ea_pxd.evoatmosphere_initialize_atmosphere_p_wrapper(
      self._ptr, &nprofile, <double *>pressure_.data,
      <double *>temperature_.data, <double *>edd_.data,
      &nq, <double *>mix_.data, &mix_present, &nparticles,
      <double *>particle_radius_.data, &persistent_,
      &tropopause_pressure, &mode, &hydro_pressure_,
      &maintain_toa_pressure_, &target_pressure, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    
  property dat:
    """PhotochemData: Static mechanism, species, reaction, and optical data."""
    def __get__(self):
      dat = PhotochemData()
      ea_pxd.evoatmosphere_dat_get(self._ptr, &dat._ptr)
      return dat
      
  property var:
    """PhotochemVars: Prepared model configuration and atmospheric profiles."""
    def __get__(self):
      var = PhotochemVars()
      ea_pxd.evoatmosphere_var_get(self._ptr, &var._ptr)
      return var
      
  property wrk:
    """PhotochemWrk: Mutable integration and atmospheric work state."""
    def __get__(self):
      wrk = PhotochemWrk()
      ea_pxd.evoatmosphere_wrk_get(self._ptr, &wrk._ptr)
      return wrk

  def prep_atmosphere(self, ndarray[double, ndim=2] usol):
    """Prepare all atmosphere-dependent work arrays for a number-density state.

    On success, ``self.wrk.usol`` and the chemical, transport, pressure,
    density, and radiative quantities in ``self.wrk`` correspond to ``usol``.

    Parameters
    ----------
    usol : ndarray, shape (nq, nz)
        Evolved gas and condensed-material number densities in molecules/cm^3.
    """
    cdef char err[ERR_LEN+1]
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef ndarray usol_ = np.asfortranarray(usol)
    if usol_.shape[0] != nq or usol_.shape[1] != nz:
      raise PhotoException("usol must have shape (nq, nz).")
      
    ea_pxd.evoatmosphere_prep_atmosphere_wrapper(self._ptr, &nq, &nz, <double *>usol_.data, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def right_hand_side(self, ndarray[double, ndim=2] usol, double t):
    """Evaluate the full chemistry and transport tendency at a given time.

    The tendency includes boundary conditions, external sources, and
    composition-dependent photolysis. Evaluation updates ``self.wrk``,
    including its time, and can update stellar flux and continuously
    synchronized temperature and eddy-diffusion profiles. The input array
    is preserved. Call ``destroy_stepper()`` first if a stepper is initialized.
    To evaluate trial states on the current grid with the current layer
    temperatures and eddy diffusion, call ``clear_press_temp_edd_profile()``
    before evaluating them.

    Parameters
    ----------
    usol : ndarray, shape (nq, nz)
        Evolved gas and condensed-material number densities in molecules/cm^3.
    t : float
        Evaluation time in seconds.

    Returns
    -------
    ndarray, shape (nq, nz)
        Number-density tendency in molecules/cm^3/s.
    """
    cdef char err[ERR_LEN+1]
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef int neqs = nq * nz
    if usol.shape[0] != nq or usol.shape[1] != nz:
      raise PhotoException("usol must have shape (nq, nz).")
    if not np.isfinite(t):
      raise PhotoException("t must be finite.")

    cdef ndarray usol_ = np.asfortranarray(usol)
    cdef ndarray rhs = np.empty((nq, nz), dtype=np.float64, order="F")
    ea_pxd.evoatmosphere_right_hand_side_wrapper(
      self._ptr, &neqs, &t, <const double *>usol_.data, <double *>rhs.data, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return rhs

  def jacobian(self, ndarray[double, ndim=2] usol, double t):
    """Evaluate the banded solver Jacobian at a given state and time.

    The atmosphere is prepared at ``t`` with the same work array, forcing,
    profile, and stepper behavior as ``right_hand_side``. The input array is
    preserved.

    The solver matrix holds some prepared quantities fixed during chemistry
    differentiation, including photolysis rates. Fixed-density and
    fixed-pressure lower-boundary rows can contain a numerical diagonal
    term even though their RHS is zero. For steady-state sensitivities,
    restrict the matrix and RHS to the free variables.

    Parameters
    ----------
    usol : ndarray, shape (nq, nz)
        Evolved gas and condensed-material number densities in molecules/cm^3.
    t : float
        Evaluation time in seconds.

    Returns
    -------
    ndarray, shape (3*nq + 1, nq*nz)
        Extended band storage with lower and upper bandwidths of ``nq`` and
        the diagonal at row ``2*nq``. For indices within the band, matrix
        entry ``(i, j)`` is stored at ``band[2*nq + i - j, j]``. Matrix
        indices follow ``usol.ravel(order="F")`` (species vary fastest).
    """
    cdef char err[ERR_LEN+1]
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef int neqs = nq * nz
    cdef int lda = 3 * nq + 1
    cdef int lda_neqs = lda * neqs
    if usol.shape[0] != nq or usol.shape[1] != nz:
      raise PhotoException("usol must have shape (nq, nz).")
    if not np.isfinite(t):
      raise PhotoException("t must be finite.")

    cdef ndarray usol_ = np.asfortranarray(usol)
    cdef ndarray jac = np.empty((lda, neqs), dtype=np.float64, order="F")
    ea_pxd.evoatmosphere_jacobian_wrapper(
      self._ptr, &lda_neqs, &neqs, &t, <const double *>usol_.data, <double *>jac.data, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return jac

  def get_reaction_rate(self, index):
    """Get a detached copy of the parameters for a forward reaction.

    Parameters
    ----------
    index : int
        Zero-based index into ``self.dat.reaction_equations``.

    Returns
    -------
    ElementaryRate or ThreeBodyRate or FalloffRate
        Rate parameters. Pass an edited copy to ``update_reaction_rate`` to
        apply changes to the model.

    Raises
    ------
    PhotoException
        If the index is out of range or the reaction has an unsupported rate type.
    """
    cdef int reaction = PyNumber_Index(index) + 1
    cdef int capacity = self.dat.nsp + 2
    cdef int kind, falloff, n
    cdef char err[ERR_LEN+1]
    cdef ndarray params = np.empty(11, dtype=np.float64)
    cdef ndarray ids = np.empty(capacity, dtype=np.intc)
    cdef ndarray efficiencies = np.empty(capacity, dtype=np.float64)
    ea_pxd.evoatmosphere_get_reaction_rate_wrapper(
      self._ptr, &reaction, &capacity, &kind, &falloff, <double *>params.data,
      &n, <int *>ids.data, <double *>efficiencies.data, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

    if kind == 1:
      return ElementaryRate(*params[:3])
    names = self.dat.species_names if n else []
    collider_params = dict(default_efficiency=params[10],
                           efficiencies={names[i - 1]: value for i, value in zip(ids[:n], efficiencies[:n])})
    if kind == 2:
      return ThreeBodyRate(*params[:3], **collider_params)
    troe_fields = {
      FalloffType.TroeWithoutT2Falloff: ("A_T", "T1", "T3"),
      FalloffType.TroeWithT2Falloff: ("A_T", "T1", "T2", "T3"),
    }.get(falloff, ())
    troe = {key: value for key, value in zip(("A_T", "T1", "T2", "T3"), params[6:10])
            if key in troe_fields}
    return FalloffRate(FalloffType(falloff), *params[:6], **troe, **collider_params)

  def update_reaction_rate(self, index, rate):
    """Update the numeric parameters of an existing forward reaction.

    Thermochemically derived reverse rates follow the updated forward rate.
    Rate edits are model configuration and are outside atmospheric snapshots.

    Parameters
    ----------
    index : int
        Zero-based index into ``self.dat.reaction_equations``.
    rate : ElementaryRate or ThreeBodyRate or FalloffRate
        Replacement parameters matching the reaction's existing rate type,
        falloff formula, and collider species list. Omitted collider or Troe
        parameters retain their current values.

    Raises
    ------
    PhotoException
        If a stepper is active, the index or parameters are invalid, or the
        replacement changes the structure of the rate law.
    TypeError
        If ``rate`` is not a supported rate object.
    """
    cdef int reaction = PyNumber_Index(index) + 1
    cdef int kind, falloff = 0
    cdef int n = -1
    cdef int capacity = 0
    cdef bint has_colliders = False
    cdef bool supplied[5]
    cdef char err[ERR_LEN+1]
    cdef ndarray params = np.zeros(11, dtype=np.float64)
    cdef ndarray ids = np.empty(0, dtype=np.intc)
    cdef ndarray efficiencies = np.empty(0, dtype=np.float64)

    for j in range(5):
      supplied[j] = False
    if type(rate) is ElementaryRate:
      kind = 1
      params[:3] = (rate.A, rate.b, rate.Ea)
    elif type(rate) is ThreeBodyRate:
      kind = 2
      has_colliders = True
      params[:3] = (rate.A, rate.b, rate.Ea)
    elif type(rate) is FalloffRate:
      kind = 3
      has_colliders = True
      falloff = PyNumber_Index(rate.falloff_type)
      params[:6] = (rate.A0, rate.b0, rate.Ea0, rate.Ainf, rate.binf, rate.Eainf)
      for j, value in enumerate((rate.A_T, rate.T1, rate.T2, rate.T3)):
        if value is not None:
          supplied[j] = True
          params[6 + j] = value
    else:
      raise TypeError("rate must be an ElementaryRate, ThreeBodyRate, or FalloffRate.")

    if has_colliders:
      if rate.default_efficiency is not None:
        supplied[4] = True
        params[10] = rate.default_efficiency
      if rate.efficiencies is not None:
        indices = {name: i for i, name in enumerate(self.dat.species_names, 1)}
        ids = np.asarray([indices.get(name, 0) for name in rate.efficiencies], dtype=np.intc)
        efficiencies = np.asarray(list(rate.efficiencies.values()), dtype=np.float64)
        n = capacity = len(ids)

    ea_pxd.evoatmosphere_update_reaction_rate_wrapper(
      self._ptr, &reaction, &capacity, &kind, &falloff, <double *>params.data,
      supplied, &n, <int *>ids.data, <double *>efficiencies.data, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def set_reaction_rate_multiplier(self, index, double multiplier):
    """Set the multiplier on the effective rate of a forward non-photolysis reaction.

    This replaces any previous multiplier. A thermochemically derived
    reverse coefficient inherits the multiplier. An explicit reaction entry
    has its own multiplier. For a falloff reaction the same factor scales
    the effective coefficient at every pressure.

    Call ``destroy_stepper()`` first if a stepper is initialized. The new
    multiplier takes effect the next time rates are evaluated. Multipliers
    belong to the model configuration and are outside atmospheric snapshots.

    Parameters
    ----------
    index : int
        Zero-based index into ``self.dat.reaction_equations``. Use the index
        of the intended entry if equations are duplicated. Photolysis and
        derived reverse entries cannot be set.
    multiplier : float
        Positive finite factor. Pass 1.0 to restore the mechanism rate.
    """
    cdef int reaction = PyNumber_Index(index) + 1
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_set_reaction_rate_multiplier_wrapper(
      self._ptr, &reaction, &multiplier, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def out2atmosphere_txt(self,str filename, int number_of_decimals=5, bool overwrite = False, bool clip = True):
    """Save the prepared atmosphere in the legacy text atmosphere format.

    The output uses the concentrations currently stored in ``self.wrk.usol``.

    Parameters
    ----------
    filename : str
        Output filename.
    number_of_decimals : int, optional
        Number of decimal places in numeric values.
    overwrite : bool, optional
        Allow an existing file to be overwritten, by default False.
    clip : bool, optional
        If true, mixing ratios are clipped at a small positive value. The
        default is true.
    """   
    cdef bytes filename_b = pystring2cstring(filename)
    cdef char *filename_c = filename_b
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_out2atmosphere_txt_wrapper(self._ptr, filename_c, &number_of_decimals, &overwrite, &clip, err)  
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def gas_fluxes(self):
    """Compute gas fluxes at model boundaries that maintain the current
    atmospheric concentrations, using the state in ``self.wrk.usol``.

    Returns
    -------
    tuple[dict, dict]
        Surface and top-of-atmosphere fluxes, respectively, in
        molecules/cm^2/s.
    """
    cdef ndarray surf_fluxes = np.empty(self.dat.nq, np.double)
    cdef ndarray top_fluxes = np.empty(self.dat.nq, np.double)
    cdef int nq = self.dat.nq
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_gas_fluxes_wrapper(self._ptr, &nq, <double *>surf_fluxes.data, <double *>top_fluxes.data, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    surface = {}
    names = self.dat.species_names
    for i in range(self.dat.nq):
      surface[names[i]] = surf_fluxes[i]
    top = {}
    names = self.dat.species_names
    for i in range(self.dat.nq):
      top[names[i]] = top_fluxes[i]
    return surface, top

  def set_lower_bc(self, str species, str bc_type, vdep = None, den = None, press = None,
                            flux = None, height = None):
    """Set the lower boundary condition for an evolved species.

    Valid ``bc_type`` values are ``'vdep'``, ``'den'``, ``'press'``,
    ``'flux'``, ``'vdep + dist flux'``, and ``'Moses'``. They require
    ``vdep``, ``den``, ``press``, ``flux``, all of ``vdep``, ``flux``, and
    ``height``, or no additional argument, respectively. Particle species only
    support ``'vdep'``.

    Parameters
    ----------
    species : str
        Species to set boundary condition
    bc_type : str
        Boundary-condition type listed above.
    vdep : float, optional
        Deposition velocity (cm/s)
    den : float, optional
        Density (molecules/cm^3)
    press : float, optional
        Pressure (dyn/cm^2)
    flux : float, optional
        Flux (molecules/cm^2/s)
    height : float, optional
        Height in atmosphere (km)
    """
    cdef bytes species_b = pystring2cstring(species)
    cdef char *species_c = species_b
    cdef bytes bc_type_b = pystring2cstring(bc_type)
    cdef char *bc_type_c = bc_type_b
    cdef double vdep_c = 0
    cdef double den_c = 0
    cdef double press_c = 0
    cdef double flux_c = 0
    cdef double height_c = 0
    cdef bool missing = False
    if bc_type == 'vdep':
      if vdep == None:
        missing = True
      else:
        vdep_c = vdep
    elif bc_type == 'den':
      if den == None:
        missing = True
      else:
        den_c = den
    elif bc_type == 'press':
      if press == None:
        missing = True
      else:
        press_c = press
    elif bc_type == 'flux':
      if flux == None:
        missing = True
      else:
        flux_c = flux
    elif bc_type == 'vdep + dist flux':
      if vdep == None or flux == None or height == None:
        missing = True
      else:
        vdep_c = vdep
        flux_c = flux
        height_c = height
    elif bc_type == 'Moses':
      pass
      
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_set_lower_bc_wrapper(self._ptr, species_c, bc_type_c, 
                                      &vdep_c, &den_c, &press_c, &flux_c, &height_c, &missing, err);
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
  
  def set_upper_bc(self, str species, str bc_type, veff = None,flux = None):
    """Set the upper boundary condition for an evolved species.

    Valid ``bc_type`` values are ``'veff'`` and ``'flux'``, requiring the
    matching optional argument. Boundary conditions controlled by configured
    diffusion-limited hydrogen escape cannot be replaced.

    Parameters
    ----------
    species : str
        Species to set boundary condition
    bc_type : str
        Either ``'veff'`` or ``'flux'``.
    veff : float, optional
        effusion velocity (cm/s)
    flux : float, optional
        Flux (molecules/cm^2/s)
    """
    cdef bytes species_b = pystring2cstring(species)
    cdef char *species_c = species_b
    cdef bytes bc_type_b = pystring2cstring(bc_type)
    cdef char *bc_type_c = bc_type_b
    cdef double veff_c = 0
    cdef double flux_c = 0
    cdef bool missing = False
    if bc_type == 'veff':
      if veff == None:
        missing = True
      else:
        veff_c = veff
    elif bc_type == 'flux':
      if flux == None:
        missing = True
      else:
        flux_c = flux
      
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_set_upper_bc_wrapper(self._ptr, species_c, bc_type_c, 
                                      &veff_c, &flux_c, &missing, err);
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def set_rate_fcn(self, str species, object fcn):
    """Set or clear a custom time-dependent production or loss rate.

    The callback receives integration time, the number of layers, and an
    output array which it must fill with a signed tendency in molecules/cm^3/s.
    Pass ``None`` to clear the custom rate for the species.

    Parameters
    ----------
    species : str
        Species name
    fcn : numba.cfunc or None
        C callback with argument types ``(double, int32, double*)`` and no
        return value.
    """
    cdef bytes species_b = pystring2cstring(species)
    cdef char *species_c = species_b
    cdef char err[ERR_LEN+1]
    cdef uintptr_t fcn_l
    cdef ea_pxd.time_dependent_rate_fcn fcn_c

    if fcn is None:
      fcn_l = 0
      fcn_c = NULL
    else:
      argtypes = (ct.c_double, ct.c_int32, ct.POINTER(ct.c_double))
      restype = None
      if not fcn.ctypes.argtypes == argtypes:
        raise PhotoException("The callback function has the wrong argument types.")
      if not fcn.ctypes.restype == restype:
        raise PhotoException("The callback function has the wrong return type.")

      fcn_l = fcn.address
      fcn_c = <ea_pxd.time_dependent_rate_fcn> fcn_l
      
    ea_pxd.evoatmosphere_set_rate_fcn_wrapper(self._ptr, species_c, fcn_c, err)
    if len(err.strip()) > 0:
       raise PhotoException(err.decode("utf-8").strip())

  def set_temperature(self, ndarray[double, ndim=1] temperature, trop_alt = None):
    """Change the altitude-based temperature profile.

    This method cannot be used while a CVODE stepper is initialized or while
    a persistent pressure-temperature-eddy profile is enabled. Call
    [destroy_stepper][photochem.EvoAtmosphere.destroy_stepper] or [clear_press_temp_edd_profile][photochem.EvoAtmosphere.clear_press_temp_edd_profile] first,
    respectively.

    Parameters
    ----------
    temperature : ndarray[double,ndim=1]
        New temperature at each atmospheric layer, in K.
    trop_alt : float, optional
        Tropopause altitude (cm). Only necessary if gas rainout is enabled.
    """
    cdef char err[ERR_LEN+1]
    cdef int nz = temperature.size
    
    cdef double trop_alt_ = 0.0
    cdef bool trop_alt_present = False
    if trop_alt != None:
      trop_alt_present = True
      trop_alt_ = trop_alt
      
    ea_pxd.evoatmosphere_set_temperature_wrapper(self._ptr, &nz, <double *>temperature.data, 
                                       &trop_alt_, &trop_alt_present, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
  
  def set_press_temp_edd(self, ndarray[double, ndim=1] P, ndarray[double, ndim=1] T, ndarray[double, ndim=1] edd, double trop_p = -1.0, bint hydro_pressure = True):
    """Map pressure-temperature and pressure-eddy-diffusion profiles onto
    the model's current altitude grid.

    Temperature is interpolated linearly in log10 pressure. Eddy diffusion
    is interpolated linearly in log10 pressure-log10 eddy space. If the input
    profile does not reach the model surface, its deepest two points are used
    to extrapolate it to the surface. Values above the input profile are held
    constant.

    By default, the mapping uses hydrostatic pressure and solves for it from
    the bottom of the atmosphere upward. The alternative uses the actual gas
    pressure, ``density * k_boltz * T``.

    On success, this method updates the model temperature, eddy diffusion,
    and derived atmospheric working state. It does not evolve atmospheric
    species number densities. This method cannot be used while a CVODE
    stepper is initialized or while a persistent pressure-temperature-eddy
    profile is enabled; call [destroy_stepper][photochem.EvoAtmosphere.destroy_stepper] or
    [clear_press_temp_edd_profile][photochem.EvoAtmosphere.clear_press_temp_edd_profile] first, respectively.
    
    Parameters
    ----------
    P : ndarray of float64, shape (n,)
        Strictly decreasing pressure profile in dyn/cm^2. Must contain at
        least two finite, positive values. ``T`` and ``edd`` must have the
        same shape.
    T : ndarray of float64, shape (n,)
        Temperature corresponding to ``P``, in K. Must be finite and
        positive.
    edd : ndarray of float64, shape (n,)
        Eddy diffusion corresponding to ``P``, in cm^2/s. Must be finite and
        positive.
    trop_p : float, default=-1.0
        Tropopause pressure in dyn/cm^2. A positive value is required when
        gas rainout is enabled and invalid otherwise. A nonpositive value
        means no tropopause pressure is supplied. When positive, the mapped pressure must decrease strictly with altitude so
        the tropopause altitude is unambiguous.
    hydro_pressure : bool, default=True
        Use hydrostatic pressure if True. If False, use the actual gas
        pressure computed from number density and temperature.

    Raises
    ------
    PhotoException
        If the profiles are invalid or cannot be mapped onto the altitude
        grid.
    """
    cdef char err[ERR_LEN+1]
    cdef ndarray P_ = np.ascontiguousarray(P)
    cdef ndarray T_ = np.ascontiguousarray(T)
    cdef ndarray edd_ = np.ascontiguousarray(edd)
    cdef int P_dim1 = P_.size
    cdef int T_dim1 = T_.size
    cdef int edd_dim1 = edd_.size
    
    cdef bool hydro_pressure_ = hydro_pressure

    ea_pxd.evoatmosphere_set_press_temp_edd_wrapper(
      self._ptr, &P_dim1, <double *>P_.data,
      &T_dim1, <double *>T_.data, &edd_dim1, <double *>edd_.data,
      &trop_p, &hydro_pressure_, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def set_custom_optical_properties(self, ndarray[double, ndim=1] wv, ndarray[double, ndim=1] P,
                                   ndarray[double, ndim=2] dtau, ndarray[double, ndim=2] w0,
                                   ndarray[double, ndim=2] g0, int tau_mode):
    """Set additive custom optics prescribed on hydrostatic pressure.

    Parameters
    ----------
    wv : ndarray, shape (n_wavelength,)
        Positive, increasing wavelengths (nm); at least two points.
    P : ndarray, shape (n_pressure,)
        Positive, decreasing hydrostatic pressures (dyn/cm^2); at least two points.
    dtau : ndarray, shape (n_pressure, n_wavelength)
        Nonnegative extinction per cm (mode 1) or per pressure decade (mode 2).
    w0 : ndarray, shape (n_pressure, n_wavelength)
        Single-scattering albedo between zero and one.
    g0 : ndarray, shape (n_pressure, n_wavelength)
        Scattering asymmetry parameter between minus one and one.
    tau_mode : int
        1 for extinction per cm; 2 for extinction per log10 pressure.

    Notes
    -----
    Profiles are linear in wavelength and log10 hydrostatic pressure, with
    constant extrapolation. They are mapped at each atmospheric preparation.
    Mode 2 uses the hydrostatic layer-center approximation
    dtau*dz/(scale_height*ln(10)). Built-in particle opacity remains additive.
    Destroy any active stepper before changing the prescription. Existing
    radiative work outputs are refreshed by the next atmospheric preparation.
    """
    wv = np.ascontiguousarray(wv)
    P = np.ascontiguousarray(P)
    dtau = np.asfortranarray(dtau)
    w0 = np.asfortranarray(w0)
    g0 = np.asfortranarray(g0)
    cdef int nw = wv.size, np_ = P.size
    cdef int n1 = dtau.shape[0], n2 = dtau.shape[1]
    cdef int w1 = w0.shape[0], w2 = w0.shape[1]
    cdef int g1 = g0.shape[0], g2 = g0.shape[1]
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_set_custom_optical_properties_wrapper(
        self._ptr, &nw, <double *>wv.data, &np_, <double *>P.data,
        &n1, &n2, <double *>dtau.data, &w1, &w2, <double *>w0.data,
        &g1, &g2, <double *>g0.data, &tau_mode, err)
    if err[0] != 0:
      raise PhotoException(err.decode('utf-8'))

  def unset_custom_optical_properties(self):
    """Remove the custom optical prescription; requires an inactive stepper."""
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_unset_custom_optical_properties_wrapper(self._ptr, err)
    if err[0] != 0:
      raise PhotoException(err.decode('utf-8'))

  def set_press_temp_edd_profile(self, ndarray[double, ndim=1] P, ndarray[double, ndim=1] T, ndarray[double, ndim=1] edd,
                                 double trop_p = -1.0, int mode = 1, bint hydro_pressure = True,
                                 bint maintain_toa_pressure = True, double target_pressure = 0.1):
    """Prescribe persistent pressure-temperature and pressure-eddy profiles.

    The profiles are mapped onto the current altitude grid immediately and
    subsequently according to ``mode``. Continuous mode maps during every ODE
    right-hand-side evaluation. Periodic mode keeps temperature and eddy
    diffusion fixed between robust-stepper resynchronizations. Configure its
    relative mismatch tolerances through ``self.var.press_temp_edd_profile``.

    Temperature is interpolated linearly in log10 pressure. Eddy diffusion
    is interpolated linearly in log10 pressure-log10 eddy space. If the input
    profile does not reach the model surface, its deepest two points are used
    to extrapolate it to the surface. Values above the input profile are held
    constant. Vertical-grid updates preserve and remap the profile.

    This method cannot be called while a stepper is initialized. Call
    [destroy_stepper][photochem.EvoAtmosphere.destroy_stepper] first. While persistent mode is enabled,
    [set_temperature][photochem.EvoAtmosphere.set_temperature] and [set_press_temp_edd][photochem.EvoAtmosphere.set_press_temp_edd] cannot be used;
    call [clear_press_temp_edd_profile][photochem.EvoAtmosphere.clear_press_temp_edd_profile] first. Persistent profiles enable
    approximate TOA-pressure maintenance by default; use
    ``maintain_toa_pressure=False`` to disable it.

    Parameters
    ----------
    P : ndarray of float64, shape (n,)
        Strictly decreasing pressure profile in dyn/cm^2. Must contain at
        least two finite, positive values. ``T`` and ``edd`` must have the
        same shape.
    T : ndarray of float64, shape (n,)
        Temperature corresponding to ``P``, in K. Must be finite and
        positive.
    edd : ndarray of float64, shape (n,)
        Eddy diffusion corresponding to ``P``, in cm^2/s. Must be finite and
        positive.
    trop_p : float, default=-1.0
        Tropopause pressure in dyn/cm^2. A positive value is required when
        gas rainout is enabled and invalid otherwise. A nonpositive value
        means no tropopause pressure is supplied. When positive, the mapped pressure must decrease strictly with altitude so
        the tropopause altitude is unambiguous.
    mode : int, default=1
        ``1`` selects continuous synchronization and ``0`` selects periodic
        synchronization. Periodic mode requires the robust stepper and
        synchronizes at initialization, scheduled restarts, and when the
        mismatch requires maintenance.
    hydro_pressure : bool, default=True
        Use hydrostatic pressure if True. If False, use actual gas pressure,
        ``density * k_boltz * T``.
    maintain_toa_pressure : bool, default=True
        Enable approximate TOA-pressure maintenance during robust stepping.
        This option is only meaningful while the persistent profile is active.
    target_pressure : float, optional, default=0.1
        Target TOA pressure for approximate maintenance, in dyn/cm^2. Must
        be finite and positive when supplied.
    """
    cdef bool hydro_pressure_ = hydro_pressure
    cdef bool maintain_toa_pressure_ = maintain_toa_pressure
    cdef char err[ERR_LEN+1]
    cdef ndarray P_ = np.ascontiguousarray(P)
    cdef ndarray T_ = np.ascontiguousarray(T)
    cdef ndarray edd_ = np.ascontiguousarray(edd)
    cdef int P_dim1 = P_.size
    cdef int T_dim1 = T_.size
    cdef int edd_dim1 = edd_.size

    ea_pxd.evoatmosphere_set_press_temp_edd_profile_wrapper(
      self._ptr, &P_dim1, <double *>P_.data,
      &T_dim1, <double *>T_.data, &edd_dim1, <double *>edd_.data,
      &trop_p, &mode, &hydro_pressure_, &maintain_toa_pressure_,
      &target_pressure, err
    )
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def clear_press_temp_edd_profile(self):
    """Disable the persistent pressure-temperature-eddy profile.

    The most recently mapped altitude-based temperature and eddy-diffusion
    profiles remain in place. This also disables approximate TOA-pressure
    maintenance. This method cannot be called while a stepper is initialized;
    call [destroy_stepper][photochem.EvoAtmosphere.destroy_stepper] first.
    """
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_clear_press_temp_edd_profile_wrapper(self._ptr, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    
  def update_vertical_grid(self, TOA_alt = None, TOA_pressure = None):
    """Rebuild the vertical grid for a new TOA altitude or pressure.

    Supply exactly one of ``TOA_alt`` and ``TOA_pressure``. Inside the old
    domain, atmospheric properties are interpolated. Above it, normalized gas
    mixing ratios, particle abundances relative to gas, and particle radii are
    held constant while gas density is extended hydrostatically. Altitude-based
    temperature and eddy diffusion are held constant above the old domain. A
    persistent pressure-based profile is instead remapped and reconciled with
    the hydrostatic extension.

    This is a profile-preserving rather than column-conservative remap: gas
    mixing ratios are normalized on the new grid, but integrated species
    columns are not constrained to retain their old values. Candidate
    construction errors restore the previous atmosphere and retain any active
    stepper. If rollback or stepper destruction fails, integration must be
    initialized again after resolving the error. A successful update invalidates
    an active CVODE stepper, which must be initialized again before integration
    continues.

    Parameters
    ----------
    TOA_alt : float, optional
        New top-of-atmosphere altitude in cm.
    TOA_pressure : float, optional
        New top-of-atmosphere pressure in dyn/cm^2.
    """
    cdef char err[ERR_LEN+1]

    cdef double TOA_alt_ = 0.0
    cdef bool TOA_alt_present = False
    if TOA_alt != None:
      TOA_alt_present = True
      TOA_alt_ = TOA_alt

    cdef double TOA_pressure_ = 0.0
    cdef bool TOA_pressure_present = False
    if TOA_pressure != None:
      TOA_pressure_present = True
      TOA_pressure_ = TOA_pressure

    ea_pxd.evoatmosphere_update_vertical_grid_wrapper(self._ptr, &TOA_alt_, &TOA_alt_present, 
                                                  &TOA_pressure_, &TOA_pressure_present, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def evolve(self, str filename, double tstart, ndarray[double, ndim=2] usol, ndarray[double, ndim=1] t_eval, bool overwrite = False, bool restart_from_file = False):
    """Run a fixed-grid batch integration and save a binary Fortran file.

    This is separate from the basic and robust step-by-step pathways: it
    creates, owns, and releases its CVODE session internally. The vertical grid
    remains fixed. Enabled TOA-pressure maintenance or periodic profile
    synchronization is rejected; use the robust stepper for these modes. Grid changes
    must be requested explicitly with [update_vertical_grid][photochem.EvoAtmosphere.update_vertical_grid] outside the
    integration.

    Parameters
    ----------
    filename : str
        Filename to save results.
    tstart : float
        Start time in seconds.
    usol : ndarray, shape (nq, nz)
        Initial evolved gas and condensed-material number densities in
        molecules/cm^3.
    t_eval : ndarray, shape (nt,)
        Times in seconds at which to save the solution.
    overwrite : bool
        If true, then overwrites pre-existing files with `filename`
    restart_from_file : bool
        If true, then the integration restarts from the input file.

    Returns
    -------
    bool
        If True, then integration was successful.
    """
    cdef bytes filename_b = pystring2cstring(filename)
    cdef char *filename_c = filename_b
    cdef char err[ERR_LEN+1]
    cdef bool success
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef int nt = t_eval.size
    cdef ndarray usol_ = np.asfortranarray(usol)
    if usol_.shape[0] != nq or usol_.shape[1] != nz:
      raise PhotoException("usol must have shape (nq, nz).")
      
    ea_pxd.evoatmosphere_evolve_wrapper(self._ptr, filename_c, &tstart, &nq, &nz, <double *>usol_.data, &nt, <double *>t_eval.data, &overwrite, &restart_from_file, &success, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return success

  def check_for_convergence(self):
    """Check whether an active stepper satisfies the steady-state criteria.

    This check is valid for both the basic [step][photochem.EvoAtmosphere.step] pathway and the
    policy-managed [robust_step][photochem.EvoAtmosphere.robust_step] pathway. It does not advance the
    integration and requires that either stepper has first been initialized.

    Returns
    -------
    bool
        True when the configured photochemical steady-state criteria are met.
    """
    cdef bool converged
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_check_for_convergence_wrapper(self._ptr, &converged, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return converged

  def initialize_stepper(self, ndarray[double, ndim=2] usol_start):
    """Initialize the basic CVODE stepping pathway at time zero.

    Advance this pathway with [step][photochem.EvoAtmosphere.step]. The caller is responsible for
    responding to solver failures, checking convergence, and deciding when to
    restart or stop. Robust recovery, scheduled restarts, and TOA-pressure
    maintenance are provided instead by [initialize_robust_stepper][photochem.EvoAtmosphere.initialize_robust_stepper] and
    [robust_step][photochem.EvoAtmosphere.robust_step]. Any existing stepper is replaced; call
    [destroy_stepper][photochem.EvoAtmosphere.destroy_stepper] when finished.

    Enabled TOA-pressure maintenance or periodic profile synchronization is
    rejected; use the robust stepper for these modes.

    Parameters
    ----------
    usol_start : ndarray, shape (nq, nz)
        Initial evolved gas and condensed-material number densities in
        molecules/cm^3.
    """   
    cdef char err[ERR_LEN+1]
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef ndarray usol_start_ = np.asfortranarray(usol_start)
    if usol_start_.shape[0] != nq or usol_start_.shape[1] != nz:
      raise PhotoException("usol_start must have shape (nq, nz).")
    ea_pxd.evoatmosphere_initialize_stepper_wrapper(self._ptr, &nq, &nz,  <double *>usol_start_.data, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    
  def step(self):
    """Advance the basic CVODE pathway by one internal solver step.

    [initialize_stepper][photochem.EvoAtmosphere.initialize_stepper] must have been called first. This low-level
    pathway does not perform robust failure recovery, scheduled restarts,
    convergence management, or TOA-pressure maintenance; the caller is
    responsible for that policy. Use [robust_step][photochem.EvoAtmosphere.robust_step] for the policy-managed
    pathway.

    Returns
    -------
    float
        Current integration time in seconds.
    """
    cdef char err[ERR_LEN+1]
    cdef double tn = ea_pxd.evoatmosphere_step_wrapper(self._ptr, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return tn
    
  def destroy_stepper(self):
    """Destroy the active basic or robust CVODE stepper and integration resources.

    It is safe to call this method when no stepper is active.
    """
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_destroy_stepper_wrapper(self._ptr, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())

  def initialize_robust_stepper(self, ndarray[double, ndim=2] usol_start):
    """Initialize the policy-managed integration pathway at time zero.

    Advance this pathway with [robust_step][photochem.EvoAtmosphere.robust_step]. It uses the same underlying
    CVODE stepper as the basic pathway, while adding failure recovery, scheduled
    restarts, convergence management, and integration counters. Optional
    approximate TOA-pressure maintenance is configured through
    ``self.var.toa_pressure_maintenance`` and requires a persistent
    pressure-based temperature/eddy-diffusion profile. When enabled, the initial
    composition is prepared and the model top is brought inside the configured
    pressure band before CVODE starts. This preflight allows pressure-based
    atmosphere initialization to retain its requested domain endpoints. The
    accepted-step, failed-step, converged-but-restarted, and resync-failure
    counters are reset.

    A periodic pressure-temperature-eddy profile is synchronized with the
    supplied starting composition before CVODE starts. Basic stepping and
    ``evolve`` do not support periodic profile maintenance.

    Parameters
    ----------
    usol_start : ndarray, shape (nq, nz)
        Initial evolved gas and condensed-material number densities in
        molecules/cm^3.
    """   
    cdef char err[ERR_LEN+1]
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef ndarray usol_start_ = np.asfortranarray(usol_start)
    if usol_start_.shape[0] != nq or usol_start_.shape[1] != nz:
      raise PhotoException("usol_start must have shape (nq, nz).")
    ea_pxd.evoatmosphere_initialize_robust_stepper_wrapper(self._ptr, &nq, &nz,  <double *>usol_start_.data, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    
  def robust_step(self):
    """Advance the policy-managed integration pathway by one robust step.

    [initialize_robust_stepper][photochem.EvoAtmosphere.initialize_robust_stepper] must have been called first. Unlike the
    basic [step][photochem.EvoAtmosphere.step] pathway, this method manages failure recovery, scheduled
    restarts, convergence checks, and integration counters. A failed step is
    recovered from the last committed state without advancing logical time.
    Scheduled CVODE restarts preserve logical time and total counters, but
    discard segment-local convergence history. When
    ``self.var.toa_pressure_maintenance.enabled`` is true, TOA pressure is
    checked after each accepted step. Periodic pressure-temperature-eddy
    profiles are also checked against their relative mismatch tolerances.
    An extreme mismatch is corrected immediately. A smaller mismatch is
    corrected after chemistry converges or when the current integration
    segment restarts. When TOA maintenance is enabled, resync updates the grid
    and the profile together. Successful updates restart CVODE while preserving
    logical time and total counters. Convergence requires both chemistry and
    enabled maintenance to satisfy their criteria; chemistry must reconverge
    after a resync. Repeated chemistry-converged resyncs are limited by
    ``self.var.nconverged_but_restarted_limit``. Measurement failures and resync failures that preserve
    the previous atmosphere and stepper can be retried up to
    ``self.var.max_resync_failures``; ``self.wrk.n_resync_failures`` counts these
    failures and resets after successful resynchronization. Failures that leave
    state uncertain return an error immediately.

    Returns
    -------
    give_up : bool
         If True, then the algorithm thinks it is time to give up.
    converged : bool
        If True, then the integration has converged to a steady state.
    """
    cdef bool give_up, converged
    cdef char err[ERR_LEN+1]
    ea_pxd.evoatmosphere_robust_step_wrapper(self._ptr, &give_up, &converged, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    return give_up, converged

  def find_steady_state(self):
    """Run the policy-managed pathway until convergence or give-up.

    This convenience method initializes the robust stepper from the current
    ``self.wrk.usol``, then repeatedly calls [robust_step][photochem.EvoAtmosphere.robust_step]. It returns
    ``True`` on convergence and ``False`` if the robust policy gives up.

    Returns
    -------
    converged : bool
        If True, then the integration has converged to a steady state.
    """

    cdef bool converged, give_up
    converged = False

    self.initialize_robust_stepper(self.wrk.usol)

    while True:
      give_up, converged = self.robust_step()

      if give_up:
        converged = False
        return converged
      
      if converged:
        return converged

      PyErr_CheckSignals()

  def production_and_loss(self, str species, ndarray[double, ndim=2] usol):
    """Compute process-resolved production and loss rates for ``species``.

    The supplied atmosphere is prepared before rates are evaluated.
    Contributions are sorted from largest to smallest vertically integrated
    rate. Reactions, gas rainout, condensation and evaporation, custom rates,
    and Zahnle hydrogen escape are included. Evolved species additionally
    include internal vertical transport, lower and upper boundary fluxes, and
    distributed sources.

    Parameters
    ----------
    species : str
        Species name.
    usol : ndarray, shape (nq, nz)
        Evolved gas and condensed-material number densities in molecules/cm^3.

    Returns
    -------
    ProductionLoss
        Process-resolved production and loss information.
    """
    cdef bytes species_b = pystring2cstring(species)
    cdef char *species_c = species_b
    cdef char err[ERR_LEN+1]
    
    cdef int nq = self.dat.nq
    cdef int nz = self.var.nz
    cdef ndarray usol_ = np.asfortranarray(usol)
    if usol_.shape[0] != nq or usol_.shape[1] != nz:
      raise PhotoException("usol must have shape (nq, nz).")
      
    cdef pl_pxd.ProductionLoss *pl_ptr
    ea_pxd.evoatmosphere_production_and_loss_wrapper(self._ptr, species_c, &nq, &nz, <double *>usol_.data, &pl_ptr, err)
    if len(err.strip()) > 0:
      raise PhotoException(err.decode("utf-8").strip())
    pl = ProductionLoss()
    pl._ptr = pl_ptr
    return pl

  def mole_fraction_dict(self):
    """Return atmospheric structure and abundances from ``self.wrk.usol``.

    Gas values are volume mixing ratios. Particle values are condensed-material
    molecule equivalents divided by the total gas number density.

    Returns
    -------
    dict
        ``alt`` is altitude in cm, ``temp`` is temperature in K, ``pressure``
        is pressure in dyn/cm^2, ``density`` is total gas number density in
        molecules/cm^3, and each modeled species has an abundance profile.
    """   
    out = {}
    out['alt'] = self.var.z
    out['temp'] = self.var.temperature
    out['pressure'] = self.wrk.pressure
    out['density'] = self.wrk.density
    names = self.dat.species_names[:-2] # all but hv and M
    cdef ndarray usol = self.wrk.usol
    cdef ndarray densities = self.wrk.densities
    cdef ndarray density = self.wrk.density
    cdef int nq = self.dat.nq
    cdef int i
    # Evolving species
    for i in range(nq):
      out[names[i]] = usol[i,:]/density
    # Short lived species
    for i in range(self.dat.nsl):
      out[names[nq+i]] = densities[nq+i,:]/density
    return out
