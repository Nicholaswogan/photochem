module clima_radtran
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp, s_str_len
  use clima_radiation_tables, only: RadiationModel, CustomOptics, RTChannel, ClimaRadtranWrk, TAU_MODE_DZ, TAU_MODE_DLOG10P
  use clima_radiation_io, only: read_opacities, read_stellar_flux
  use clima_radiation_opacity, only: OpticalDepth, RadiationColumn, compute_depths
  use clima_radiation, only: RadiationBoundary, RadiationWork, init_work, init_channel, solve_channel, net_flux
  implicit none
  private
  public :: thermal_response
  public :: Radtran, RTChannel, ClimaRadtranWrk, TAU_MODE_DZ, TAU_MODE_DLOG10P

  ! Keep the unscaled solution until the climate solver accepts the column.
  type :: RadiationTrial
    type(ClimaRadtranWrk) :: ir, solar
    real(dp) :: enhancement = 1._dp
  end type

  !> Longwave and shortwave radiative-transfer model.
  !!
  !! Atmospheric arrays are ordered from the surface upward. Calling `radiate`
  !! or `TOA_fluxes` overwrites `wrk_ir`, `wrk_sol`, and `f_total`.
  type :: Radtran

    integer :: ng
    character(s_str_len), allocatable :: species_names(:) ! (ng) copy of species names

    integer :: np
    character(s_str_len), allocatable :: particle_names(:)

    ! number of layers
    integer :: nz

    type(RTChannel) :: ir, sol
    type(RadiationModel), private :: model
    type(CustomOptics), private :: custom
    type(RadiationWork), private :: work
    type(OpticalDepth), private :: optics
    logical, private :: has_opacity = .false., has_solar = .false.
    type(RadiationTrial) :: trial

    real(dp) :: diurnal_fac = 0.5_dp
    real(dp), allocatable :: zenith_u(:) !! Cosines of the solar zenith angles.
    real(dp), allocatable :: zenith_weights(:)
    !> Surface albedo in each solar spectral bin, shape `(sol%nw)`.
    real(dp), allocatable :: surface_albedo(:)
    !> Surface emissivity in each longwave spectral bin, shape `(ir%nw)`.
    real(dp), allocatable :: surface_emissivity(:)
    !> Use a hard lower boundary when true and a diffusion boundary when false.
    logical :: has_hard_surface = .true.
    !> Dimensionless minimum optical depth used by the longwave two-stream
    !! thin-layer guard.
    real(dp) :: ir_tau_min = 1.0e-6_dp
    !> Stellar spectral flux from the input file, shape `(sol%nw)` (mW/m^2/Hz),
    !! before multiplication by `photon_scale_factor`.
    real(dp), allocatable :: photons_sol(:)
    !> Dimensionless multiplier applied to `photons_sol`.
    real(dp) :: photon_scale_factor = 1.0_dp

    type(ClimaRadtranWrk) :: wrk_ir
    type(ClimaRadtranWrk) :: wrk_sol
    real(dp), allocatable :: f_total(:) !! Net downward flux at the nz+1 interfaces (mW/m^2).

  contains
    procedure :: radiate => Radtran_radiate
    procedure, private :: check_radiation_inputs
    procedure :: stage_radiation
    procedure :: publish_radiation
    procedure :: TOA_fluxes => Radtran_TOA_fluxes
    procedure :: set_bolometric_flux => Radtran_set_bolometric_flux
    procedure :: bolometric_flux => Radtran_bolometric_flux
    procedure :: skin_temperature => Radtran_skin_temperature
    procedure :: equilibrium_temperature => Radtran_equilibrium_temperature
    procedure :: opacities2yaml => Radtran_opacities2yaml
    procedure :: apply_radiation_enhancement => Radtran_apply_radiation_enhancement
    procedure :: set_custom_optical_properties => Radtran_set_custom_optical_properties
    procedure :: unset_custom_optical_properties => Radtran_unset_custom_optical_properties
  end type

  interface Radtran
    module procedure :: create_Radtran_files, create_Radtran_settings
  end interface

contains

  ! Net downward longwave flux derivative (W/m^2/K) at the most recent
  ! optical state. Both axes start at the surface. Call before staging
  ! another column, which would overwrite these optical properties.
  subroutine thermal_response(rad, temp, h, err)
    use clima_const, only: pi, plank, k_boltz_si
    use clima_eqns, only: planck_fcn
    use clima_radiation_transfer, only: thermal_response_band
    use clima_radiation_opacity, only: worker_count
    type(Radtran), intent(in) :: rad
    real(dp), intent(in) :: temp(rad%nz+1)
    real(dp), intent(out) :: h(rad%nz+1,rad%nz+1)
    character(:), allocatable, intent(out) :: err
    real(dp), allocatable :: src(:,:), band(:,:), total(:,:)
    real(dp) :: db(rad%nz+1), nu, x, t
    integer :: m, i, j, k, l, threads

    if (.not.rad%has_opacity) then
      err = 'Thermal response requires a column with computed opacity'
      return
    endif
    m = rad%nz+1
    allocate(total(m,m))
    total = 0
    threads = worker_count(rad%ir%nw)
    !$omp parallel num_threads(threads) private(src,band,db,nu,x,t,i,j,k,l)
    allocate(src(m,m),band(m,m))
    !$omp do ordered schedule(static,1)
    do j = 1,rad%ir%nw
      nu = 0.5_dp*(rad%ir%freq(j)+rad%ir%freq(j+1))
      do i = 1,m
        t = temp(m+1-i)
        x = plank*nu/(k_boltz_si*t)
        db(i) = planck_fcn(nu,t)*x/(t*(1-exp(-x)))
      enddo
      db = db*(pi*0.001_dp*(rad%ir%freq(j)-rad%ir%freq(j+1)))
      l = rad%ir%ind_start+j-1
      band = 0
      do k = 1,size(rad%model%weights)
        call thermal_response_band(m-1,rad%optics%tau(:,k,l),rad%optics%omega(:,k,l),rad%optics%g(:,l), &
          rad%surface_emissivity(j),rad%has_hard_surface,rad%ir_tau_min,db*rad%model%weights(k),band,src)
      enddo
      ! Sum in wavelength order regardless of the number of workers.
      !$omp ordered
      total = total+band
      !$omp end ordered
    enddo
    !$omp end do
    deallocate(src,band)
    !$omp end parallel
    do j = 1,m
      h(:,j) = total(m+1-j,m:1:-1)
    enddo
    if (.not.all(ieee_is_finite(h))) err = 'Nonfinite thermal flux derivative'
  end subroutine

  function create_Radtran_files(settings_f, star_f, num_zenith_angles, surface_albedo, nz, datadir, err) result(rad)
    use clima_types, only: ClimaSettings

    character(*), intent(in) :: settings_f
    character(*), intent(in) :: star_f
    integer, intent(in) :: num_zenith_angles
    real(dp), intent(in) :: surface_albedo
    integer, intent(in) :: nz
    character(*), intent(in) :: datadir
    character(:), allocatable, intent(out) :: err

    type(Radtran) :: rad

    type(ClimaSettings) :: s

    s = ClimaSettings(settings_f, err)
    if (allocated(err)) return

    if (.not. allocated(s%gases)) then
      err = '"'//settings_f//'/optical-properties/gases" does not exist'
      return
    endif

    if (.not. allocated(s%particles)) allocate(s%particles(0))

    rad = create_Radtran_settings(s%gases, s%particles, s, star_f, num_zenith_angles, surface_albedo, &
                                  nz, datadir, err)
    if (allocated(err)) return

  end function

  !> Construct a radiative-transfer model from parsed settings and explicit
  !! gas and particle names.
  function create_Radtran_settings(species_names, particle_names, s, star_f, num_zenith_angles, &
                                    surface_albedo, nz, datadir, err) result(rad)
    use clima_types, only: ClimaSettings
    use clima_eqns, only: zenith_angles_and_weights
    use clima_const, only: pi

    character(*), intent(in) :: species_names(:)
    character(*), intent(in) :: particle_names(:)
    type(ClimaSettings), intent(in) :: s
    character(*), intent(in) :: star_f
    integer, intent(in) :: num_zenith_angles
    real(dp), intent(in) :: surface_albedo
    integer, intent(in) :: nz
    character(*), intent(in) :: datadir
    character(:), allocatable, intent(out) :: err

    type(Radtran) :: rad

    if (nz < 1) then
      err = '"nz" cannot be less than 1.'
      return
    endif
    if (num_zenith_angles < 1) then
      err = 'At least one solar zenith angle is required'
      return
    endif

    rad%ng = size(species_names)
    rad%species_names = species_names
    rad%np = size(particle_names)
    rad%particle_names = particle_names
    rad%nz = nz

    allocate(rad%zenith_u(num_zenith_angles))
    allocate(rad%zenith_weights(num_zenith_angles))
    call zenith_angles_and_weights(num_zenith_angles, rad%zenith_u, rad%zenith_weights)
    rad%zenith_u = cos(rad%zenith_u*pi/180.0_dp)

    call read_opacities(datadir,s,species_names,particle_names,rad%model,rad%ir,rad%sol,err)
    if (allocated(err)) return
    call init_work(rad%model,nz,rad%work,rad%optics)

    allocate(rad%surface_albedo(rad%sol%nw))
    rad%surface_albedo(:) = surface_albedo

    allocate(rad%surface_emissivity(rad%ir%nw))
    rad%surface_emissivity(:) = 1.0_dp

    if (s%planet_is_present) rad%photon_scale_factor = s%photon_scale_factor
    ! photons hitting the planet
    allocate(rad%photons_sol(rad%sol%nw))
    call read_stellar_flux(star_f, rad%sol%wavl, rad%photons_sol, err)
    if (allocated(err)) return

    call init_channel(nz,rad%ir%nw,rad%wrk_ir)
    call init_channel(nz,rad%sol%nw,rad%wrk_sol)
    call init_channel(nz,rad%ir%nw,rad%trial%ir)
    call init_channel(nz,rad%sol%nw,rad%trial%solar)
    allocate(rad%f_total(nz+1))

  end function

  !> Compute longwave and, optionally, shortwave radiative transfer.
  !!
  !! Atmospheric inputs have `nz` layers ordered from the surface upward.
  !! Particle inputs are required together when the model contains particles.
  !! By default both opacity and solar radiation are recomputed. Setting
  !! `compute_opacity` false reuses the previously prepared opacity, and setting
  !! `compute_solar` false leaves the current shortwave result unchanged.
  subroutine Radtran_radiate(self, T_surface, T, P, densities, dz, pdensities, radii, &
                            compute_solar, compute_opacity, scale_height, err)
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: T_surface !! Surface temperature (K).
    real(dp), intent(in) :: T(:) !! Layer temperature, shape `(nz)` (K).
    real(dp), intent(in) :: P(:) !! Layer pressure, shape `(nz)` (bar).
    real(dp), intent(in) :: densities(:,:) !! Gas number densities, shape `(nz,ng)` (molecules/cm^3).
    real(dp), optional, target, intent(in) :: pdensities(:,:) !! Particle number densities, shape `(nz,np)` (particles/cm^3).
    real(dp), optional, target, intent(in) :: radii(:,:) !! Particle radii, shape `(nz,np)` (cm).
    logical, optional, intent(in) :: compute_solar
    logical, optional, intent(in) :: compute_opacity
    real(dp), intent(in) :: dz(:) !! Layer thickness, shape `(nz)` (cm).
    ! Required when recomputing custom opacity in TAU_MODE_DLOG10P mode.
    ! The conversion uses dtau*dz/(scale_height*ln(10)), evaluated at layer centers.
    real(dp), optional, intent(in) :: scale_height(:) !! Hydrostatic pressure scale height, shape `(nz)` (cm).

    character(:), allocatable, intent(out) :: err
    logical :: compute_solar_, compute_opacity_

    compute_solar_ = .true.
    if (present(compute_solar)) compute_solar_ = compute_solar
    compute_opacity_ = .true.
    if (present(compute_opacity)) compute_opacity_ = compute_opacity
    call self%stage_radiation(T_surface,T,P,densities,dz,pdensities,radii,scale_height,compute_solar_,compute_opacity_,err)
    if (.not.allocated(err)) call self%publish_radiation()
  end subroutine

  ! Compute into reusable buffers. Trial fluxes may be discarded by RCE.
  subroutine stage_radiation(self, ts, temperature, pressure, density, dz, pdensities, radii, height, &
                                   compute_solar, compute_opacity, err)
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: ts
    real(dp), target, intent(in) :: temperature(:), pressure(:), density(:,:), dz(:)
    real(dp), optional, target, intent(in) :: pdensities(:,:), radii(:,:), height(:)
    logical, intent(in) :: compute_solar, compute_opacity
    character(:), allocatable, intent(out) :: err
    type(RadiationColumn) :: column
    type(RadiationBoundary) :: boundary

    call self%check_radiation_inputs(temperature,pressure,density,dz,pdensities,radii,err)
    if (allocated(err)) return
    if (.not.ieee_is_finite(ts) .or. ts <= 0 .or. any(.not.ieee_is_finite(temperature)) .or. any(temperature <= 0)) then
      err = 'Radiation requires positive finite temperatures'
      return
    endif
    if (size(self%surface_emissivity) /= self%ir%nw .or. .not.ieee_is_finite(self%ir_tau_min) .or. self%ir_tau_min < 0) then
      err = 'Expected one emissivity per thermal band and a nonnegative ir_tau_min'
      return
    endif
    if (compute_solar) then
      if (size(self%surface_albedo) /= self%sol%nw .or. size(self%photons_sol) /= self%sol%nw .or. &
          size(self%zenith_u) == 0 .or. size(self%zenith_u) /= size(self%zenith_weights)) then
        err = 'Inconsistent dimensions for solar radiation inputs'
        return
      endif
      if (any(.not.ieee_is_finite(self%zenith_u)) .or. any(self%zenith_u <= 0) .or. any(self%zenith_u > 1)) then
        err = 'Solar zenith cosines must be in (0,1]'
        return
      endif
    endif

    column%temperature => temperature
    column%pressure => pressure
    column%density => density
    column%dz => dz
    if (present(radii)) column%radius => radii
    if (present(pdensities)) column%particles => pdensities
    if (present(height)) column%height => height

    boundary%surface_temperature = ts
    boundary%tau_min = self%ir_tau_min
    boundary%hard_surface = self%has_hard_surface
    boundary%emissivity => self%surface_emissivity
    boundary%albedo => self%surface_albedo
    boundary%stellar => self%photons_sol
    boundary%photon_scale = self%photon_scale_factor
    boundary%mu => self%zenith_u
    boundary%weights => self%zenith_weights
    boundary%diurnal_factor = self%diurnal_fac

    associate(a => self%trial)
      if (.not.compute_solar .and. .not.self%has_solar) then
        err = 'Compute solar radiation before requesting reuse'
        return
      endif
      if (compute_opacity) then
        self%has_opacity = .false.
        call compute_depths(self%model,column,self%custom,self%work%opacity,self%optics,err)
        if (allocated(err)) return
        self%has_opacity = .true.
      else if (.not.self%has_opacity) then
        err = 'Compute the optical depths before requesting reuse'
        return
      endif

      call solve_channel(self%model,self%ir,column,boundary,self%optics,self%work,a%ir)
      if (compute_solar) then
        call solve_channel(self%model,self%sol,column,boundary,self%optics,self%work,a%solar)
        a%enhancement = 1
        self%has_solar = .true.
      endif
      if (any(.not.ieee_is_finite(a%ir%fup_n)) .or. any(.not.ieee_is_finite(a%ir%fdn_n)) .or. &
          any(.not.ieee_is_finite(a%solar%fup_n)) .or. any(.not.ieee_is_finite(a%solar%fdn_n))) then
        self%has_opacity = .false.
        self%has_solar = .false.
        err = 'Nonfinite radiation flux'
      endif
    end associate
  end subroutine

  subroutine publish_radiation(self)
    class(Radtran), intent(inout) :: self
    associate(a => self%trial)
      if (.not.self%has_solar .or. .not.self%has_opacity) return
      call copy_channel(a%ir,1._dp,self%wrk_ir)
      call copy_channel(a%solar,a%enhancement,self%wrk_sol)
      call net_flux(a%ir,a%solar,a%enhancement,self%f_total)
    end associate
  end subroutine

  subroutine copy_channel(source, factor, dest)
    type(ClimaRadtranWrk), intent(in) :: source
    real(dp), intent(in) :: factor
    type(ClimaRadtranWrk), intent(inout) :: dest
    dest%fup_n(:) = factor*source%fup_n
    dest%fdn_n(:) = factor*source%fdn_n
    dest%fup_a(:,:) = factor*source%fup_a
    dest%fdn_a(:,:) = factor*source%fdn_a
    dest%amean(:,:) = source%amean
    dest%tau_band(:,:) = source%tau_band
  end subroutine
  !> Compute radiative transfer and return the top-of-atmosphere incoming
  !! stellar radiation and outgoing longwave radiation.
  !!
  !! Inputs and side effects are identical to `radiate`. Returned fluxes are in
  !! mW/m^2 and are positive in their named directions.
  subroutine Radtran_TOA_fluxes(self, T_surface, T, P, densities, dz, pdensities, radii, &
      compute_solar, compute_opacity, ISR, OLR, scale_height, err)
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: T_surface !! Surface temperature (K).
    real(dp), intent(in) :: T(:) !! Layer temperature, shape `(nz)` (K).
    real(dp), intent(in) :: P(:) !! Layer pressure, shape `(nz)` (bar).
    real(dp), intent(in) :: densities(:,:) !! Gas number densities, shape `(nz,ng)` (molecules/cm^3).
    real(dp), intent(in) :: dz(:) !! Layer thickness, shape `(nz)` (cm).
    real(dp), optional, target, intent(in) :: pdensities(:,:) !! Particle number densities, shape `(nz,np)` (particles/cm^3).
    real(dp), optional, target, intent(in) :: radii(:,:) !! Particle radii, shape `(nz,np)` (cm).
    logical, optional, intent(in) :: compute_solar
    logical, optional, intent(in) :: compute_opacity
    real(dp), intent(out) :: ISR, OLR
    ! Required when recomputing custom opacity in TAU_MODE_DLOG10P mode.
    ! The conversion uses dtau*dz/(scale_height*ln(10)), evaluated at layer centers.
    real(dp), optional, intent(in) :: scale_height(:) !! Hydrostatic pressure scale height, shape `(nz)` (cm).

    character(:), allocatable, intent(out) :: err
    call self%radiate(T_surface, T, P, densities, dz, pdensities, radii, &
                      compute_solar, compute_opacity, scale_height, err)
    if (allocated(err)) return

    ISR = (self%wrk_sol%fdn_n(self%nz+1) - self%wrk_sol%fup_n(self%nz+1)) ! Incoming short wave
    OLR = - (self%wrk_ir%fdn_n(self%nz+1) - self%wrk_ir%fup_n(self%nz+1)) ! Outgoing long wave

  end subroutine

  !> Set the bolometric stellar flux by adjusting `photon_scale_factor`.
  subroutine Radtran_set_bolometric_flux(self, flux)
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: flux !! Bolometric stellar flux at the planet (W/m^2).
    self%photon_scale_factor = 1.0_dp
    self%photon_scale_factor = flux/self%bolometric_flux()
    self%has_solar = .false.
  end subroutine

  !> Return the bolometric stellar flux at the planet (W/m^2).
  function Radtran_bolometric_flux(self) result(flux)
    class(Radtran), target, intent(inout) :: self
    real(dp) :: flux !! Bolometric stellar flux (W/m^2).
    integer :: i

    flux = 0.0_dp
    do i = 1,self%sol%nw
      flux = flux + self%photons_sol(i)*(self%sol%freq(i) - self%sol%freq(i+1))
    enddo
    flux = self%photon_scale_factor*flux/1.0e3_dp

  end function

  !> Return the radiative skin temperature (K) for a Bond albedo.
  function Radtran_skin_temperature(self, bond_albedo) result(T_skin)
    use clima_eqns, only: skin_temperature
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: bond_albedo !! Dimensionless Bond albedo.
    real(dp) :: T_skin !! Skin temperature (K).
    T_skin = skin_temperature(self%bolometric_flux(), bond_albedo)
  end function

  !> Return the planetary equilibrium temperature (K) for a Bond albedo.
  function Radtran_equilibrium_temperature(self, bond_albedo) result(T_eq)
    use clima_eqns, only: equilibrium_temperature
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: bond_albedo !! Dimensionless Bond albedo.
    real(dp) :: T_eq !! Equilibrium temperature (K).
    T_eq = equilibrium_temperature(self%bolometric_flux(), bond_albedo)
  end function

  !> Return a YAML fragment describing all configured model opacities.
  function Radtran_opacities2yaml(self) result(out)
    class(Radtran), intent(in) :: self
    character(:), allocatable :: out
    out = self%model%description
  end function

  ! Always apply the multiplier to the original solar solution. Photon
  ! intensity and the stellar spectrum are independent of redistribution.
  subroutine Radtran_apply_radiation_enhancement(self, rad_enhancement)
    class(Radtran), intent(inout) :: self
    real(dp), intent(in) :: rad_enhancement
    self%trial%enhancement = rad_enhancement
    call self%publish_radiation()
  end subroutine

  subroutine check_radiation_inputs(self, T, P, densities, dz, pdensities, radii, err)
    class(Radtran), intent(in) :: self
    real(dp), intent(in) :: T(:)
    real(dp), intent(in) :: P(:)
    real(dp), intent(in) :: densities(:,:)
    real(dp), intent(in) :: dz(:)
    real(dp), optional, target, intent(in) :: pdensities(:,:), radii(:,:)
    character(:), allocatable, intent(out) :: err

    if (present(pdensities) .neqv. present(radii)) then
      err = 'Both pdensities and radii must be arguments.'
      return
    endif
    if (self%np > 0) then
      if (.not. present(radii)) then
        err = 'The model contains particles but "pdensities" and "radii" are not arguments.'
        return
      endif
    endif

    call check_dimensions(self%nz, self%ng, T, P, densities, dz, err)
    if (allocated(err)) return
    if (present(radii)) then
      call check_dimensions_p(self%nz, self%np, pdensities, radii, err)
      if (allocated(err)) return
    endif

  end subroutine

  subroutine check_dimensions_p(nz, np, pdensities, radii, err)
    integer, intent(in) :: nz, np
    real(dp), intent(in) :: pdensities(:,:)
    real(dp), intent(in) :: radii(:,:)
    character(:), allocatable, intent(out) :: err

    if (size(pdensities,1) /= nz .or. size(pdensities,2) /= np) then
      err = '"pdensities" has the wrong input dimension.'
      return
    endif

    if (size(radii,1) /= nz .or. size(radii,2) /= np) then
      err = '"radii" has the wrong input dimension.'
      return
    endif

  end subroutine

  subroutine check_dimensions(nz, ng, T, P, densities, dz, err)
    integer, intent(in) :: nz, ng
    real(dp), intent(in) :: T(:) !! (nz) Temperature (K)
    real(dp), intent(in) :: P(:) !! (nz) Pressure (bars)
    real(dp), intent(in) :: densities(:,:) !! Gas number densities, shape `(nz,ng)` (molecules/cm^3).
    real(dp), intent(in) :: dz(:) !! (nz) thickness of each layer (cm)
    character(:), allocatable, intent(out) :: err

    if (size(T) /= nz) then
      err = '"T" has the wrong input dimension.'
      return
    endif
    if (size(P) /= nz) then
      err = '"P" has the wrong input dimension.'
      return
    endif
    if (size(densities,1) /= nz .or. size(densities,2) /= ng) then
      err = '"densities" has the wrong input dimension.'
      return
    endif
    if (size(dz) /= nz) then
      err = '"dz" has the wrong input dimension.'
      return
    endif

  end subroutine

  !> Set pressure-dependent custom optical properties.
  !!
  !! All property arrays have shape `(size(P),size(wv))`. Pressure must be
  !! strictly decreasing and wavelengths strictly increasing. Both grids must
  !! be positive. The profiles are retained as interpolation data for subsequent
  !! opacity calculations.
  !! TAU_MODE_DZ interprets dtau as positive extinction per cm.
  !! TAU_MODE_DLOG10P interprets dtau as positive extinction per pressure decade.
  !! The latter requires scale_height during opacity calculation and uses the
  !! midpoint approximation dtau*dz/(scale_height*ln(10)).
  subroutine Radtran_set_custom_optical_properties(self, wv, P, dtau, w0, g0, tau_mode, err)
    use futils, only: interp
    class(Radtran), intent(inout) :: self
    real(dp), intent(in) :: wv(:) !! Wavelengths (nm).
    real(dp), intent(in) :: P(:) !! Pressure grid (dyn/cm^2).
    real(dp), intent(in) :: dtau(:,:) !! Extinction per cm or per pressure decade, according to tau_mode.
    real(dp), intent(in) :: w0(:,:) !! Dimensionless single-scattering albedo.
    real(dp), intent(in) :: g0(:,:) !! Dimensionless asymmetry parameter.

    integer, intent(in) :: tau_mode !! TAU_MODE_DZ or TAU_MODE_DLOG10P.

    character(:), allocatable, intent(out) :: err
    real(dp), allocatable :: wv1(:), dtau_tmp(:,:), w0_tmp(:,:), g0_tmp(:,:)
    integer :: i, j, ierr

    if (tau_mode /= TAU_MODE_DZ .and. tau_mode /= TAU_MODE_DLOG10P) then
      err = 'Invalid tau_mode in set_custom_optical_properties'
      return
    endif

    ! Check inputs
    if (size(wv) < 2 .or. size(P) < 2) then
      err = 'Custom optics require at least two pressures and wavelengths'
      return
    endif
    if (any(.not.ieee_is_finite(wv)) .or. any(.not.ieee_is_finite(P))) then
      err = 'Custom optics coordinates must be finite'
      return
    endif
    if (any(wv <= 0.0_dp)) then
      err = 'All elements of `wv` must be larger than zero'
      return
    endif
    if (any(P <= 0.0_dp)) then
      err = 'All elements of `P` must be larger than zero'
      return
    endif
    if (any(wv(2:) <= wv(:size(wv)-1)) .or. any(P(2:) >= P(:size(P)-1))) then
      err = 'Custom optics require increasing wavelength and decreasing pressure'
      return
    endif
    if (any(shape(dtau) /= [size(P),size(wv)]) .or. any(shape(w0) /= shape(dtau)) .or. &
        any(shape(g0) /= shape(dtau))) then
      err = 'Expected optical property arrays with shape (pressure,wavelength)'
      return
    endif
    if (any(.not.ieee_is_finite(dtau)) .or. any(.not.ieee_is_finite(w0)) .or. &
        any(.not.ieee_is_finite(g0))) then
      err = 'Custom optical properties must be finite'
      return
    endif
    if (any(dtau < 0.0_dp) .or. any(w0 < 0.0_dp) .or. any(w0 > 1.0_dp) .or. &
        any(abs(g0) > 1.0_dp)) then
      err = 'Custom optics require dtau >= 0, 0 <= w0 <= 1, and -1 <= g0 <= 1'
      return
    endif

    allocate(wv1(size(self%model%wavl)-1))
    allocate(dtau_tmp(size(P),size(self%model%wavl)-1))
    allocate(w0_tmp(size(P),size(self%model%wavl)-1))
    allocate(g0_tmp(size(P),size(self%model%wavl)-1))

    ! Midpoint wavelength
    wv1 = 0.5_dp*(self%model%wavl(2:) + self%model%wavl(1:size(self%model%wavl)-1))

    ! At each pressure, interpolate to the wavelength grid
    do i = 1,size(P)
      j = size(P) + 1 - i
      call interp(wv1, wv, dtau(i,:), dtau_tmp(j,:), ierr=ierr)
      if (ierr /= 0) then
        err = 'Interpolation error in `set_custom_optical_properties`'
        return
      endif
      call interp(wv1, wv, w0(i,:), w0_tmp(j,:), ierr=ierr)
      if (ierr /= 0) then
        err = 'Interpolation error in `set_custom_optical_properties`'
        return
      endif
      call interp(wv1, wv, g0(i,:), g0_tmp(j,:), ierr=ierr)
      if (ierr /= 0) then
        err = 'Interpolation error in `set_custom_optical_properties`'
        return
      endif
    enddo

    ! Commit only after validation and spectral interpolation succeed.
    self%custom%mode = tau_mode
    self%custom%logp = log10(P(size(P):1:-1))
    call move_alloc(dtau_tmp,self%custom%extinction)
    call move_alloc(w0_tmp,self%custom%albedo)
    call move_alloc(g0_tmp,self%custom%asymmetry)
    self%has_opacity = .false.
    self%has_solar = .false.
  end subroutine

  subroutine Radtran_unset_custom_optical_properties(self)
    class(Radtran), intent(inout) :: self
    self%custom = CustomOptics()
    self%has_opacity = .false.
    self%has_solar = .false.
  end subroutine
end module
