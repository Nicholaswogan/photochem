module clima_radtran
  use clima_const, only: dp, s_str_len
  use clima_radtran_types, only: OpticalProperties, OpticalPropertiesWork, OpticalPropertiesResult
  use clima_radtran_types, only: ClimaRadtranWrk, LineCoefficients, read_optical_properties
  use clima_radiation_tables, only: RadiationModel, prepare_tables
  use clima_radiation_opacity, only: OpticalDepth
  use clima_radiation, only: RadiationWork, init_work, init_channel
  use clima_radtran_types, only: RTChannel, RadiateWork, TAU_MODE_DZ, TAU_MODE_DLOG10P
  implicit none
  private

  public :: ClimaRadtranWrk ! Work type that holds results
  public :: Radtran ! IR and solar radiative transfer
  public :: TAU_MODE_DZ, TAU_MODE_DLOG10P
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!! IR and Solar Radiative Transfer !!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! The adapter owns the prepared optics and unscaled results. Reuse is
  ! explicit. An RCE trial can finish without publishing either channel.
  type :: LayerAdding
    type(RadiationModel) :: model
    type(RadiationWork) :: work
    type(OpticalDepth) :: optics
    type(ClimaRadtranWrk) :: ir, solar
    real(dp), allocatable :: flux(:)
    logical :: has_opacity = .false., has_solar = .false.
    logical :: centered = .false.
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
  
    !!! Optical properties !!!
    type(OpticalProperties) :: op
    type(OpticalPropertiesWork) :: opw
    type(OpticalPropertiesResult) :: opr

    type(RTChannel) :: ir
    type(RTChannel) :: sol
    type(RadiateWork) :: rw
    type(LayerAdding), allocatable :: adding
    
    real(dp) :: diurnal_fac = 0.5_dp
    real(dp), allocatable :: zenith_u(:) !! Cosines of the solar zenith angles.
    real(dp), allocatable :: zenith_weights(:)
    !> Surface albedo in each solar spectral bin, shape `(sol%nw)`.
    real(dp), allocatable :: surface_albedo(:) 
    !> Surface emissivity in each longwave spectral bin, shape `(ir%nw)`.
    real(dp), allocatable :: surface_emissivity(:) 
    !> If true, use a hard-surface lower thermal boundary; if false, use
    !> a gas-giant style no-hard-surface diffusion boundary.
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
    real(dp), allocatable :: f_total(:)
    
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
    module procedure :: create_Radtran_1, create_Radtran_2
    module procedure :: create_Radtran_files, create_Radtran_settings
  end interface

  interface
    module subroutine stage_radiation(self, ts, temperature, pressure, density, dz, pdensities, radii, height, &
                                     compute_solar, compute_opacity, err)
      class(Radtran), target, intent(inout) :: self
      real(dp), intent(in) :: ts
      real(dp), target, intent(in) :: temperature(:), pressure(:), density(:,:), dz(:)
      real(dp), optional, target, intent(in) :: pdensities(:,:), radii(:,:), height(:)
      logical, intent(in) :: compute_solar, compute_opacity
      character(:), allocatable, intent(out) :: err
    end subroutine
    module subroutine publish_radiation(self)
      class(Radtran), intent(inout) :: self
    end subroutine
  end interface
  
contains

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!! IR and Solar Radiative Transfer !!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! Preserve the two original positional constructors, with err last.
  function create_Radtran_1(settings_f, star_f, num_zenith_angles, surface_albedo, nz, datadir, err) result(rad)
    character(*), intent(in) :: settings_f, star_f, datadir
    integer, intent(in) :: num_zenith_angles, nz
    real(dp), intent(in) :: surface_albedo
    character(:), allocatable, intent(out) :: err
    type(Radtran) :: rad
    rad = create_Radtran_files(settings_f,star_f,num_zenith_angles,surface_albedo,nz,datadir,'legacy',err=err)
  end function

  function create_Radtran_2(species_names, particle_names, s, star_f, num_zenith_angles, &
                            surface_albedo, nz, datadir, err) result(rad)
    use clima_types, only: ClimaSettings
    character(*), intent(in) :: species_names(:), particle_names(:), star_f, datadir
    type(ClimaSettings), intent(in) :: s
    integer, intent(in) :: num_zenith_angles, nz
    real(dp), intent(in) :: surface_albedo
    character(:), allocatable, intent(out) :: err
    type(Radtran) :: rad
    rad = create_Radtran_settings(species_names,particle_names,s,star_f,num_zenith_angles, &
                                  surface_albedo,nz,datadir,'legacy',err=err)
  end function

  !> Construct a radiative-transfer model from a Clima settings file.
  !!
  !! The settings must define gas opacity information. Invalid files, missing
  !! data, and invalid dimensions are reported through `err`.
  function create_Radtran_files(settings_f, star_f, num_zenith_angles, surface_albedo, nz, datadir, &
                                 radiation_backend, centered, err) result(rad)
    use clima_types, only: ClimaSettings
    
    logical, optional, intent(in) :: centered
    character(*), intent(in) :: settings_f, radiation_backend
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
                                  nz, datadir, radiation_backend, centered, err)
    if (allocated(err)) return
    
  end function
  
  !> Construct a radiative-transfer model from parsed settings and explicit
  !! gas and particle names.
  function create_Radtran_settings(species_names, particle_names, s, star_f, num_zenith_angles, &
                                    surface_albedo, nz, datadir, radiation_backend, centered, err) result(rad)
    use clima_radtran_types, only: SolarChannel, IRChannel, read_stellar_flux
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

    character(*), intent(in) :: radiation_backend
    logical, optional, intent(in) :: centered
    type(LineCoefficients), allocatable :: lines(:)
    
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
    if (rad%np > 0) then
      rad%particle_names = particle_names
    endif
    rad%nz = nz

    allocate(rad%zenith_u(num_zenith_angles))
    allocate(rad%zenith_weights(num_zenith_angles))
    call zenith_angles_and_weights(num_zenith_angles, rad%zenith_u, rad%zenith_weights)
    rad%zenith_u = cos(rad%zenith_u*pi/180.0_dp)

    if (.not. allocated(s%op)) then
      err = '"'//s%filename//'/optical-properties" does not contain opacity information.'
      return
    endif
    select case (radiation_backend)
    case ('legacy')
      if (present(centered)) then
        if (centered) then
          err = 'Centered thermal emission requires radiation_backend="adding"'
          return
        endif
      endif
      rad%op = OpticalProperties(datadir, species_names, particle_names, s%op, err)
      if (allocated(err)) return
      rad%opw = OpticalPropertiesWork(rad%op, rad%nz)
      rad%opr = OpticalPropertiesResult(rad%op, rad%nz)
      rad%rw = RadiateWork(rad%op%nw, rad%nz)
    case ('adding')
      allocate(rad%adding)
      if (present(centered)) rad%adding%centered = centered
      call read_optical_properties(datadir, species_names, particle_names, s%op, rad%op, lines, err)
      if (allocated(err)) return
      call prepare_tables(rad%op, lines, rad%adding%model, err)
      if (allocated(err)) return
      call init_work(rad%adding%model, nz, rad%adding%work, rad%adding%optics)
    case default
      err = 'radiation_backend must be "legacy" or "adding"'
      return
    end select
    
    rad%ir = RTChannel(datadir, IRChannel, s%wavelength_bins_file, rad%op, err)
    if (allocated(err)) return
    rad%sol = RTChannel(datadir, SolarChannel, s%wavelength_bins_file, rad%op, err)
    if (allocated(err)) return

    allocate(rad%surface_albedo(rad%sol%nw))
    rad%surface_albedo(:) = surface_albedo

    allocate(rad%surface_emissivity(rad%ir%nw))
    rad%surface_emissivity(:) = 1.0_dp

    if (s%planet_is_present) rad%photon_scale_factor = s%photon_scale_factor
    ! photons hitting the planet
    allocate(rad%photons_sol(rad%sol%nw))
    call read_stellar_flux(star_f, rad%sol%nw, rad%sol%wavl, rad%photons_sol, err)
    if (allocated(err)) return

    call init_channel(nz,rad%ir%nw,rad%wrk_ir)
    call init_channel(nz,rad%sol%nw,rad%wrk_sol)
    if (allocated(rad%adding)) then
      allocate(rad%adding%flux(nz+1))
      call init_channel(nz,rad%ir%nw,rad%adding%ir)
      call init_channel(nz,rad%sol%nw,rad%adding%solar)
    endif

    ! total flux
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
    use clima_radtran_radiate, only: radiate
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

    type(ClimaRadtranWrk), pointer :: wrk_ir
    type(ClimaRadtranWrk), pointer :: wrk_sol
    
    wrk_ir => self%wrk_ir
    wrk_sol => self%wrk_sol                                    
    
    compute_solar_ = .true.
    if (present(compute_solar)) then
      compute_solar_ = compute_solar
    endif
    compute_opacity_ = .true.
    if (present(compute_opacity)) then
      compute_opacity_ = compute_opacity
    endif

    if (allocated(self%adding)) then
      call self%stage_radiation(T_surface,T,P,densities,dz,pdensities,radii,scale_height,compute_solar_,compute_opacity_,err)
      if (.not.allocated(err)) call self%publish_radiation()
      return
    endif
    call self%check_radiation_inputs(T, P, densities, dz, pdensities, radii, err)
    if (allocated(err)) return

    if (compute_opacity_) then
      ! First compute opacity
      call self%op%compute_opacity(P, T, densities, dz, pdensities, radii, scale_height, self%opw, self%opr, err)
      if (allocated(err)) return
    endif

    ! IR radiative transfer                                     
    call radiate( &
      rtc=self%ir, &
      op=self%op, &
      opr=self%opr, &
      rw=self%rw, &
      surface_emissivity=self%surface_emissivity, &
      surface_albedo=self%surface_albedo, &
      has_hard_surface=self%has_hard_surface, &
      ir_tau_min=self%ir_tau_min, &
      diurnal_fac=0.0_dp, &
      photons_sol=[0.0_dp], &
      zenith_u=[0.0_dp], &
      zenith_weights=[1.0_dp], &
      T_surface=T_surface, &
      T=T, &
      fup_a=wrk_ir%fup_a, &
      fdn_a=wrk_ir%fdn_a, &
      fup_n=wrk_ir%fup_n, &
      fdn_n=wrk_ir%fdn_n, &
      amean=wrk_ir%amean, &
      tau_band=wrk_ir%tau_band &
    )

    ! If we don't want to compute solar RT, then we compute f_total and return
    if (.not.compute_solar_) then
      self%f_total = (wrk_sol%fdn_n - wrk_sol%fup_n) + (wrk_ir%fdn_n - wrk_ir%fup_n)
      return
    endif

    ! Solar radiative transfer                                    
    call radiate( &
      rtc=self%sol, &
      op=self%op, &
      opr=self%opr, &
      rw=self%rw, &
      surface_emissivity=self%surface_emissivity, &
      surface_albedo=self%surface_albedo, &
      has_hard_surface=self%has_hard_surface, &
      ir_tau_min=self%ir_tau_min, &
      diurnal_fac=self%diurnal_fac, &
      photons_sol=self%photons_sol*self%photon_scale_factor, &
      zenith_u=self%zenith_u, &
      zenith_weights=self%zenith_weights, &
      T_surface=T_surface, &
      T=T, &
      fup_a=wrk_sol%fup_a, &
      fdn_a=wrk_sol%fdn_a, &
      fup_n=wrk_sol%fup_n, &
      fdn_n=wrk_sol%fdn_n, &
      amean=wrk_sol%amean, &
      tau_band=wrk_sol%tau_band &
    )

    ! Total flux
    self%f_total = (wrk_sol%fdn_n - wrk_sol%fup_n) + (wrk_ir%fdn_n - wrk_ir%fup_n)

  end subroutine

  !> Compute radiative transfer and return the top-of-atmosphere incoming
  !! stellar radiation and outgoing longwave radiation.
  !!
  !! Inputs and side effects are identical to `radiate`. Returned fluxes are in
  !! mW/m^2 and are positive in their named directions.
  subroutine Radtran_TOA_fluxes(self, T_surface, T, P, densities, dz, pdensities, radii, &
      compute_solar, compute_opacity, ISR, OLR, scale_height, err)
    use clima_radtran_radiate, only: radiate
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
    class(Radtran), target, intent(inout) :: self
    character(:), allocatable :: out

    character(:), allocatable :: line

    out = ''
    
    line = ''
    line = line//'optical-properties:'
    out = out//line

    out = out//new_line('(a)')
    out = out//self%op%opacities2yaml()

  end function

  !> Apply a dimensionless factor to the shortwave fluxes and update f_total.
  !!
  !! Layer adding scales from the last unscaled solar solution on every call.
  !! The legacy backend compounds successive factors. Neither changes the
  !! stellar input, photon_scale_factor or the mean photon intensity.
  subroutine Radtran_apply_radiation_enhancement(self, rad_enhancement)
    class(Radtran), target, intent(inout) :: self
    real(dp), intent(in) :: rad_enhancement !! Dimensionless shortwave-flux multiplier.
    if (allocated(self%adding)) then
      self%adding%enhancement = rad_enhancement
      call self%publish_radiation()
      return
    endif
    self%wrk_sol%fdn_n = self%wrk_sol%fdn_n*rad_enhancement
    self%wrk_sol%fdn_a = self%wrk_sol%fdn_a*rad_enhancement
    self%wrk_sol%fup_n = self%wrk_sol%fup_n*rad_enhancement
    self%wrk_sol%fup_a = self%wrk_sol%fup_a*rad_enhancement
    self%f_total = (self%wrk_sol%fdn_n - self%wrk_sol%fup_n) + &
                   (self%wrk_ir%fdn_n - self%wrk_ir%fup_n)
  end subroutine

  !!!!!!!!!!!!!!!!!
  !!! Utilities !!!
  !!!!!!!!!!!!!!!!!

  subroutine check_radiation_inputs(self, T, P, densities, dz, pdensities, radii, err)
    class(Radtran), intent(in) :: self
    real(dp), intent(in) :: T(:)
    real(dp), intent(in) :: P(:)
    real(dp), intent(in) :: densities(:,:)
    real(dp), intent(in) :: dz(:)
    real(dp), optional, target, intent(in) :: pdensities(:,:), radii(:,:)
    character(:), allocatable, intent(out) :: err

    if ((present(pdensities) .and. .not. present(radii)) &
      .or.(present(radii) .and. .not. present(pdensities))) then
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
  !! strictly decreasing and wavelengths must be strictly increasing; both grids
  !! must be positive. The profiles are retained as interpolation data and
  !! included in subsequent opacity calculations.
  !! TAU_MODE_DZ interprets dtau as positive extinction per cm.
  !! TAU_MODE_DLOG10P interprets dtau as positive extinction per pressure decade.
  !! The latter requires scale_height during opacity calculation and uses the
  !! hydrostatic layer-center approximation dtau*dz/(scale_height*ln(10)); this
  !! is a midpoint approximation rather than an exact pressure-interval integral.
  subroutine Radtran_set_custom_optical_properties(self, wv, P, dtau, w0, g0, tau_mode, err)
    class(Radtran), intent(inout) :: self
    real(dp), intent(in) :: wv(:) !! Wavelengths (nm).
    real(dp), intent(in) :: P(:) !! Pressure grid (dyn/cm^2).
    real(dp), intent(in) :: dtau(:,:) !! Extinction per cm or per pressure decade, according to tau_mode.
    real(dp), intent(in) :: w0(:,:) !! Dimensionless single-scattering albedo.
    real(dp), intent(in) :: g0(:,:) !! Dimensionless asymmetry parameter.

    integer, intent(in) :: tau_mode !! TAU_MODE_DZ or TAU_MODE_DLOG10P.

    character(:), allocatable, intent(out) :: err
    call self%op%set_custom_optical_properties(wv, P, dtau, w0, g0, tau_mode, err)
    if (allocated(self%adding) .and. .not.allocated(err)) then
      self%adding%has_opacity = .false.
      self%adding%has_solar = .false.
    endif
    if (allocated(err)) return

  end subroutine

  !> Remove custom optical properties installed by `set_custom_optical_properties`.
  subroutine Radtran_unset_custom_optical_properties(self)
    class(Radtran), intent(inout) :: self
    call self%op%unset_custom_optical_properties()
    if (allocated(self%adding)) then
      self%adding%has_opacity = .false.
      self%adding%has_solar = .false.
    endif
  end subroutine
  
end module
  
