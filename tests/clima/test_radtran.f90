
program test
  implicit none

  call test_linear_extrapolation()
  call test_layer_adding()
  call test_centered_transfer()
  call test_mixing([0.2d0,0.3d0,0.5d0])
  call test_mixing([0.1d0,0.12d0,0.14d0,0.18d0,0.16d0,0.1d0,0.09d0,0.11000001d0])
  call test_Radtran()
  call test_custom_optical_properties('legacy')
  call test_custom_optical_properties('adding')
  print *, "Radiative transfer and custom optical property checks passed."

contains

  subroutine test_centered_transfer()
    use clima_const, only: dp
    use clima_radiation_transfer
    type(SlabWork) :: pair, explicit
    real(dp) :: tau(2), omega(2), g(2), source(3), up(3), down(3), src(5), u(5), d(5)
    integer, parameter :: ix(4) = [1,1,2,2]
    integer :: i
    call init_slabs(pair,2)
    call init_slabs(explicit,4)
    omega = [0.5_dp,0.9_dp]
    g = [0.9_dp,-0.2_dp]
    do i = 1,3
      ! Identical centers reproduce the old doubled source. A gradient
      ! requires the shared interior face to be the mean radiance.
      source = [2._dp,2._dp*i,5._dp]
      src = [source(1),source(1),sum(source(1:2))/2,source(2),source(3)]
      tau = [0.02_dp,0.75_dp]
      if (i == 3) tau(1) = 1.e-9_dp
      call thermal_transfer(pair,2,tau,omega,g,0.8_dp,i/=2,1.e-6_dp,source,up,down,.true.)
      call thermal_transfer(explicit,4,tau(ix)/2,omega(ix),g(ix),0.8_dp,i/=2,1.e-6_dp,src,u,d,.false.)
      if (maxval(abs(up-u(1:5:2))+abs(down-d(1:5:2))) > 1.e-12_dp) error stop 'Combined half-layer mismatch'
    enddo
  end subroutine

  subroutine test_layer_adding()
    use ieee_arithmetic, only: ieee_is_finite
    use clima_const, only: dp, pi
    use clima_radiation_transfer
    type(SlabWork) :: work
    real(dp) :: optical_depth(2), omega(2), g(2), source(3), up(3), down(3), photons(3), reflected(3), mu
    integer :: i
    call init_slabs(work,2)
    optical_depth = [0._dp,1.e3_dp]
    source = 2
    omega = 0
    g = 0
    call thermal_transfer(work,2,optical_depth,omega,g,1._dp,.true.,1.e-6_dp,source,up,down,.false.)
    if (maxval(abs(up-2*pi)) > 1.e-12_dp .or. any(down(:2) /= 0) .or. abs(down(3)-2*pi) > 1.e-12_dp) &
      error stop 'Transparent and opaque isothermal layers'
    optical_depth = [0.2_dp,2._dp]
    omega = 1
    call solar_transfer(work,2,optical_depth,omega,g,0.5_dp,1._dp,photons,up,down)
    if (maxval(abs(up-down)) > 1.e-12_dp) error stop 'Conservative scattering over a reflecting surface'
    omega = 0.5_dp
    do i = 1,3
      ! At mu = sqrt(2/3) the direct and diffuse attenuation rates coincide.
      mu = sqrt(2._dp/3) + (i-2)*1.e-6_dp
      call solar_transfer(work,2,optical_depth,omega,g,mu,0.2_dp,photons,up,down)
      if (any(.not.ieee_is_finite(up+down+photons))) error stop 'Nonfinite resonant beam'
      reflected(i) = up(1)
    enddo
    if (abs(reflected(2)-0.5_dp*(reflected(1)+reflected(3))) > 1.e-10_dp) error stop 'Discontinuous beam'
  end subroutine

  subroutine test_mixing(weights)
    use clima_const, only: dp
    use clima_radiation_mixing
    use clima_eqns, only: weights_to_bins
    use futils_mrgrnk, only: mrgrnk
    use futils, only: rebin
    real(dp), intent(in) :: weights(:)
    type(MixingPlan) :: plan
    type(MixingWork) :: work
    real(dp) :: a(size(weights)), b(size(weights)), actual(size(weights)), expected(size(weights))
    real(dp) :: sums(size(weights)**2), product(size(weights)**2)
    real(dp) :: edge(size(weights)+1), product_edge(size(weights)**2+1)
    integer :: rank(size(weights)**2), n, i, j
    character(:), allocatable :: err

    call init_mixing(plan,weights,err)
    if (allocated(err)) error stop err
    call init_mixing_work(plan,work)
    n = size(weights)
    call weights_to_bins(weights,edge)
    do i = 1,n
      product((i-1)*n+1:i*n) = weights(i)*weights
    enddo
    do j = 1,5
      a = [(real(i,dp),i=1,n)]
      b = a
      select case(j)
      case(1)
        b = 0
      case(2)
        a = 0
      case(3)
        b = b(n:1:-1)
      case(4)
        a = 1.e20_dp
      end select
      do i = 1,n
        sums((i-1)*n+1:i*n) = a(i)+b
      enddo
      call mrgrnk(sums,rank)
      call weights_to_bins(product(rank),product_edge)
      call rebin(product_edge,sums(rank),edge,expected)
      call mix_pair(plan,work,a,b,actual)
      if (any(abs(actual-expected) > 1.e-13_dp*max(1._dp,abs(expected)))) error stop 'Incorrect overlap weights'
    enddo
  end subroutine

  subroutine compare_channels(reference, actual)
    use clima_radtran, only: ClimaRadtranWrk
    use clima_const, only: dp
    use ieee_arithmetic, only: ieee_is_finite
    type(ClimaRadtranWrk), intent(in) :: reference, actual
    real(dp) :: differences(6)
    if (any(.not.ieee_is_finite(actual%fup_a)) .or. any(.not.ieee_is_finite(actual%fdn_a)) .or. &
        any(.not.ieee_is_finite(actual%amean)) .or. any(.not.ieee_is_finite(actual%tau_band))) then
      error stop 'Nonfinite radiation spectrum'
    endif
    differences = [maxval(abs(reference%fup_n-actual%fup_n)), maxval(abs(reference%fdn_n-actual%fdn_n)), &
      maxval(abs(reference%fup_a-actual%fup_a))/maxval(abs(reference%fup_a)), &
      maxval(abs(reference%fdn_a-actual%fdn_a))/maxval(abs(reference%fdn_a)), &
      maxval(abs(reference%amean-actual%amean))/max(1._dp,maxval(abs(reference%amean))), &
      maxval(abs(reference%tau_band-actual%tau_band)/max(1._dp,reference%tau_band))]
    if (any(.not.ieee_is_finite(differences)) .or. any(differences > [1.e-4_dp,1.e-4_dp,1.e-8_dp, &
        1.e-8_dp,1.e-8_dp,1.e-11_dp])) then
      print *, differences
      error stop 'Radiation backend disagreement'
    endif
  end subroutine

  subroutine test_Radtran()
    use iso_fortran_env, only: output_unit
    use clima, only: Radtran, TAU_MODE_DZ
    use clima_types, only: AtmosphereFile, unpack_atmospherefile
    use clima_eqns, only: vertical_grid
    use clima_const, only: k_boltz, dp
    use clima_test_paths, only: fixture_file, data_dir, output_file
    implicit none
  
    type(Radtran) :: rad, other
    type(AtmosphereFile) :: atm
    character(:), allocatable :: err
    
    integer :: nz, i
    integer :: num_zeniths
    real(dp) :: surface_albedo, T_shift
    real(dp), allocatable :: T(:), P(:), densities(:,:), mix(:,:), dz(:), z(:), density(:)
    real(dp), allocatable :: pdensities(:,:), radii(:,:)
    
    atm = AtmosphereFile(fixture_file('atmosphere.txt'), err)
    if (allocated(err)) then
      print*,err
      stop 1
    endif
  
    nz = size(atm%columns(1,:))

    num_zeniths = 8
    surface_albedo = 0.15_dp
    rad = Radtran(fixture_file('settings_radtran.yaml'), &
      fixture_file('sun.txt'), num_zeniths, surface_albedo, nz, data_dir, err)
    if (allocated(err)) then
      print*,err
      stop 1
    endif
    ! rad%diurnal_fac = 1.0_dp
    
    ! step up the atmosphere
    allocate(T(nz), P(nz), densities(nz,rad%ng), mix(nz,rad%ng), dz(nz), z(nz), density(nz))
    allocate(pdensities(nz,rad%np), radii(nz,rad%np))
    
    call vertical_grid(0.0_dp, 1.0e7_dp, nz, z, dz)
    call unpack_atmospherefile(atm, rad%species_names, z, mix, T, P, err)
    if (allocated(err)) then
      print*,err
      stop 1
    endif

    T_shift = 0.0_dp
    T = T + T_shift
    
    density = (P*1.0e6_dp)/(k_boltz*T)
    do i = 1,rad%ng
      densities(:,i) = mix(:,i)*density
    enddo

    pdensities(:,:) = 1.0_dp
    radii(:,:) = 1.0e-5_dp
    
    call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
    if (allocated(err)) then
      print*,err
      stop 1
    endif

    other = Radtran(fixture_file('settings_radtran.yaml'), fixture_file('sun.txt'), &
                    num_zeniths, surface_albedo, nz, data_dir, radiation_backend='adding', err=err)
    call check_error(err)
    if (rad%opacities2yaml() /= other%opacities2yaml()) error stop 'Opacity metadata mismatch'
    call other%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_solar=.false.,err=err)
    if (.not.allocated(err)) error stop 'Uninitialized shortwave reuse'
    call other%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_opacity=.false.,err=err)
    if (.not.allocated(err)) error stop 'Uninitialized opacity reuse'
    call other%radiate(T(1),T,P,densities,dz,pdensities,radii,err=err)
    call check_error(err)
    call compare_channels(rad%wrk_ir,other%wrk_ir)
    call compare_channels(rad%wrk_sol,other%wrk_sol)

    ! Scaling always starts from the original solar field. An IR-only
    ! evaluation should preserve the published scaling, even after reuse.
    call other%apply_radiation_enhancement(2._dp)
    call other%apply_radiation_enhancement(0.5_dp)
    call other%radiate(T(1)+5,T,P,densities,dz,pdensities,radii,compute_opacity=.false.,compute_solar=.false.,err=err)
    call check_error(err)
    if (maxval(abs(other%wrk_sol%fdn_n-0.5_dp*rad%wrk_sol%fdn_n)) > 1.e-4_dp) error stop 'Shortwave rescaling'
    call other%radiate(T(1),T,P,densities,dz,pdensities,radii,err=err)
    call check_error(err)
    call compare_channels(rad%wrk_ir,other%wrk_ir)
    call compare_channels(rad%wrk_sol,other%wrk_sol)

    print*,rad%wrk_sol%fdn_n(nz+1)*1.0e-3_dp

    open(unit=1,file=output_file('ModernEarth.dat'),form='unformatted',status='replace')
    write(1) rad%ir%freq
    write(1) rad%wrk_ir%fup_a(nz+1,:)
    write(1) rad%sol%freq
    write(1) rad%wrk_sol%fup_a(nz+1,:)
    write(1) rad%photons_sol
    close(1)

    write(output_unit,'(a)') rad%opacities2yaml()

    ! Test custom opacity
    block
      real(dp) :: dtau_dz(2,2), w0(2,2), g0(2,2)
      dtau_dz = 0.0_dp
      w0 = 0.0_dp
      g0 = 0.0_dp
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp],[1.0_dp, 0.1_dp], dtau_dz, w0, g0, &
                                            TAU_MODE_DZ, err)
      if (allocated(err)) then
        print*,err
        stop 1
      endif

      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      if (allocated(err)) then
        print*,err
        stop 1
      endif

      call rad%unset_custom_optical_properties()
    end block

    ! Exercise a real aerosol table at non-tabulated radii, ozone above
    ! its last temperature knot, and the diffusion lower boundary.
    block
      use clima_types, only: ClimaSettings
      type(ClimaSettings) :: settings
      settings = ClimaSettings(fixture_file('settings_radtran.yaml'),err)
      call check_error(err)
      allocate(settings%op%particle_xs(1))
      settings%op%particle_xs(1)%name = 'HCaer1'
      settings%op%particle_xs(1)%dat = 'khare1984'
      rad = Radtran(settings%gases,settings%particles,settings,fixture_file('sun.txt'), &
                    2,surface_albedo,nz,data_dir,err)
      call check_error(err)
      other = Radtran(settings%gases,settings%particles,settings,fixture_file('sun.txt'), &
                      2,surface_albedo,nz,data_dir,radiation_backend='adding',err=err)
      call check_error(err)
      rad%has_hard_surface = .false.
      other%has_hard_surface = .false.
      radii(:,1) = [(1.35e-5_dp + 1.e-6_dp*i/nz,i=1,nz)]
      pdensities = 50
      T = T + 1000
      call rad%radiate(T(1)+1,T,P,densities,dz,pdensities,radii,err=err)
      call check_error(err)
      call other%radiate(T(1)+1,T,P,densities,dz,pdensities,radii,err=err)
      call check_error(err)
      call compare_channels(rad%wrk_ir,other%wrk_ir)
      call compare_channels(rad%wrk_sol,other%wrk_sol)
      radii(1,1) = -1
      call other%radiate(T(1),T,P,densities,dz,pdensities,radii,err=err)
      if (.not.allocated(err)) error stop 'Invalid particle radius was accepted'
    end block

  end subroutine
  
  subroutine test_linear_extrapolation()
    use clima, only: dp
    use linear_interpolation_module, only: linear_interp_1d
    type(linear_interp_1d) :: interpolator, uninitialized
    real(dp) :: value, slope
    integer :: status
    call interpolator%initialize([1.0_dp, 2.0_dp], [2.0_dp, 4.0_dp], status)
    if (status /= 0) error stop 'Interpolation initialization failed'
    call interpolator%evaluate(0.0_dp, value, status)
    if (status /= 0 .or. value /= 0.0_dp) error stop 'Default extrapolation changed'
    call interpolator%evaluate(3.0_dp, value, status, constant_extrap=.false.)
    if (status /= 0 .or. value /= 6.0_dp) error stop 'Explicit linear extrapolation failed'
    call interpolator%evaluate(0.0_dp, value, status, constant_extrap=.true.)
    if (status /= 0 .or. value /= 2.0_dp) error stop 'Lower constant extrapolation failed'
    call interpolator%evaluate(3.0_dp, value, status, constant_extrap=.true.)
    if (status /= 0 .or. value /= 4.0_dp) error stop 'Upper constant extrapolation failed'
    call interpolator%evaluate(1.5_dp, value, status, constant_extrap=.true.)
    if (status /= 0 .or. value /= 3.0_dp) error stop 'Interior interpolation changed'
    call interpolator%evaluate(1.0_dp, value, status, constant_extrap=.true.)
    if (status /= 0 .or. value /= 2.0_dp) error stop 'Lower endpoint interpolation failed'
    call interpolator%evaluate(2.0_dp, value, status, constant_extrap=.true.)
    if (status /= 0 .or. value /= 4.0_dp) error stop 'Upper endpoint interpolation failed'
    call interpolator%evaluate_derivative(0.0_dp, slope, status)
    if (status /= 0 .or. slope /= 2.0_dp) error stop 'Default extrapolation derivative changed'
    call interpolator%evaluate_derivative(0.0_dp, slope, status, constant_extrap=.true.)
    if (status /= 0 .or. slope /= 0.0_dp) error stop 'Lower constant extrapolation derivative is nonzero'
    call interpolator%evaluate_derivative(3.0_dp, slope, status, constant_extrap=.true.)
    if (status /= 0 .or. slope /= 0.0_dp) error stop 'Upper constant extrapolation derivative is nonzero'
    call interpolator%evaluate_derivative(1.5_dp, slope, status, constant_extrap=.true.)
    if (status /= 0 .or. slope /= 2.0_dp) error stop 'Interior interpolation derivative changed'
    call uninitialized%evaluate(0.0_dp, value, status, constant_extrap=.true.)
    if (status /= -1) error stop 'Uninitialized interpolation status changed'
  end subroutine

  subroutine check_error(err)
    character(:), allocatable, intent(in) :: err
    if (allocated(err)) then
      print *, err
      stop 1
    endif
  end subroutine

  subroutine test_custom_optical_properties(backend)
    use clima, only: AdiabatClimate, Radtran, dp, TAU_MODE_DZ, TAU_MODE_DLOG10P
    use clima_const, only: Rgas, k_boltz
    use clima_test_paths, only: fixture_file, data_dir
    character(*), intent(in) :: backend
    type(AdiabatClimate) :: c
    character(:), allocatable :: err
    real(dp), allocatable :: mix(:,:), expected(:), tau(:), w(:), g(:)
    real(dp) :: pressure(3), temperature(3), dtau(2,2), w0(2,2), g0(2,2), isr, olr
    integer :: mode, i, j

    ! Both prescriptions must produce the same optical depths and fluxes
    ! when related by the hydrostatic layer-center conversion.
    block
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      integer, parameter :: nz = 4
      type(Radtran) :: rad
      real(dp) :: T(nz), P(nz), dz(nz)
      real(dp), allocatable :: densities(:,:), pdensities(:,:), radii(:,:)
      real(dp) :: dtau(2,2), w0(2,2), g0(2,2)
      real(dp) :: height(nz), flux(nz+1), tau(nz), w(nz), g(nz), expected(nz)
      rad = Radtran(fixture_file('settings_radtran.yaml'), fixture_file('sun.txt'), &
                    2, 0.15_dp, nz, data_dir, backend, err=err)
      call check_error(err)
      T = 250.0_dp
      P = [1.0_dp, 0.1_dp, 0.01_dp, 0.001_dp]
      dz = 1.0e5_dp
      allocate(densities(nz,rad%ng), pdensities(nz,rad%np), radii(nz,rad%np))
      do i = 1,rad%ng
        densities(:,i) = P*1.0e6_dp/(k_boltz*T*rad%ng)
      enddo
      pdensities = 0.0_dp
      radii = 1.0e-5_dp
      dtau = 1.0e-7_dp
      w0 = 0.5_dp
      g0 = 0.3_dp
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0_dp, 0.1_dp], dtau, w0, g0, &
                                            tau_mode=TAU_MODE_DZ, err=err)
      call check_error(err)
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      call check_error(err)
      flux = rad%f_total
      call rad%op%custom_optical_properties(log10(P*1.0e6_dp), dz, 1, tau, w, g)
      if (any(abs(tau - 1.0e-7_dp*dz) > 1.0e-12_dp)) error stop 'Incorrect per-cm optical depth'

      dtau = 1.0e-7_dp*1.0e6_dp*log(10.0_dp)
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0_dp, 0.1_dp], &
                                            dtau, w0, g0, tau_mode=TAU_MODE_DLOG10P, err=err)
      call check_error(err)
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      if (.not.allocated(err)) error stop 'Missing scale height was accepted'
      height = 1.0e6_dp
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, scale_height=height, err=err)
      call check_error(err)
      if (any(abs(rad%f_total - flux) > 1.0e-10_dp*max(1.0_dp, abs(flux)))) then
        error stop 'Optical-depth modes give different fluxes'
      endif
      ! Check varying scale heights and both dimensionless properties.
      height = [(1.0e6_dp + i*1.0e4_dp, i=1,nz)]
      expected = dtau(1,1)*dz/(height*log(10.0_dp))
      call rad%op%custom_optical_properties(log10(P*1.0e6_dp), dz, 1, tau, w, g, height)
      if (any(abs(tau - expected) > 1.0e-12_dp)) error stop 'Incorrect per-decade optical depth'
      if (any(abs(w - 0.5_dp) > 1.0e-12_dp)) error stop 'Incorrect custom albedo'
      if (any(abs(g - 0.3_dp) > 1.0e-12_dp)) error stop 'Incorrect custom asymmetry'

      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, scale_height=height(:nz-1), err=err)
      if (.not.allocated(err)) error stop 'Wrong scale-height shape was accepted'
      height(1) = 0.0_dp
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, scale_height=height, err=err)
      if (.not.allocated(err)) error stop 'Zero scale height was accepted'
      height(1) = ieee_value(1.0_dp, ieee_quiet_nan)
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, scale_height=height, err=err)
      if (.not.allocated(err)) error stop 'Nonfinite scale height was accepted'
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0_dp, 0.1_dp], &
                                            dtau, w0, g0, tau_mode=-1, err=err)
      if (.not.allocated(err)) error stop 'Invalid tau mode was accepted'

      ! Sloped profiles must hold their endpoint values outside the pressure grid.
      dtau(1,:) = 1.0e-6_dp
      dtau(2,:) = 2.0e-7_dp
      w0(1,:) = 0.8_dp
      w0(2,:) = 0.2_dp
      g0(1,:) = 0.6_dp
      g0(2,:) = -0.2_dp
      height = 1.0e6_dp
      do mode = TAU_MODE_DZ,TAU_MODE_DLOG10P
        call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [10.0_dp, 1.0_dp], &
                                              dtau, w0, g0, mode, err)
        call check_error(err)
        call rad%op%custom_optical_properties([2.0_dp, 0.5_dp, -1.0_dp, -2.0_dp], &
                                             dz, 1, tau, w, g, height)
        expected = [1.0e-6_dp, 6.0e-7_dp, 2.0e-7_dp, 2.0e-7_dp]*dz
        if (mode == TAU_MODE_DLOG10P) expected = expected/(height*log(10.0_dp))
        if (any(abs(tau-expected) > 1.0e-12_dp)) error stop 'Custom extinction extrapolation is not constant'
        if (any(abs(w-[0.8_dp, 0.5_dp, 0.2_dp, 0.2_dp]) > 1.0e-12_dp)) then
          error stop 'Custom albedo extrapolation is not constant'
        endif
        if (any(abs(g-[0.6_dp, 0.2_dp, -0.2_dp, -0.2_dp]) > 1.0e-12_dp)) then
          error stop 'Custom asymmetry extrapolation is not constant'
        endif
      enddo

      ! Switching back to per-cm mode must remove the scale-height requirement.
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0_dp, 0.1_dp], &
                                            dtau, w0, g0, tau_mode=TAU_MODE_DZ, err=err)
      call check_error(err)
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      call check_error(err)
      call rad%unset_custom_optical_properties()
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      call check_error(err)
    end block

    pressure = [1.0e6_dp, 1.0e3_dp, 1.0_dp]
    temperature = [300.0_dp, 250.0_dp, 200.0_dp]
    dtau = 0.01_dp
    w0 = 0.5_dp
    g0 = 0.3_dp
    do mode = 1,2
      c = AdiabatClimate(fixture_file('species.yaml'), fixture_file('settings_adiabat.yaml'), &
                        fixture_file('sun.txt'), data_dir, double_radiative_grid=(mode == 2), &
                        radiation_backend=backend, err=err)
      call check_error(err)
      allocate(mix(3,c%sp%ng), expected(c%nz), tau(c%nz_r), w(c%nz_r), g(c%nz_r))
      mix = 1.0_dp/c%sp%ng
      call c%make_profile_dry(pressure, temperature, mix, err)
      call check_error(err)
      expected = 0.0_dp
      do j = 1,c%sp%ng
        expected = expected + c%f_i(:,j)*c%sp%g(j)%mass
      enddo
      expected = Rgas*c%T/(expected*c%gravity)
      if (any(abs(c%scale_height/expected - 1.0_dp) > 1.0e-12_dp)) error stop 'Incorrect physical scale height'
      call c%rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0e6_dp, 1.0_dp], &
                                              dtau, w0, g0, tau_mode=TAU_MODE_DLOG10P, err=err)
      call check_error(err)
      ! Exercises TOA_fluxes forwarding of scale height and copying to the RT grid.
      call c%TOA_fluxes_dry(pressure, temperature, mix, isr, olr, err)
      call check_error(err)
      if (mode == 1) then
        if (any(c%scale_height_r /= c%scale_height)) error stop 'Incorrect single RT grid scale height'
      else
        do i = 1,c%nz
          if (any(c%scale_height_r(2*i-1:2*i) /= c%scale_height(i))) error stop 'Incorrect doubled RT grid scale height'
        enddo
        if (any(c%scale_height_r(2*c%nz+1:) /= c%scale_height(c%nz))) error stop 'Incorrect ghost scale height'
      endif
      call c%rad%op%custom_optical_properties(log10(c%P_r), c%dz_r, 1, tau, w, g, c%scale_height_r)
      if (mode == 2) then
        do i = 1,c%nz
          if (abs(sum(tau(2*i-1:2*i)) - 0.01_dp*c%dz(i)/(c%scale_height(i)*log(10.0_dp))) &
              > 1.0e-12_dp) error stop 'Splitting a layer changed optical depth'
        enddo
      endif
      deallocate(mix, expected, tau, w, g)
    enddo
  end subroutine

end program
