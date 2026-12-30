
program test
  use test_radtran_equivalence, only: compare_with_legacy
  implicit none

  call compare_with_legacy()
  call test_linear_extrapolation()
  call test_cold_planck()
  call test_layer_adding()
  call test_thermal_response()
  call test_thermal_source()
  call test_thermal_refinement()
  call test_mixing([0.2d0,0.3d0,0.5d0])
  call test_mixing([0.1d0,0.12d0,0.14d0,0.18d0,0.16d0,0.1d0,0.09d0,0.11000001d0])
  call test_Radtran()
  call test_custom_optical_properties()
  print *, "Radiative transfer and custom optical property checks passed."

contains

  subroutine test_cold_planck()
    use ieee_arithmetic, only: ieee_get_flag, ieee_set_flag, ieee_overflow
    use clima_const, only: dp
    use clima_eqns, only: planck_fcn
    real(dp) :: radiance
    logical :: overflow
    call ieee_set_flag(ieee_overflow,.false.)
    radiance = planck_fcn(1.e15_dp,10._dp)
    call ieee_get_flag(ieee_overflow,overflow)
    if (overflow .or. radiance /= 0) error stop 'Cold shortwave Planck tail'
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
    call thermal_transfer(work,2,optical_depth,omega,g,1._dp,.true.,1.e-6_dp,source,up,down)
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

  subroutine test_thermal_response()
    use clima_const, only: dp, pi
    use clima_radiation_transfer
    type(SlabWork) :: work
    real(dp) :: tau(4),omega(4),g(4),db(5),up(5),down(5),source(5),h(5,5),src(5,5)
    integer :: j,boundary,scatter
    call init_slabs(work,4)
    tau = [0._dp,1.e-7_dp,0.2_dp,10._dp]
    g = 0.75_dp
    db = 1
    ! Fixed-optics transfer is linear in the Planck radiances. Use a
    ! unit source in each cell to check every entry, including the ends.
    do scatter = 0,1
      omega = scatter*[0._dp,1._dp,0.65_dp,0.99_dp]
      do boundary = 1,2
        h = 0
        call thermal_response_band(4,tau,omega,g,0.65_dp,boundary==1,1.e-6_dp,pi*db,h,src)
        do j = 1,5
          source = 0
          source(j) = 1
          call thermal_transfer(work,4,tau,omega,g,0.65_dp,boundary==1,1.e-6_dp,source,up,down)
          if (maxval(abs(down-up-h(j,:)))>1.e-12_dp) error stop 'Thermal source response'
        enddo
      enddo
    enddo
  end subroutine

  subroutine test_thermal_source()
    use clima_const, only: dp, pi
    use clima_radiation_transfer
    implicit none
    type(SlabWork) :: work
    integer, parameter :: n = 4
    real(dp) :: tau(n),zero(n),b(n+1),up(n+1),down(n+1),e,t,s,h,omega(n)
    integer :: i,j,scatter
    call init_slabs(work,n)
    zero = 0

    ! Isolate layer 2's emission by removing transmitted incident flux.
    ! For pure absorption at unit depth the half-layer transmission is e.
    ! The directional slope is e^2 and the far-face weight is e*(1-2*e).
    tau = 1
    b = 0
    b(3) = 1
    call thermal_transfer(work,n,tau,zero,zero,1._dp,.true.,1.e-6_dp,b,up,down)
    e = exp(-1._dp)
    t = e*e
    s = 0.5_dp*e*(1-2*e)*(1-t)
    if (abs((up(2)-t*up(3))/pi-s) > 1.e-13_dp .or. &
        abs((down(3)-t*down(2))/pi-(t+s)) > 1.e-13_dp) error stop 'Directional and curvature weights'

    ! Thin gray equilibrium over a black surface has constant net flux.
    ! In units of pi, B(x)=(1/2+x)/(1+n*h) at optical depth x.
    h = 1.e-4_dp/n
    tau = h
    b(1:n) = [(0.5_dp+(i-0.5_dp)*h,i=1,n)]/(1+n*h)
    b(n+1) = 1
    call thermal_transfer(work,n,tau,zero,zero,1._dp,.true.,1.e-6_dp,b,up,down)
    if (maxval(abs((up-down)/pi-1/(1+n*h))) > h**2) error stop 'Thin gray equilibrium'

    ! In the opaque interior the net upward flux divided by pi tends to
    ! dB/dtau. Evaluate it halfway down a quadratic profile.
    tau = 100
    b(1:n) = [(1+((i-.5_dp)/n)**2,i=1,n)]
    b(n+1) = 2
    call thermal_transfer(work,n,tau,zero,zero,1._dp,.true.,1.e-6_dp,b,up,down)
    if (abs((up(3)-down(3))/pi-1/(n*tau(1))) > 1.e-13_dp) error stop 'Opaque diffusion limit'

    ! At fixed optics a hotter neighbor or reflecting ground must never
    ! cool a layer. Exercise a nearly transparent cell between absorbers.
    tau = [1.e-5_dp,1._dp,1.e-10_dp,0.1_dp]
    do scatter = 0,1
      omega = scatter*0.75_dp
      do j = 1,n+1
        b = 0
        b(j) = 1
        call thermal_transfer(work,n,tau,omega,zero,0.01_dp,.true.,1.e-6_dp,b,up,down)
        do i = 1,n
          if (i == j) cycle
          if (down(i)-up(i)-down(i+1)+up(i+1) < -1.e-13_dp) error stop 'Negative cross-heating'
        enddo
      enddo
    enddo

    ! The temperature of a transparent cell must be invisible in both streams.
    tau(3) = 0
    b = 0
    b(3) = 1
    call thermal_transfer(work,n,tau,zero,zero,1._dp,.true.,1.e-6_dp,b,up,down)
    if (maxval(abs(up)+abs(down)) > 1.e-15_dp) error stop 'Transparent neighbor affects emission'
  end subroutine

  subroutine test_thermal_refinement()
    use clima_const, only: dp, pi
    use clima_radiation_transfer
    implicit none
    type(SlabWork) :: work
    real(dp) :: tau(32), zero(32), b(33), up(33), down(33), x, error, previous, u, d
    integer :: i, n, level

    ! Pure absorption with B(x)=1+x^2 for optical depth x measured
    ! down from the top. Solve U'=2(U-B), D'=2(B-D) in units of pi,
    ! with U(1)=2 at the black surface and D(0)=0 at the top.
    zero = 0
    previous = huge(1._dp)
    do level = 3,5
      n = 2**level
      call init_slabs(work,n)
      tau = 1._dp/n
      b(1:n) = [(1+((i-.5_dp)/n)**2,i=1,n)]
      b(n+1) = 2
      call thermal_transfer(work,n,tau,zero,zero,1._dp,.true.,1.e-6_dp,b,up,down)
      error = 0
      do i = 1,n+1
        x = real(i-1,dp)/n
        u = 1.5_dp+x**2+x-1.5_dp*exp(2*(x-1))
        d = 1.5_dp+x**2-x-1.5_dp*exp(-2*x)
        error = max(error,abs(up(i)/pi-u),abs(down(i)/pi-d))
      enddo
      if (error > 1._dp/n**2 .or. error > previous/3.5_dp) error stop 'Expected second-order thermal refinement'
      previous = error
    enddo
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

  subroutine test_Radtran()
    use iso_fortran_env, only: output_unit
    use clima, only: Radtran, TAU_MODE_DZ
    use clima_radtran, only: thermal_response
    use clima_types, only: AtmosphereFile, unpack_atmospherefile
    use clima_eqns, only: vertical_grid
    use clima_const, only: k_boltz, dp
    use clima_test_paths, only: fixture_file, data_dir, output_file
    implicit none
  
    type(Radtran) :: rad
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
    call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_solar=.false.,err=err)
    if (.not.allocated(err)) error stop 'Reused solar radiation before the first solve'
    call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_opacity=.false.,err=err)
    if (.not.allocated(err)) error stop 'Reused opacity before the first solve'
    
    call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
    if (allocated(err)) then
      print*,err
      stop 1
    endif

    block
      real(dp) :: solar(nz+1), net(nz+1)
      solar = rad%wrk_sol%fdn_n
      net = rad%f_total
      call rad%apply_radiation_enhancement(1.2_dp)
      call rad%apply_radiation_enhancement(1.5_dp)
      if (any(rad%wrk_sol%fdn_n /= 1.5_dp*solar)) error stop 'Accumulated solar enhancement'
      call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_solar=.false.,compute_opacity=.false.,err=err)
      call check_error(err)
      if (any(rad%wrk_sol%fdn_n /= 1.5_dp*solar)) error stop 'Lost solar enhancement during reuse'
      call rad%apply_radiation_enhancement(1._dp)
      if (any(rad%f_total /= net)) error stop 'Reuse changed the radiation balance'
    end block
    print*,rad%wrk_sol%fdn_n(nz+1)*1.0e-3_dp

    open(unit=1,file=output_file('ModernEarth.dat'),form='unformatted',status='replace')
    write(1) rad%ir%freq
    write(1) rad%wrk_ir%fup_a(nz+1,:)
    write(1) rad%sol%freq
    write(1) rad%wrk_sol%fup_a(nz+1,:)
    write(1) rad%photons_sol
    close(1)

    write(output_unit,'(a)') rad%opacities2yaml()

    ! Compare a directional derivative to two complete fixed-opacity
    ! sweeps, including both ends of the column and shared interior faces.
    block
      real(dp), parameter :: eps = 0.002_dp
      real(dp) :: h(nz+1,nz+1), v(nz+1), base(nz+1), trial(nz+1), fd(nz+1)
      integer :: boundary, sign
      base = [T(1)+10,T]
      v = [(cos(real(i,dp)),i=1,nz+1)]
      rad%surface_emissivity = 0.72_dp
      do boundary = 1,2
        rad%has_hard_surface = boundary==1
        call thermal_response(rad,base,h,err)
        call check_error(err)
        fd = 0
        do sign = -1,1,2
          trial = base+sign*eps*v
          call rad%radiate(trial(1),trial(2:),P,densities,dz,pdensities,radii, &
                           compute_solar=.false.,compute_opacity=.false.,err=err)
          call check_error(err)
          fd = fd+sign*rad%f_total*1.e-3_dp/(2*eps)
        enddo
        if (maxval(abs(fd-matmul(h,v)))>1.e-7_dp*max(1._dp,maxval(abs(fd)))) error stop 'Thermal derivative'
      enddo
      rad%has_hard_surface = .true.
      rad%surface_emissivity = 1
    end block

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
      call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,compute_opacity=.false.,err=err)
      if (.not.allocated(err)) error stop 'Reused stale custom opacity'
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

  subroutine test_custom_optical_properties()
    use clima, only: AdiabatClimate, Radtran, dp, TAU_MODE_DZ, TAU_MODE_DLOG10P
    use clima_const, only: Rgas
    use clima_test_paths, only: fixture_file, data_dir
    type(AdiabatClimate) :: c
    character(:), allocatable :: err
    real(dp), allocatable :: mix(:,:), expected(:), baseline(:)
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
      real(dp) :: height(nz), flux(nz+1), tau(nz), expected(nz), weight
      rad = Radtran(fixture_file('settings_radtran.yaml'), fixture_file('sun.txt'), &
                    2, 0.15_dp, nz, data_dir, err)
      call check_error(err)
      T = 250.0_dp
      P = [1.0_dp, 0.1_dp, 0.01_dp, 0.001_dp]
      dz = 1.0e5_dp
      allocate(densities(nz,rad%ng), pdensities(nz,rad%np), radii(nz,rad%np))
      ! Isolate custom extinction. Account for the stored quadrature
      ! weights (which may sum to slightly less or more than one).
      densities = 0
      pdensities = 0.0_dp
      radii = 1.0e-5_dp
      dtau = 1._dp/dz(1)
      w0 = 0
      g0 = 0
      call rad%set_custom_optical_properties([1._dp,2._dp],[1._dp,.1_dp],dtau,w0,g0,TAU_MODE_DZ,err)
      call check_error(err)
      call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,err=err)
      call check_error(err)
      weight = rad%wrk_ir%tau_band(1,1)
      if (abs(weight-1) > 1.e-6_dp) error stop 'Unit optical depth'
      dtau = 1.0e-7_dp
      w0 = 0.5_dp
      g0 = 0.3_dp
      call rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0_dp, 0.1_dp], dtau, w0, g0, &
                                            tau_mode=TAU_MODE_DZ, err=err)
      call check_error(err)
      call rad%radiate(T(1), T, P, densities, dz, pdensities, radii, err=err)
      call check_error(err)
      flux = rad%f_total
      tau = rad%wrk_ir%tau_band(:,1)/weight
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
      ! Check varying scale heights.
      height = [(1.0e6_dp + i*1.0e4_dp, i=1,nz)]
      expected = dtau(1,1)*dz/(height*log(10.0_dp))
      call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,scale_height=height,err=err)
      call check_error(err)
      tau = rad%wrk_ir%tau_band(:,1)/weight
      if (any(abs(tau - expected) > 1.0e-12_dp)) error stop 'Incorrect per-decade optical depth'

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
        P = 10._dp**[2.0_dp,0.5_dp,-1.0_dp,-2.0_dp]/1.e6_dp
        call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,scale_height=height,err=err)
        call check_error(err)
        tau = rad%wrk_sol%tau_band(:,1)/weight
        expected = [1.0e-6_dp, 6.0e-7_dp, 2.0e-7_dp, 2.0e-7_dp]*dz
        if (mode == TAU_MODE_DLOG10P) expected = expected/(height*log(10.0_dp))
        if (any(abs(tau-expected) > 1.0e-12_dp)) error stop 'Custom extinction extrapolation is not constant'
        ! Compare against the explicit endpoint-clamped profile.
        flux = rad%f_total
        call rad%set_custom_optical_properties([1._dp,2._dp],P*1.e6_dp, &
            spread([1.e-6_dp,6.e-7_dp,2.e-7_dp,2.e-7_dp],2,2), &
            spread([.8_dp,.5_dp,.2_dp,.2_dp],2,2),spread([.6_dp,.2_dp,-.2_dp,-.2_dp],2,2),mode,err)
        call check_error(err)
        call rad%radiate(T(1),T,P,densities,dz,pdensities,radii,scale_height=height,err=err)
        call check_error(err)
        if (maxval(abs(flux-rad%f_total)) > 1.e-8_dp) error stop 'Custom scattering extrapolation'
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
    c = AdiabatClimate(fixture_file('species.yaml'), fixture_file('settings_adiabat.yaml'), &
                      fixture_file('sun.txt'), data_dir, err=err)
    call check_error(err)
    allocate(mix(3,c%sp%ng), expected(c%nz), baseline(c%nz))
    mix = 1.0_dp/c%sp%ng
    call c%TOA_fluxes_dry(pressure, temperature, mix, isr, olr, err)
    call check_error(err)
    baseline = minval(c%rad%wrk_sol%tau_band,dim=2)
    expected = 0.0_dp
    do j = 1,c%sp%ng
      expected = expected + c%f_i(:,j)*c%sp%g(j)%mass
    enddo
    expected = Rgas*c%T/(expected*c%gravity)
    if (any(abs(c%scale_height/expected - 1.0_dp) > 1.0e-12_dp)) error stop 'Incorrect physical scale height'
    call c%rad%set_custom_optical_properties([1.0_dp, 2.0_dp], [1.0e6_dp, 1.0_dp], &
                                            dtau, w0, g0, tau_mode=TAU_MODE_DLOG10P, err=err)
    call check_error(err)
    ! Exercises TOA_fluxes forwarding of scale height.
    call c%TOA_fluxes_dry(pressure, temperature, mix, isr, olr, err)
    call check_error(err)
    expected = dtau(1,1)*c%dz/(c%scale_height*log(10._dp))
    if (any(abs(minval(c%rad%wrk_sol%tau_band,dim=2)-baseline-expected) > 1.e-6_dp*expected)) &
      error stop 'Custom opacity does not use the physical layer scale height'
  end subroutine

end program
