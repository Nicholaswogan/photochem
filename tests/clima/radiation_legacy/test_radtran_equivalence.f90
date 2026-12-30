! The reference reads the same opacity files independently. Keep all access
! to its internal tables here so it can be retired as a unit.
module test_radtran_equivalence
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp, k_boltz
  use clima_types, only: ClimaSettings
  use clima_radtran, only: Radtran, ClimaRadtranWrk, TAU_MODE_DLOG10P
  use legacy_radtran, only: RadtranLegacy => Radtran, LegacyResult => ClimaRadtranWrk
  use legacy_radtran_twostream, only: two_stream_ir
  use clima_test_paths, only: fixture_file, data_dir
  implicit none
  private
  public :: compare_with_legacy

contains

  subroutine compare_with_legacy()
    integer, parameter :: n = 12
    type(ClimaSettings) :: settings
    type(RadtranLegacy) :: old
    type(Radtran) :: new
    character(:), allocatable :: err
    real(dp) :: temp(n), pressure(n), dz(n), density(n,6), particles(n,1), radius(n,1)
    real(dp) :: ts, height(n), wv(2), p(2), extinction(2,2), albedo(2,2), asymmetry(2,2)
    integer :: i, test

    settings = ClimaSettings(fixture_file('settings_radtran.yaml'),err)
    if (allocated(err)) error stop err
    allocate(settings%op%particle_xs(1))
    settings%op%particle_xs(1)%name = 'HCaer1'
    settings%op%particle_xs(1)%dat = 'khare1984'
    old = RadtranLegacy(settings%gases,settings%particles,settings,fixture_file('sun.txt'),3,0.15_dp,n,data_dir,err)
    if (allocated(err)) error stop err
    new = Radtran(settings%gases,settings%particles,settings,fixture_file('sun.txt'),3,0.15_dp,n,data_dir,err)
    if (allocated(err)) error stop err
    if (old%opacities2yaml() /= new%opacities2yaml()) error stop 'Resolved opacity sources'
    if (any(old%ir%freq /= new%ir%freq) .or. any(old%sol%freq /= new%sol%freq)) error stop 'Channel frequencies'
    if (any(old%photons_sol /= new%photons_sol)) error stop 'Binned stellar spectrum'

    old%surface_emissivity = 0.83_dp
    new%surface_emissivity = old%surface_emissivity
    pressure = [(10._dp**(1._dp-0.7_dp*i),i=1,n)]
    dz = [(2.e5_dp + i*1.e4_dp,i=1,n)]
    height = 8.e5_dp
    radius(:,1) = [(1.35e-5_dp + 1.e-6_dp*i/n,i=1,n)]
    particles = 0
    do test = 1,3
      select case (test)
      case (1)
        ! Same source in both schemes without any reference-grid adjustment.
        temp = 280
        ts = temp(1)
      case (2)
        temp = [(310._dp - 12*i,i=1,n)]
        ts = 321
        particles = 50
      case (3)
        ! Hotter than the native ozone grid, with a diffusive bottom boundary.
        temp = temp + 1100
        ts = temp(1)+1
        old%has_hard_surface = .false.
        new%has_hard_surface = .false.
        wv = [200._dp,30000._dp]
        p = [1.e6_dp,1.e1_dp]
        extinction = reshape([.03_dp,.1_dp,.02_dp,.4_dp],[2,2])
        albedo = .65_dp
        asymmetry = .45_dp
        call old%set_custom_optical_properties(wv,p,extinction,albedo,asymmetry,TAU_MODE_DLOG10P,err)
        if (allocated(err)) error stop err
        call new%set_custom_optical_properties(wv,p,extinction,albedo,asymmetry,TAU_MODE_DLOG10P,err)
        if (allocated(err)) error stop err
      end select
      do i = 1,n
        density(i,:) = pressure(i)*1.e6_dp/(k_boltz*temp(i))*[.01_dp,.002_dp,.2_dp,.78798_dp,1.e-5_dp,1.e-5_dp]
      enddo
      call old%radiate(ts,temp,pressure,density,dz,particles,radius,scale_height=height,err=err)
      if (allocated(err)) error stop err
      call new%radiate(ts,temp,pressure,density,dz,particles,radius,scale_height=height,err=err)
      if (allocated(err)) error stop err
      call compare_channels(old%wrk_sol,new%wrk_sol)
      if (test > 1) call match_thermal_sources(old,temp,ts)
      ! Photon intensity is only defined for the solar channel.
      old%wrk_ir%amean = 0
      call compare_channels(old%wrk_ir,new%wrk_ir)
    enddo
  end subroutine

  ! Compare transport with the same emission in each slab. A single
  ! radiance at each interface cannot encode the two directional sources.
  ! The legacy opacities and Toon transport are still independent.
  subroutine match_thermal_sources(old, temp, ts)
    use clima_eqns, only: planck_fcn
    use clima_radiation_transfer, only: SlabWork, init_slabs, thermal_transfer
    type(RadtranLegacy), intent(inout) :: old
    real(dp), intent(in) :: temp(:), ts
    type(SlabWork) :: work
    real(dp) :: b(size(temp)+1), up(size(b)), down(size(b)), freq, df, weight
    real(dp) :: emission(size(temp),2)
    integer :: i, j, k, l, n
    n = size(temp)
    call init_slabs(work,n)
    associate(w => old%wrk_ir)
      w%fup_a = 0
      w%fdn_a = 0
      w%fup_n = 0
      w%fdn_n = 0
      do j = 1,old%ir%nw
        l = old%ir%ind_start+j-1
        freq = (old%ir%freq(j)+old%ir%freq(j+1))/2
        do i = 1,n
          b(i) = planck_fcn(freq,temp(n+1-i))
        enddo
        b(n+1) = planck_fcn(freq,ts)
        do k = 1,size(old%op%kset%wbin)
          associate(tau => old%opr%tau(:,k,l), omega => old%opr%w0(:,k,l), g => old%opr%g(:,l))
            ! SlabWork retains the emitted fluxes before multiple reflections.
            call thermal_transfer(work,n,tau,omega,g,old%surface_emissivity(j),old%has_hard_surface,old%ir_tau_min,b,up,down)
            emission(:,1) = work%up
            emission(:,2) = work%down
            call two_stream_ir(n,tau,omega,g,old%surface_emissivity(j),old%has_hard_surface,old%ir_tau_min,b,up,down,emission)
          end associate
          weight = old%op%kset%wbin(k)
          w%fup_a(:,j) = w%fup_a(:,j)+weight*up(n+1:1:-1)
          w%fdn_a(:,j) = w%fdn_a(:,j)+weight*down(n+1:1:-1)
        enddo
        df = old%ir%freq(j)-old%ir%freq(j+1)
        w%fup_n = w%fup_n+df*w%fup_a(:,j)
        w%fdn_n = w%fdn_n+df*w%fdn_a(:,j)
      enddo
    end associate
  end subroutine

  subroutine compare_channels(reference, actual)
    type(LegacyResult), intent(in) :: reference
    type(ClimaRadtranWrk), intent(in) :: actual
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

end module
