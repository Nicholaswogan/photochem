! Layer adding on one column.
!
!   prepare_tables  -> RadiationModel (shared, read-only)
!   init_work       -> RadiationWork and OpticalDepth (one per column)
!   compute_depths  -> refresh OpticalDepth for the current RadiationColumn
!   solve_channel   -> integrated and spectral results for thermal or solar
!
! RadiationColumn and RadiationBoundary borrow inputs during a call. No
! input pointers survive it. The caller can explicitly reuse depths or a
! solar solution. For RCE the Radtran adapter keeps trial results separate
! from the spectra published for the last accepted atmosphere.
!
! Public results are bottom up. Inside a band the vertical dimension is
! contiguous and top down, matching the transfer sweeps. Only the final
! angle and band reductions combine independently computed contributions.
module clima_radiation
  use clima_const, only: dp, c_light, plank
  use clima_eqns, only: planck_fcn
  use clima_radtran_types, only: RTChannel, ClimaRadtranWrk, IRChannel, SolarChannel
  use clima_radiation_tables, only: RadiationModel
  use clima_radiation_opacity, only: RadiationColumn, OpticalDepth, OpacityWork, init_opacity, worker_count
  use clima_radiation_transfer, only: SlabWork, init_slabs, solar_transfer, thermal_transfer
  implicit none
  private

  public :: RadiationBoundary, RadiationWork, init_work, init_channel, solve_channel, net_flux

  ! All pointers refer to the calling model for the duration of one call.
  type :: RadiationBoundary
    real(dp) :: surface_temperature, tau_min, diurnal_factor, photon_scale
    logical :: hard_surface, centered
    real(dp), pointer :: emissivity(:), albedo(:), stellar(:), mu(:), weights(:)
  end type

  type :: SpectralWork
    type(SlabWork) :: slab
    real(dp), allocatable :: planck(:), up(:), down(:), intensity(:)
    real(dp), allocatable :: angle_up(:), angle_down(:), angle_intensity(:)
  end type

  type :: RadiationWork
    type(OpacityWork) :: opacity
    type(SpectralWork), allocatable :: worker(:)
  end type

contains

  subroutine init_channel(nz, nw, result)
    integer, intent(in) :: nz, nw
    type(ClimaRadtranWrk), intent(out) :: result
    allocate(result%fup_a(nz+1,nw), result%fdn_a(nz+1,nw))
    allocate(result%fup_n(nz+1), result%fdn_n(nz+1))
    allocate(result%amean(nz+1,nw), result%tau_band(nz,nw))
    result%amean = 0
  end subroutine

  subroutine init_work(model, nz, work, optics)
    type(RadiationModel), intent(in) :: model
    integer, intent(in) :: nz
    type(RadiationWork), intent(out) :: work
    type(OpticalDepth), intent(out) :: optics
    integer :: i, n
    call init_opacity(model,nz,work%opacity,optics)
    n = nz+1
    allocate(work%worker(worker_count(model%nbands)))
    do i = 1,size(work%worker)
      associate(w => work%worker(i))
        call init_slabs(w%slab,nz)
        allocate(w%planck(n),w%up(n),w%down(n),w%intensity(n))
        allocate(w%angle_up(n),w%angle_down(n),w%angle_intensity(n))
      end associate
    enddo
  end subroutine

  subroutine solve_channel(model, channel, col, boundary, optics, work, result)
    !$ use omp_lib, only: omp_get_thread_num
    type(RadiationModel), intent(in) :: model
    type(RTChannel), intent(in) :: channel
    type(RadiationColumn), intent(in) :: col
    type(RadiationBoundary), intent(in) :: boundary
    type(OpticalDepth), intent(in) :: optics
    type(RadiationWork), intent(inout) :: work
    type(ClimaRadtranWrk), intent(inout) :: result
    integer :: j, thread, threads
    real(dp) :: df

    threads = worker_count(min(channel%nw,size(work%worker)))
    !$omp parallel do schedule(static) private(thread) num_threads(threads)
    do j = 1,channel%nw
      thread = 1
      !$ thread = omp_get_thread_num()+1
      call solve_band(model,channel,j,col,boundary,optics,work%worker(thread),result)
    enddo
    !$omp end parallel do

    ! Reduce in fixed spectral order, independent of worker count.
    result%fup_n(:) = 0
    result%fdn_n(:) = 0
    do j = 1,channel%nw
      df = channel%freq(j)-channel%freq(j+1)
      result%fup_n(:) = result%fup_n + df*result%fup_a(:,j)
      result%fdn_n(:) = result%fdn_n + df*result%fdn_a(:,j)
    enddo
  end subroutine

  subroutine solve_band(model, channel, j, col, boundary, optics, w, result)
    type(RadiationModel), intent(in) :: model
    type(RTChannel), intent(in) :: channel
    integer, intent(in) :: j
    type(RadiationColumn), intent(in) :: col
    type(RadiationBoundary), intent(in) :: boundary
    type(OpticalDepth), intent(in) :: optics
    type(SpectralWork), intent(inout) :: w
    type(ClimaRadtranWrk), intent(inout) :: result
    integer :: n, i, k, l, angle, nangles
    real(dp) :: freq, wavelength, scale, weight

    n = size(col%temperature)
    l = channel%ind_start+j-1
    freq = (channel%freq(j)+channel%freq(j+1))/2
    nangles = 1
    if (channel%channel_type == IRChannel) then
      w%planck(n+1) = planck_fcn(freq,boundary%surface_temperature)
      do i = 1,n
        w%planck(i) = planck_fcn(freq,col%temperature(n+1-i))
      enddo
    else
      nangles = size(boundary%mu)
    endif
    associate(up => result%fup_a(:,j), down => result%fdn_a(:,j), intensity => result%amean(:,j))
      up = 0
      down = 0
      intensity = 0
      do angle = 1,nangles
        w%angle_up(:) = 0
        w%angle_down(:) = 0
        w%angle_intensity(:) = 0
        do k = 1,size(model%weights)
          if (channel%channel_type == IRChannel) then
            call thermal_transfer(w%slab,n,optics%tau(:,k,l),optics%omega(:,k,l),optics%g(:,l), &
                                  boundary%emissivity(j),boundary%hard_surface,boundary%tau_min,w%planck,w%up,w%down, &
                                  boundary%centered)
          else
            call solar_transfer(w%slab,n,optics%tau(:,k,l),optics%omega(:,k,l),optics%g(:,l), &
                                boundary%mu(angle),boundary%albedo(j),w%intensity,w%up,w%down)
            w%angle_intensity(:) = w%angle_intensity + model%weights(k)*w%intensity
          endif
          w%angle_up(:) = w%angle_up + model%weights(k)*w%up
          w%angle_down(:) = w%angle_down + model%weights(k)*w%down
        enddo
        weight = 1
        if (channel%channel_type == SolarChannel) weight = boundary%weights(angle)
        do i = 1,n+1
          up(i) = up(i) + weight*w%angle_up(n+2-i)
          down(i) = down(i) + weight*w%angle_down(n+2-i)
          intensity(i) = intensity(i) + weight*w%angle_intensity(n+2-i)
        enddo
      enddo
      result%tau_band(:,j) = optics%mean(n:1:-1,l)
      if (channel%channel_type == SolarChannel) then
        ! Convert stellar flux density to mW/m^2/Hz, then integrate
        ! photon intensity over this wavelength bin in photons/cm^2/s.
        scale = boundary%stellar(j)*boundary%photon_scale
        up = up*scale*boundary%diurnal_factor
        down = down*scale*boundary%diurnal_factor
        wavelength = 1.e9_dp*c_light/freq
        intensity = intensity*scale*boundary%diurnal_factor*(freq/wavelength) &
                    *(wavelength/(plank*c_light*1.e16_dp))*(channel%wavl(j+1)-channel%wavl(j))
      endif
    end associate
  end subroutine

  pure subroutine net_flux(ir, solar, enhancement, flux)
    type(ClimaRadtranWrk), intent(in) :: ir, solar
    real(dp), intent(in) :: enhancement
    real(dp), intent(out) :: flux(:)
    flux = (enhancement*solar%fdn_n - enhancement*solar%fup_n) + (ir%fdn_n - ir%fup_n)
  end subroutine
end module
