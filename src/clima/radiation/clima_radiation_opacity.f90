module clima_radiation_opacity
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp, pi
  use clima_eqns, only: ten2power
  use clima_radtran_types, only: CustomOptics, TAU_MODE_DLOG10P, max_gt, max_w0, tau_min
  use clima_radiation_tables, only: RadiationModel, Interval, locate
  use clima_radiation_mixing, only: MixingWork, init_mixing_work, mix_pair
  implicit none
  private
  public :: RadiationColumn, OpticalDepth, OpacityWork, init_opacity, compute_depths, worker_count

  ! A call-scoped view. Pressure in bar, length in cm, number density in cm^-3.
  ! Inputs are bottom up. The transfer sweeps use top-down optical depths.
  type :: RadiationColumn
    real(dp), pointer :: temperature(:), pressure(:), density(:,:), dz(:)
    real(dp), pointer :: particles(:,:) => null(), radius(:,:) => null(), height(:) => null()
  end type

  type :: OpticalDepth
    real(dp), allocatable :: tau(:,:,:), omega(:,:,:), g(:,:), mean(:,:)
  end type

  type :: BandWork
    type(MixingWork) :: mixing
    real(dp), allocatable :: a(:), b(:), mixed(:)
  end type

  type :: ColumnWork
    type(Interval), allocatable :: pressure(:,:), temperature(:,:), continuum(:), radius(:,:), custom(:)
    real(dp), allocatable :: column(:,:), foreign(:), path(:)
    logical, allocatable :: repeat(:)
  end type

  type :: OpacityWork
    private
    type(ColumnWork) :: layers
    type(BandWork), allocatable :: band(:)
  end type

contains

  integer function worker_count(bands)
    !$ use omp_lib, only: omp_get_max_threads
    integer, intent(in) :: bands
    worker_count = 1
    !$ worker_count = min(bands,omp_get_max_threads())
  end function

  subroutine init_opacity(model, nz, work, optics)
    type(RadiationModel), intent(in) :: model
    integer, intent(in) :: nz
    type(OpacityWork), intent(out) :: work
    type(OpticalDepth), intent(out) :: optics
    integer :: i, nk, nw

    nk = size(model%weights)
    nw = model%nbands
    allocate(optics%tau(nz,nk,nw), optics%omega(nz,nk,nw), optics%g(nz,nw), optics%mean(nz,nw))
    allocate(work%layers%pressure(nz,size(model%line)), work%layers%temperature(nz,size(model%line)))
    allocate(work%layers%continuum(nz), work%layers%radius(nz,size(model%particles)), &
             work%layers%custom(nz))
    allocate(work%layers%column(nz,model%ngas), work%layers%foreign(nz), work%layers%path(nz), work%layers%repeat(nz))
    allocate(work%band(worker_count(nw)))
    do i = 1,size(work%band)
      associate(w => work%band(i))
        call init_mixing_work(model%mixing,w%mixing)
        allocate(w%a(nk), w%b(nk), w%mixed(nk))
      end associate
    enddo
  end subroutine

  subroutine prepare_column(model, col, custom, work, err)
    type(RadiationModel), intent(in) :: model
    type(RadiationColumn), intent(in) :: col
    type(CustomOptics), intent(in) :: custom
    type(ColumnWork), intent(inout) :: work
    character(:), allocatable, intent(out) :: err
    integer :: i, j, k, nz
    real(dp) :: p, t, r

    nz = size(col%dz)
    if (any(.not.ieee_is_finite(col%pressure)) .or. any(col%pressure <= 0) .or. &
        any(.not.ieee_is_finite(col%temperature)) .or. any(col%temperature <= 0) .or. &
        any(.not.ieee_is_finite(col%dz)) .or. any(col%dz < 0) .or. &
        any(.not.ieee_is_finite(col%density)) .or. any(col%density < 0)) then
      err = 'Radiation requires positive pressure and temperature and nonnegative density and thickness'
      return
    endif
    if (associated(col%height)) then
      if (size(col%height) /= nz .or. any(col%height <= 0) .or. any(.not.ieee_is_finite(col%height))) then
        err = 'Expected one finite positive scale height per layer'
        return
      endif
    else if (custom%mode == TAU_MODE_DLOG10P) then
      err = 'Custom opacity per pressure decade requires scale_height'
      return
    endif

    work%repeat = .false.
    work%foreign = 0
    do i = 1,model%ngas
      work%column(:,i) = col%density(:,i)*col%dz
      if (model%water > 0 .and. i /= model%water) work%foreign(:) = work%foreign + work%column(:,i)
    enddo
    do j = 1,nz
      p = log10(col%pressure(j))
      t = col%temperature(j)
      do i = 1,size(model%line)
        if (model%line(i)%grid /= i) cycle
        work%pressure(j,i) = locate(model%line(i)%logp,p)
        work%temperature(j,i) = locate(model%line(i)%temperature,t)
      enddo
      work%continuum(j) = locate(model%temperature,t)
      if (allocated(custom%logp)) then
        work%custom(j) = locate(custom%logp,log10(col%pressure(j)*1.e6_dp))
        work%path(j) = col%dz(j)
        if (custom%mode == TAU_MODE_DLOG10P) work%path(j) = work%path(j)/(col%height(j)*log(10._dp))
      endif
      do i = 1,size(model%particles)
        k = model%particles(i)%particle
        r = col%radius(j,k)
        associate(axis => model%particles(i)%radius)
          if (.not.ieee_is_finite(r) .or. r < axis(1) .or. r > axis(size(axis)) .or. &
              .not.ieee_is_finite(col%particles(j,k)) .or. col%particles(j,k) < 0) then
            err = 'Invalid particle density or radius outside the optical table'
            return
          endif
          work%radius(j,i) = locate(axis,r)
        end associate
      enddo
    enddo
    ! Adjacent identical layers on the explicit doubled grid. Test every
    ! input affecting extinction or scattering before copying a result.
    do j = 2,nz
      if (col%pressure(j) /= col%pressure(j-1) .or. col%temperature(j) /= col%temperature(j-1)) cycle
      if (col%dz(j) /= col%dz(j-1) .or. any(col%density(j,:) /= col%density(j-1,:))) cycle
      if (associated(col%height)) then
        if (col%height(j) /= col%height(j-1)) cycle
      endif
      if (associated(col%radius)) then
        if (any(col%radius(j,:) /= col%radius(j-1,:)) .or. any(col%particles(j,:) /= col%particles(j-1,:))) cycle
      endif
      work%repeat(j) = .true.
    enddo
  end subroutine

  subroutine compute_depths(model, col, custom, work, optics, err)
    !$ use omp_lib, only: omp_get_thread_num
    type(RadiationModel), intent(in) :: model
    type(RadiationColumn), intent(in) :: col
    type(CustomOptics), intent(in) :: custom
    type(OpacityWork), intent(inout) :: work
    type(OpticalDepth), intent(inout) :: optics
    character(:), allocatable, intent(out) :: err
    integer :: l, thread, threads

    call prepare_column(model,col,custom,work%layers,err)
    if (allocated(err)) return
    threads = worker_count(size(work%band))
    !$omp parallel do schedule(static) private(thread) num_threads(threads)
    do l = 1,model%nbands
      thread = 1
      !$ thread = omp_get_thread_num()+1
      call band_depths(model,col,custom,work%layers,work%band(thread),l,optics)
    enddo
    !$omp end parallel do
  end subroutine

  pure subroutine line_depth(table, band, p, t, column, depth)
    real(dp), intent(in) :: table(:,:,:,:), column
    integer, intent(in) :: band
    type(Interval), intent(in) :: p, t
    real(dp), intent(out) :: depth(:)
    integer :: i, j, k
    real(dp) :: low, high, f

    if (column == 0) then
      depth = 0
      return
    endif
    i = p%lo
    j = min(t%lo,size(table,3)-1)
    f = t%fraction
    if (j /= t%lo) f = 1
    do k = 1,size(depth)
      low = (1-p%fraction)*table(k,i,j,band) + p%fraction*table(k,i+1,j,band)
      high = (1-p%fraction)*table(k,i,j+1,band) + p%fraction*table(k,i+1,j+1,band)
      depth(k) = column*ten2power((1-f)*low+f*high)
    enddo
  end subroutine

  subroutine band_depths(m, c, custom, w, scratch, l, optics)
    type(RadiationModel), intent(in) :: m
    type(RadiationColumn), intent(in) :: c
    type(CustomOptics), intent(in) :: custom
    type(ColumnWork), intent(in) :: w
    type(BandWork), intent(inout) :: scratch
    integer, intent(in) :: l
    type(OpticalDepth), intent(inout) :: optics
    real(dp) :: ray, absorption, scat, extinction, moment, tau, single, value, f, particle(3)
    integer :: i, j, h, grid, k, n, nc
    nc = size(m%pair,2)

    do j = 1,size(c%dz)
      n = size(c%dz)+1-j
      if (w%repeat(j)) then
        optics%tau(n,:,l) = optics%tau(n+1,:,l)
        optics%omega(n,:,l) = optics%omega(n+1,:,l)
        optics%g(n,l) = optics%g(n+1,l)
        optics%mean(n,l) = optics%mean(n+1,l)
        cycle
      endif

      grid = m%line(1)%grid
      call line_depth(m%line(1)%logk,l,w%pressure(j,grid),w%temperature(j,grid),w%column(j,m%line(1)%gas),scratch%a)
      do i = 2,size(m%line)
        grid = m%line(i)%grid
        call line_depth(m%line(i)%logk,l,w%pressure(j,grid),w%temperature(j,grid),w%column(j,m%line(i)%gas),scratch%b)
        call mix_pair(m%mixing,scratch%mixing,scratch%a,scratch%b,scratch%mixed)
        scratch%a(:) = scratch%mixed
      enddo

      ray = 0
      do i = 1,size(m%ray_gas)
        ray = ray + m%rayleigh(i,l)*w%column(j,m%ray_gas(i))
      enddo
      absorption = 0
      h = w%continuum(j)%lo
      f = w%continuum(j)%fraction
      do i = 1,nc
        value = ten2power((1-f)*m%absorption(i,h,l)+f*m%absorption(i,h+1,l))
        absorption = absorption + value*c%density(j,m%pair(1,i))*c%density(j,m%pair(2,i))*c%dz(j)
      enddo
      do i = 1,size(m%photo_gas)
        absorption = absorption + m%photo(i,l)*w%column(j,m%photo_gas(i))
      enddo
      if (m%water > 0) then
        value = ten2power((1-f)*m%absorption(nc+1,h,l)+f*m%absorption(nc+1,h+1,l))
        absorption = absorption + value*c%density(j,m%water)*w%column(j,m%water)
        value = ten2power((1-f)*m%absorption(nc+2,h,l)+f*m%absorption(nc+2,h+1,l))
        absorption = absorption + value*c%density(j,m%water)*w%foreign(j)
      endif

      scat = ray
      extinction = ray+absorption
      moment = 0
      do i = 1,size(m%particles)
        h = w%radius(j,i)%lo
        f = w%radius(j,i)%fraction
        k = m%particles(i)%particle
        particle = (1-f)*m%particles(i)%values(:,h,l) + f*m%particles(i)%values(:,h+1,l)
        tau = particle(1)*pi*c%radius(j,k)**2*c%particles(j,k)*c%dz(j)
        single = tau*particle(2)
        extinction = extinction+tau
        scat = scat+single
        moment = moment + single*particle(3)
      enddo
      if (allocated(custom%logp)) then
        h = w%custom(j)%lo
        f = w%custom(j)%fraction
        tau = ((1-f)*custom%extinction(h,l)+f*custom%extinction(h+1,l))*w%path(j)
        single = tau*((1-f)*custom%albedo(h,l)+f*custom%albedo(h+1,l))
        extinction = extinction+tau
        scat = scat+single
        moment = moment + single*((1-f)*custom%asymmetry(h,l)+f*custom%asymmetry(h+1,l))
      endif
      optics%g(n,l) = min(moment/max(tau_min,scat),max_gt)
      optics%mean(n,l) = 0
      do k = 1,size(m%weights)
        tau = extinction+scratch%a(k)
        optics%tau(n,k,l) = tau
        optics%omega(n,k,l) = 0
        if (tau > tau_min) optics%omega(n,k,l) = min(max_w0,scat/tau)
        optics%mean(n,l) = optics%mean(n,l)+m%weights(k)*tau
      enddo
    enddo
  end subroutine
end module
