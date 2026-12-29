! Read-only tables for radiation. File discovery, units, spectral averaging
! and validation of the settings are shared with the original HDF5 reader.
module clima_radiation_tables
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_radtran_types, only: OpticalProperties, LineCoefficients, k_RandomOverlapResortRebin
  use clima_radiation_mixing, only: MixingPlan, init_mixing
  implicit none
  private
  public :: RadiationModel, Interval, locate, prepare_tables

  type :: Interval
    integer :: lo
    real(dp) :: fraction
  end type

  type :: LineTable
    integer :: gas, grid
    real(dp), allocatable :: logp(:), temperature(:)
    real(dp), allocatable :: logk(:,:,:,:) ! k point varies fastest
  end type

  type :: ParticleTable
    integer :: particle
    real(dp), allocatable :: radius(:)
    real(dp), allocatable :: values(:,:,:) ! extinction efficiency, albedo, asymmetry
  end type

  type :: RadiationModel
    integer :: nbands, ngas
    real(dp), allocatable :: weights(:)
    type(MixingPlan) :: mixing
    type(LineTable), allocatable :: line(:)
    ! A union of the native temperature knots preserves every linear
    ! segment of log cross section, including constant extrapolation.
    real(dp), allocatable :: temperature(:), absorption(:,:,:)
    integer, allocatable :: pair(:,:), ray_gas(:), photo_gas(:)
    real(dp), allocatable :: rayleigh(:,:), photo(:,:)
    integer :: water = 0
    type(ParticleTable), allocatable :: particles(:)
  end type

contains

  pure function locate(axis, value) result(pos)
    real(dp), intent(in) :: axis(:), value
    type(Interval) :: pos
    integer :: lo, hi, mid
    lo = 1
    hi = size(axis)
    do while (hi-lo > 1)
      mid = (lo+hi)/2
      if (value < axis(mid)) then
        hi = mid
      else
        lo = mid
      endif
    enddo
    pos%lo = lo
    pos%fraction = (min(axis(hi),max(axis(lo),value))-axis(lo))/(axis(hi)-axis(lo))
  end function

  pure logical function valid_axis(x)
    real(dp), intent(in) :: x(:)
    valid_axis = size(x) >= 2 .and. all(ieee_is_finite(x)) .and. all(x(2:) > x(:size(x)-1))
  end function

  subroutine add_knots(values, knots, count)
    real(dp), intent(in) :: values(:)
    real(dp), intent(inout) :: knots(:)
    integer, intent(inout) :: count
    integer :: i, j
    do i = 1,size(values)
      do j = 1,count
        if (knots(j) >= values(i)) exit
      enddo
      if (j <= count) then
        if (knots(j) == values(i)) cycle
      endif
      knots(j+1:count+1) = knots(j:count)
      knots(j) = values(i)
      count = count+1
    enddo
  end subroutine

  subroutine prepare_tables(op, raw, model, err)
    type(OpticalProperties), intent(inout) :: op
    type(LineCoefficients), intent(inout) :: raw(:)
    type(RadiationModel), intent(out) :: model
    character(:), allocatable, intent(out) :: err
    real(dp), allocatable :: knots(:)
    real(dp) :: value
    integer :: i, j, l, longest, n, nc

    if (op%kset%k_method /= k_RandomOverlapResortRebin) then
      err = 'Layer adding requires RandomOverlapResortRebin'
      return
    endif
    model%ngas = size(op%species_names)
    model%nbands = op%nw
    model%weights = op%kset%wbin
    call init_mixing(model%mixing, model%weights, err)
    if (allocated(err)) return

    ! A gas whose grid ends early (e.g. ozone) uses the final tabulated
    ! temperature above its range. Other grids keep their own brackets.
    allocate(model%line(op%nk))
    longest = maxloc(op%k%ntemp,dim=1)
    do i = 1,op%nk
      associate(line => model%line(i), gas => op%k(i), ref => op%k(longest))
        if (.not.valid_axis(gas%log10p) .or. .not.valid_axis(gas%temp)) then
          err = 'Expected finite, increasing pressure and temperature grids for '//trim(op%species_names(gas%sp_ind))
          return
        endif
        line%gas = gas%sp_ind
        line%grid = i
        if (gas%npress == ref%npress) then
          if (all(gas%log10p == ref%log10p) .and. all(gas%temp == ref%temp(:gas%ntemp))) line%grid = longest
        endif
        line%logp = gas%log10p
        line%temperature = gas%temp
        call move_alloc(raw(i)%logk, line%logk)
      end associate
    enddo

    nc = op%ncia
    allocate(model%pair(2,nc))
    n = 0
    do i = 1,nc
      model%pair(:,i) = op%cia(i)%sp_ind
      if (op%cia(i)%dim == 1) n = n + op%cia(i)%ntemp
    enddo
    if (allocated(op%cont)) then
      n = n + op%cont%ntemp
      model%water = op%cont%LH2O
    endif
    allocate(knots(max(n,2)))
    n = 0
    do i = 1,nc
      if (op%cia(i)%dim == 1) call add_knots(op%cia(i)%temp,knots,n)
    enddo
    if (allocated(op%cont)) call add_knots(op%cont%temp,knots,n)
    if (n == 0) then
      ! A constant table needs no temperature dependence.
      knots(:2) = [0._dp,1._dp]
      n = 2
    endif
    if (.not.valid_axis(knots(:n))) then
      err = 'Invalid continuum temperature grid'
      return
    endif
    model%temperature = knots(:n)
    allocate(model%absorption(nc+merge(2,0,allocated(op%cont)),n,op%nw))
    do i = 1,nc
      associate(xs => op%cia(i))
        do l = 1,op%nw
          if (xs%dim == 0) then
            model%absorption(i,:,l) = log10(max(tiny(1._dp),xs%xs_0d(l)))
          else
            do j = 1,n
              value = min(xs%T_max,max(xs%T_min,knots(j)))
              call xs%log10_xs_1d(l)%evaluate(value,model%absorption(i,j,l))
            enddo
          endif
        enddo
        if (allocated(xs%log10_xs_1d)) deallocate(xs%log10_xs_1d)
      end associate
    enddo
    if (allocated(op%cont)) then
      associate(w => op%cont)
        do l = 1,op%nw
          do j = 1,n
            value = min(w%T_max,max(w%T_min,knots(j)))
            call w%log10_xs_H2O(l)%evaluate(value,model%absorption(nc+1,j,l))
            call w%log10_xs_foreign(l)%evaluate(value,model%absorption(nc+2,j,l))
          enddo
        enddo
        deallocate(w%log10_xs_H2O,w%log10_xs_foreign)
      end associate
    endif

    allocate(model%ray_gas(op%nray), model%rayleigh(op%nray,op%nw))
    do i = 1,op%nray
      model%ray_gas(i) = op%ray(i)%sp_ind(1)
      model%rayleigh(i,:) = op%ray(i)%xs_0d
      deallocate(op%ray(i)%xs_0d)
    enddo
    allocate(model%photo_gas(op%npxs), model%photo(op%npxs,op%nw))
    do i = 1,op%npxs
      model%photo_gas(i) = op%pxs(i)%sp_ind(1)
      model%photo(i,:) = op%pxs(i)%xs_0d
      deallocate(op%pxs(i)%xs_0d)
    enddo

    allocate(model%particles(op%npart))
    do i = 1,op%npart
      associate(p => model%particles(i), src => op%part(i))
        p%particle = src%p_ind
        p%radius = src%radii
        if (.not.valid_axis(p%radius)) then
          err = 'Invalid particle radius grid'
          return
        endif
        allocate(p%values(3,size(p%radius),op%nw))
        do l = 1,op%nw
          do j = 1,size(p%radius)
            call src%qext(l)%evaluate(p%radius(j),p%values(1,j,l))
            call src%w0(l)%evaluate(p%radius(j),p%values(2,j,l))
            call src%gt(l)%evaluate(p%radius(j),p%values(3,j,l))
          enddo
        enddo
        deallocate(src%qext,src%w0,src%gt)
      end associate
    enddo
  end subroutine
end module
