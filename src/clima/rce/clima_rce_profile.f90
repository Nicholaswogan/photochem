module clima_rce_profile
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_types, only: Species
  use clima_rce_thermo, only: lift_parcel, rain_cap, mixture_heat_capacity
  use clima_rce_dry, only: RCEDryMix
  implicit none
  private
  public :: RCEColumn, reconstruct, gap_tangents

  ! Index 1 is the surface. Pressure in dyn/cm^2. Each column of x is
  ! a contiguous vector of mole fractions in the model species order.
  type :: RCEColumn
    real(dp), allocatable :: p(:), t(:), x(:,:), condensed(:)
    real(dp), allocatable :: cp(:) ! Mixture heat capacity in J/(mol K)
  end type

contains

  ! On initialization, convert input temperatures into feasible gaps in place.
  ! Subsequent calls decode a surface temperature and nonnegative gaps.
  subroutine reconstruct(sp,rh,budget,ptop,max_dlnp,y,col,initial,good,mix,first)
    type(Species), intent(inout) :: sp
    real(dp), intent(in) :: rh(:),budget(:),ptop,max_dlnp
    real(dp), intent(inout) :: y(:)
    type(RCEColumn), intent(inout) :: col
    logical, intent(in) :: initial
    logical, intent(out) :: good
    type(RCEDryMix), optional, intent(in) :: mix
    integer, optional, intent(in) :: first
    real(dp) :: h,dp_grid
    real(dp), allocatable :: path(:)
    integer :: i,j,n,ns,start

    n=size(y)
    good=.false.
    if (.not.all(ieee_is_finite(y))) return
    if (y(1)<=0) return
    if (.not.initial.and.any(y(2:)<0)) return
    if (.not.allocated(col%p)) allocate(col%p(n),col%t(n),col%x(sp%ng,n),col%condensed(sp%ng),col%cp(n))
    ! Perturbing a gap leaves the entire column below it unchanged.
    ! In this case the caller supplies a copy of the accepted profile.
    start=1
    if (present(first)) start=first
    if (start==1) then
      col%t(1)=y(1)
      col%x(:,1)=budget
      do j=1,sp%ng
        if (present(mix)) then
          if (mix%forced(j)) cycle
        endif
        if (.not.allocated(sp%g(j)%sat).or.budget(j)==0) cycle
        col%x(j,1)=min(budget(j),rh(j)*sp%g(j)%sat%sat_pressure(y(1)))
      enddo
      col%condensed=budget-col%x(:,1)
      col%p(1)=sum(col%x(:,1))
      if (col%p(1)<=ptop.or..not.ieee_is_finite(col%p(1))) return
      col%x(:,1)=col%x(:,1)/col%p(1)
      if (present(mix)) call mix%apply(col%p(1),col%x(:,1))
      call mixture_heat_capacity(sp,col%t(1),col%x(:,1),col%cp(1),good)
      if (.not.good) return
    endif
    dp_grid=log(col%p(1)/ptop)/(n-1)
    allocate(path(ceiling(dp_grid/max_dlnp)))
    do i=max(2,start),n
      h=merge(dp_grid/2,dp_grid,i==2)
      ns=ceiling(h/max_dlnp)
      col%p(i)=col%p(1)*exp(-(i-1.5_dp)*dp_grid)
      call layer(sp,rh,col%p(i-1),col%t(i-1),col%x(:,i-1),col%p(i),h,path(:ns),initial,y(i), &
                 col%t(i),col%x(:,i),good,mix)
      if (.not.good) return
      call mixture_heat_capacity(sp,col%t(i),col%x(:,i),col%cp(i),good)
      if (.not.good) return
    enddo
    good=all(ieee_is_finite(col%x)).and.minval(col%x)>=0
  end subroutine

  subroutine layer(sp,rh,p0,t0,x0,p1,h,path,initial,gap,t1,x1,good,mix)
    type(Species), intent(inout) :: sp
    real(dp), intent(in) :: rh(:),p0,t0,x0(:),p1,h
    real(dp), intent(out) :: path(:),t1,x1(:)
    logical, intent(in) :: initial
    real(dp), intent(inout) :: gap
    logical, intent(out) :: good
    type(RCEDryMix), optional, intent(in) :: mix
    integer :: k,ns
    real(dp) :: a

    ns=size(path)
    call lift_parcel(sp,rh,p0,t0,x0,p1,path,x1,good,mix)
    if (.not.good) return
    if (initial) gap=max(0._dp,gap-path(ns))
    t1=path(ns)+gap
    good=ieee_is_finite(t1)
    if (.not.good) return
    good=t1>0
    if (.not.good) return
    if (gap==0) return
    ! Distribute the excess temperature along the neutral lift. The
    ! rainout path approaches the convective path as the gap closes.
    x1=x0
    do k=1,ns
      a=real(k,dp)/ns
      call rain_cap(sp,rh,path(k)+a*gap,p0*exp(-a*h),x1,good,mix)
      if (.not.good) return
    enddo
    if (present(mix)) call mix%apply(p1,x1)
  end subroutine

  ! Estimate the temperature response to every gap by applying the chain
  ! rule to one layer at a time. A gap cannot move the pressure grid. The
  ! surface temperature can, so its column is always computed separately.
  subroutine gap_tangents(sp,rh,base,y,ptop,max_dlnp,jac,ok,mix)
    type(Species), intent(inout) :: sp
    type(RCEColumn), intent(in) :: base
    real(dp), intent(in) :: rh(:),y(:),ptop,max_dlnp
    real(dp), intent(out) :: jac(:,:)
    logical, intent(out) :: ok
    type(RCEDryMix), optional, intent(in) :: mix
    real(dp) :: dx(sp%ng,size(y)),next(sp%ng,size(y)),x(sp%ng),g(sp%ng),t,shift
    real(dp) :: h
    real(dp), allocatable :: path(:)
    integer :: i,j,n,k,k2,ref
    real(dp), parameter :: delta=0.001_dp
    n=size(y)
    ! Use exactly the same number of substeps as the main reconstruction.
    h=log(base%p(1)/ptop)/(n-1)
    allocate(path(ceiling(h/max_dlnp)))
    jac=0
    dx=0
    ok=.false.
    do i=2,n
      jac(i,i)=1
      k=ceiling(merge(h/2,h,i==2)/max_dlnp)
      associate(f=>base%x(:,i-1),tin=>base%t(i-1),t0=>base%t(i),g0=>base%x(:,i))
        ! For each earlier gap, propagate both temperature and composition
        ! through this layer. The local gap adds one K/K at its own level.
        if (i>2) then
          call perturb(tin+delta,f,y(i),t,g)
          if (.not.ok) return
          jac(i,2:i-1)=(t-t0)/delta*jac(i-1,2:i-1)
          do j=1,sp%ng
            next(j,2:i-1)=(g(j)-g0(j))/delta*jac(i-1,2:i-1)
          enddo
          ! Use tangent coordinates on the mole-fraction simplex. Skip a
          ! direction if the gas fraction did not vary at any earlier gap.
          ref=maxloc(f,1)
          do j=1,sp%ng
            if (j==ref.or.all(dx(j,2:i-1)==0)) cycle
            shift=min(0.01_dp*f(ref),max(1.e-10_dp,1.e-5_dp*f(j)))
            x=f
            x(j)=f(j)+shift
            x(ref)=f(ref)-shift
            call perturb(tin,x,y(i),t,g)
            if (.not.ok) return
            jac(i,2:i-1)=jac(i,2:i-1)+(t-t0)/shift*dx(j,2:i-1)
            do k2=1,sp%ng
              next(k2,2:i-1)=next(k2,2:i-1)+(g(k2)-g0(k2))/shift*dx(j,2:i-1)
            enddo
          enddo
          dx(:,2:i-1)=next(:,2:i-1)
        endif
        if (i==n) exit
        call perturb(tin,f,y(i)+delta,t,g)
        if (.not.ok) return
        dx(:,i)=(g-g0)/delta
      end associate
    enddo
    ok=all(ieee_is_finite(jac))
  contains
    subroutine perturb(temperature,frac,gap,tout,xout)
      real(dp), intent(in) :: temperature,frac(:),gap
      real(dp), intent(out) :: tout,xout(:)
      real(dp) :: value
      value=gap
      call layer(sp,rh,base%p(i-1),temperature,frac,base%p(i),merge(h/2,h,i==2),path(:k), &
                 .false.,value,tout,xout,ok,mix)
    end subroutine
  end subroutine
end module
