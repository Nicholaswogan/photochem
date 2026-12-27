module clima_rce_profile
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_types, only: Species
  use clima_rce_thermo, only: lift_parcel, rain_cap
  implicit none
  private
  public :: RCEColumn, reconstruct

  ! Index 1 is the surface. Pressure in dyn/cm^2. Each column of x is
  ! a contiguous vector of mole fractions in the model species order.
  type :: RCEColumn
    real(dp), allocatable :: p(:), t(:), x(:,:), condensed(:)
  end type

contains

  ! On initialization, convert input temperatures into feasible gaps in place.
  ! Subsequent calls decode a surface temperature and nonnegative gaps.
  subroutine reconstruct(sp,rh,budget,ptop,max_dlnp,y,col,initial,good)
    type(Species), intent(inout) :: sp
    real(dp), intent(in) :: rh(:),budget(:),ptop,max_dlnp
    real(dp), intent(inout) :: y(:)
    type(RCEColumn), intent(inout) :: col
    logical, intent(in) :: initial
    logical, intent(out) :: good
    real(dp) :: h,temperature,fraction,dp_grid
    real(dp), allocatable :: path(:)
    integer :: i,j,k,n,ns

    n=size(y)
    good=.false.
    if (.not.all(ieee_is_finite(y))) return
    if (y(1)<80.or.y(1)>1800) return
    if (.not.initial.and.any(y(2:)<0)) return
    if (.not.allocated(col%p)) allocate(col%p(n),col%t(n),col%x(sp%ng,n),col%condensed(sp%ng))
    col%t(1)=y(1)
    col%x(:,1)=budget
    do j=1,sp%ng
      if (.not.allocated(sp%g(j)%sat).or.budget(j)==0) cycle
      col%x(j,1)=min(budget(j),rh(j)*sp%g(j)%sat%sat_pressure(y(1)))
    enddo
    col%condensed=budget-col%x(:,1)
    col%p(1)=sum(col%x(:,1))
    if (col%p(1)<=ptop.or..not.ieee_is_finite(col%p(1))) return
    col%x(:,1)=col%x(:,1)/col%p(1)
    dp_grid=log(col%p(1)/ptop)/(n-1)
    allocate(path(ceiling(dp_grid/max_dlnp)))
    do i=2,n
      h=dp_grid
      if (i==2) h=h/2
      ns=ceiling(h/max_dlnp)
      col%p(i)=col%p(1)*exp(-(i-1.5_dp)*dp_grid)
      call lift_parcel(sp,rh,col%p(i-1),col%t(i-1),col%x(:,i-1),col%p(i),path(:ns),col%x(:,i),good)
      if (.not.good) return
      if (initial) y(i)=max(0._dp,y(i)-path(ns))
      col%t(i)=path(ns)+y(i)
      good=.false.
      if (col%t(i)<80.or.col%t(i)>1800) return
      if (y(i)>0) then
        ! Distribute the excess temperature along the neutral lift. The
        ! rainout path approaches the convective path as the gap closes.
        col%x(:,i)=col%x(:,i-1)
        do k=1,ns
          fraction=real(k,dp)/ns
          temperature=path(k)+fraction*y(i)
          call rain_cap(sp,rh,temperature,col%p(i-1)*exp(-fraction*h),col%x(:,i),good)
          if (.not.good) return
        enddo
      endif
    enddo
    good=all(ieee_is_finite(col%x)).and.minval(col%x)>=0
  end subroutine
end module
