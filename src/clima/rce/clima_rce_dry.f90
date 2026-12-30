module clima_rce_dry
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  implicit none
  private
  public :: RCEDryMix

  ! Relative abundances within a noncondensing group. The group total
  ! follows the same dilution and concentration as any other dry gas.
  type :: RCEDryMix
    integer, allocatable :: ids(:)
    logical, allocatable :: forced(:)
    real(dp), allocatable :: log_p(:), weights(:,:)
  contains
    procedure :: init
    procedure :: apply
  end type

contains

  subroutine init(self,species,names,p,w,err)
    class(RCEDryMix), intent(out) :: self
    character(*), intent(in) :: species(:),names(:)
    real(dp), intent(in) :: p(:),w(:,:)
    character(:), allocatable, intent(out) :: err
    integer :: i,j,n

    n=size(p)
    if (n<1.or.size(names)<1.or.any(shape(w)/=[n,size(names)])) then
      err='Expected a nonempty dry mixture with one row per pressure and one column per species'
      return
    endif
    allocate(self%ids(size(names)),self%forced(size(species)))
    self%forced=.false.
    do i=1,size(names)
      j=findloc(species,names(i),dim=1)
      if (j==0) then
        err='Unknown dry species '//trim(names(i))
        return
      endif
      if (self%forced(j)) then
        err='Duplicate dry species '//trim(names(i))
        return
      endif
      self%ids(i)=j
      self%forced(j)=.true.
    enddo
    if (.not.all(ieee_is_finite(p)).or..not.all(ieee_is_finite(w))) then
      err='Dry mixture pressures and weights must be finite'
      return
    endif
    if (any(p<=0).or.any(p(2:)>=p(:n-1))) then
      err='Dry mixture pressures must be positive and strictly decreasing'
      return
    endif
    if (any(w<0).or.any(maxval(w,dim=2)<=0)) then
      err='Dry mixture weights must be nonnegative with a positive sum at each pressure'
      return
    endif
    self%log_p=log(p)
    allocate(self%weights(n,size(names)))
    do i=1,n
      ! Scale before summing so any finite positive row scale is allowed.
      self%weights(i,:)=w(i,:)/maxval(w(i,:))
      self%weights(i,:)=self%weights(i,:)/sum(self%weights(i,:))
    enddo
  end subroutine

  subroutine apply(self,p,x)
    class(RCEDryMix), intent(in) :: self
    real(dp), intent(in) :: p
    real(dp), intent(inout) :: x(:)
    real(dp) :: lp,a,f(size(self%ids)),total
    integer :: lo,hi,j

    total=sum(x(self%ids))
    if (total==0) return
    lp=log(p)
    lo=1
    hi=size(self%log_p)
    if (lp>=self%log_p(lo)) then
      f=self%weights(lo,:)
    else if (lp<=self%log_p(hi)) then
      f=self%weights(hi,:)
    else
      do while (hi>lo+1)
        j=(lo+hi)/2
        if (lp>self%log_p(j)) then
          hi=j
        else
          lo=j
        endif
      enddo
      a=(lp-self%log_p(lo))/(self%log_p(hi)-self%log_p(lo))
      ! Interpolate in log abundance except next to a true zero.
      do j=1,size(f)
        associate(left=>self%weights(lo,j),right=>self%weights(hi,j))
          if (min(left,right)>0) then
            f(j)=exp((1-a)*log(left)+a*log(right))
          else
            f(j)=(1-a)*left+a*right
          endif
        end associate
      enddo
    endif
    x(self%ids)=total*(f/sum(f))
  end subroutine
end module
