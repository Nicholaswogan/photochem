module clima_rce_solver
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_rce_profile, only: RCEColumn
  implicit none
  private
  public :: advance, RCEStepper, RCEOptions, RCEResult, solve_face, storage_column, flux_error

  type :: RCEOptions
    integer :: max_steps=180
    real(dp) :: flux_atol=0.002_dp ! W/m^2
    real(dp) :: dt_initial=1.e5_dp ! pseudo-seconds
    real(dp) :: jacobian_eps=0.02_dp ! K
    real(dp) :: max_dlnp=0.01_dp ! parcel substep
    real(dp) :: dt_growth=2._dp, dt_reduction=0.25_dp
    real(dp) :: max_temperature_change=40._dp, max_temperature_error=5._dp ! K
  end type

  ! One count per rejected attempt, assigned to the first failed check.
  type, public :: RCERejections
    integer :: cycle=0, iteration_limit=0, linear_solve=0, orientation=0
    integer :: predicted_change=0, reconstruction=0, temperature_change=0, temperature_error=0
  end type

  type :: RCEResult
    logical :: converged=.false.
    integer :: steps=0, rejected=0, radiation_calls=0, linear_solves=0
    real(dp) :: pseudo_time=0, dt=0
    real(dp) :: flux_error=0 !! Maximum violation of the steady flux conditions (W/m²).
    real(dp) :: top_imbalance=0 !! Net downward flux at the model top including internal heating (W/m²).
    real(dp), allocatable :: temperature_gap(:) !! Temperature excess over a parcel lifted from below (K).
    real(dp), allocatable :: convective_flux(:) !! Upward convective energy transport (W/m²).
    character(32) :: status='uninitialized'
    integer :: jacobian_columns=0, max_constraint_iterations=0
    type(RCERejections) :: rejections
  end type

  type :: RCEStepper
    type(RCEOptions) :: options
    type(RCEColumn) :: current, trial
    real(dp) :: dt
    real(dp), allocatable :: budget(:), y(:), flux(:), capacity(:)
    real(dp), allocatable :: jac(:,:), tangent(:,:), mass(:,:)
  end type

  abstract interface
    subroutine decode_column(y,col,good)
      import dp, RCEColumn
      real(dp), intent(inout) :: y(:)
      type(RCEColumn), intent(inout) :: col
      logical, intent(out) :: good
    end subroutine
    subroutine evaluate_flux(col,flux,cap,msg)
      import dp, RCEColumn
      type(RCEColumn), intent(in) :: col
      real(dp), intent(out) :: flux(:),cap(:)
      character(:), allocatable, intent(out) :: msg
    end subroutine
  end interface

  interface
    subroutine dgesv(n,nrhs,a,lda,ipiv,b,ldb,info)
      import dp
      integer, intent(in) :: n,nrhs,lda,ldb
      integer, intent(out) :: ipiv(*),info
      real(dp), intent(inout) :: a(lda,*),b(ldb,*)
    end subroutine
  end interface
contains

  real(dp) function flux_error(y,f)
    real(dp), intent(in) :: y(:),f(:)
    integer :: n
    n=size(y)
    ! The top balance and all open interfaces must vanish. Neutral
    ! interfaces may carry positive upward convection at equilibrium.
    flux_error=max(abs(f(n)),-minval(f),maxval(abs(f(:n-1)),mask=y(2:)>0))
  end function

  subroutine storage_column(j,capacity,tangent,mass)
    integer, intent(in) :: j
    real(dp), intent(in) :: capacity(:),tangent(:)
    real(dp), intent(out) :: mass(:)
    integer :: i
    mass(:j-1)=0
    mass(j)=capacity(j)
    do i=j+1,size(mass)
      mass(i)=mass(i-1)+capacity(i)*tangent(i)
    enddo
    ! Add the smallest base-cell inertia which keeps every contiguous
    ! block starting at j at least as positive as its base cell.
    mass(j:)=mass(j:)+(capacity(j)-minval(mass(j:)))
  end subroutine

  ! One principal pivot of the mixed complementarity problem
  ! W = f + (jac - mass/dt) (z-y). Unknown 1 is unrestricted, W(n)=0.
  ! Only columns with free(j) or nonzero y(j) need to be populated.
  subroutine solve_face(y,f,jac,mass,dt,free,z,w,change,oriented,ok)
    real(dp), intent(in) :: y(:),f(:),jac(:,:),mass(:,:),dt
    logical, intent(in) :: free(:)
    real(dp), intent(out) :: z(:),w(:)
    logical, intent(out) :: change(:),oriented,ok
    integer :: idx(size(y)),row(size(y)),pivot(size(y)),j,k,m,n,info,sign_det
    real(dp) :: a(count(free),count(free)),rhs(count(free),1),dy(size(y))
    real(dp), parameter :: flux_tol=1.e-9_dp ! W/m^2

    n=size(y)
    ok=.false.
    oriented=.false.
    if (.not.free(1)) return
    m=count(free)
    idx(:m)=pack([(j,j=1,n)],free)
    row=[n,(j,j=1,n-1)]
    dy=merge(0._dp,-y,free)
    w=f+matmul(jac,dy)-matmul(mass,dy)/dt
    do j=1,m
      k=idx(j)
      rhs(j,1)=-w(row(k))
      a(:,j)=jac(row(idx(:m)),k)-mass(row(idx(:m)),k)/dt
    enddo
    call dgesv(m,1,a,m,pivot,rhs,m,info)
    if (info/=0.or..not.all(ieee_is_finite(rhs))) return
    dy(idx(:m))=rhs(:,1)
    z=y+dy
    w=f+matmul(jac,dy)-matmul(mass,dy)/dt
    if (.not.all(ieee_is_finite(w))) return
    ! Even a tiny negative gap can carry a large storage term M*gap/dt.
    ! Close it and solve again so z and w satisfy the same energy equations.
    change=merge(z < 0,w(row) < -flux_tol,free)
    change(1)=.false.
    ! With the total balance first every storage-only face has negative
    ! determinant. A reversal implies a singularity along this frozen face.
    sign_det=1
    do j=1,m
      if (pivot(j)/=j) sign_det=-sign_det
      if (a(j,j)<0) sign_det=-sign_det
    enddo
    oriented=sign_det<0
    ok=.true.
  end subroutine

  subroutine advance(s,result,decode,radiation,err)
    type(RCEResult), intent(inout) :: result
    procedure(decode_column) :: decode
    procedure(evaluate_flux) :: radiation
    type(RCEStepper), intent(inout) :: s
    character(:), allocatable, intent(out) :: err
    integer :: n,j,attempt,it,fd_try
    real(dp) :: z(size(s%y)),w(size(s%y)),pred(size(s%y)),cap(size(s%y)),f(size(s%y)),eps
    logical :: free(size(s%y)),loaded(size(s%y)),change(size(s%y)),good,oriented
    logical :: seen(size(s%y),2*(size(s%y))+2)
    n=size(s%y)
    loaded=.false.
    s%jac=0
    s%mass=0
    s%tangent=0
    do attempt=1,24
      if (s%dt<1.e-6_dp) exit
      free=s%y>0
      good=.false.
      do it=1,size(seen,2)
        if (any(all(seen(:,:it-1).eqv.spread(free,2,it-1),dim=1))) then
          result%rejections%cycle=result%rejections%cycle+1
          exit
        endif
        seen(:,it)=free
        do j=1,n
          if (.not.free(j).or.loaded(j)) cycle
          ! Try the opposite side at the edge of the thermodynamic
          ! domain, without ever evaluating a negative gap.
          eps=s%options%jacobian_eps
          do fd_try=1,8
            z=s%y
            z(j)=z(j)+eps
            if (z(j)==s%y(j)) then
              good=.false.
              exit
            endif
            call decode(z,s%trial,good)
            if (good) exit
            if (eps>0.and.s%y(j)>=eps) then
              eps=-eps
            else
              eps=abs(eps)/2
            endif
          enddo
          if (.not.good) then
            err='Unable to evaluate perturbed parcel profile for RCE Jacobian'
            return
          endif
          result%radiation_calls=result%radiation_calls+1
          call radiation(s%trial,f,cap,err)
          if (allocated(err)) return
          s%tangent(:,j)=(s%trial%t-s%current%t)/eps
          s%jac(:,j)=(f-s%flux)/eps
          call storage_column(j,s%capacity,s%tangent(:,j),s%mass(:,j))
          loaded(j)=.true.
          result%jacobian_columns=result%jacobian_columns+1
        enddo
        call solve_face(s%y,s%flux,s%jac,s%mass,s%dt,free,z,w,change,oriented,good)
        result%linear_solves=result%linear_solves+1
        result%max_constraint_iterations=max(result%max_constraint_iterations,it)
        if (.not.good) then
          result%rejections%linear_solve=result%rejections%linear_solve+1
          exit
        endif
        if (.not.any(change)) then
          good=oriented
          if (.not.oriented) result%rejections%orientation=result%rejections%orientation+1
          exit
        endif
        free=free.neqv.change
        good=.false.
      enddo

      if (it>size(seen,2)) result%rejections%iteration_limit=result%rejections%iteration_limit+1

      if (good) then
        pred=matmul(s%tangent,z-s%y)
        good=maxval(abs(pred))<=s%options%max_temperature_change
        if (.not.good) result%rejections%predicted_change=result%rejections%predicted_change+1
      endif
      if (good) then
        call decode(z,s%trial,good)
        if (.not.good) result%rejections%reconstruction=result%rejections%reconstruction+1
      endif
      if (good) then
        good=maxval(abs(s%trial%t-s%current%t))<=s%options%max_temperature_change
        if (.not.good) result%rejections%temperature_change=result%rejections%temperature_change+1
      endif
      if (good) then
        good=maxval(abs(s%trial%t-s%current%t-pred))<=s%options%max_temperature_error
        if (.not.good) result%rejections%temperature_error=result%rejections%temperature_error+1
      endif
      if (good) then
        result%radiation_calls=result%radiation_calls+1
        call radiation(s%trial,f,cap,err)
        if (allocated(err)) return
        s%current=s%trial
        s%y=z
        s%flux=f
        s%capacity=cap
        associate(r=>result)
          r%steps=r%steps+1
          r%dt=s%dt
          r%pseudo_time=r%pseudo_time+s%dt
          r%convective_flux=merge(max(w(:n-1),0._dp),0._dp,z(2:)==0)
        end associate
        s%dt=min(1.e15_dp,s%options%dt_growth*s%dt)
        return
      endif
      result%rejected=result%rejected+1
      s%dt=s%dt*s%options%dt_reduction
    enddo
    result%status='stalled'
  end subroutine
end module
