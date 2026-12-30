module clima_rce_solver
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_rce_dry, only: RCEDryMix
  use clima_rce_profile, only: RCEColumn
  implicit none
  private
  public :: advance, RCEStepper, RCEOptions, RCEResult, solve_face, storage_column, flux_error, thermal_balance

  type :: RCEOptions
    integer :: max_steps=180
    real(dp) :: flux_atol=1.e-10_dp ! W/m^2
    real(dp) :: dt_initial=1.e5_dp ! pseudo-seconds
    real(dp) :: jacobian_eps=0.02_dp ! K, base perturbation for numerical derivatives
    real(dp) :: max_dlnp=0.01_dp ! parcel substep
    real(dp) :: dt_growth=3._dp, dt_reduction=0.25_dp
    real(dp) :: max_temperature_change=0._dp ! K, zero selects a local temperature-dependent limit
    real(dp) :: max_temperature_error=5._dp ! K
    real(dp) :: thermal_atol=0.005_dp ! K, zero selects flux-only convergence
    logical :: full_jacobian=.false.
    real(dp) :: flux_rtol=1.e-6_dp ! Fraction of absorbed stellar plus internal power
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
    real(dp) :: flux_tolerance=0 !! Effective flux tolerance for this column (W/m²).
    real(dp) :: top_imbalance=0 !! Net downward flux at the model top including internal heating (W/m²).
    real(dp), allocatable :: temperature_gap(:) !! Temperature excess over a parcel lifted from below (K).
    real(dp), allocatable :: convective_flux(:) !! Upward convective energy transport (W/m²).
    character(32) :: status='uninitialized'
    integer :: jacobian_columns=0, max_constraint_iterations=0
    real(dp) :: thermal_error=0 !! Largest unresolved heating scaled by the fixed-opacity response (K).
    integer :: thermal_block=0 !! Bottom of the block or portion tested, 0 for the surface.
    integer :: radiation_columns=0, thermal_responses=0, jacobian_retries=0, full_jacobian_steps=0
    type(RCERejections) :: rejections
  end type

  type :: RCEStepper
    type(RCEOptions) :: options
    type(RCEColumn) :: current, trial
    type(RCEDryMix), allocatable :: mix
    logical :: force_full_next=.false., chained=.false.
    real(dp) :: dt
    real(dp), allocatable :: thermal(:,:)
    real(dp), allocatable :: budget(:), y(:), flux(:), gross(:), capacity(:)
    real(dp), allocatable :: jac(:,:), tangent(:,:), mass(:,:)
  end type

  abstract interface
    subroutine decode_column(y,col,first,good)
      import dp, RCEColumn
      real(dp), intent(inout) :: y(:)
      type(RCEColumn), intent(inout) :: col
      integer, intent(in) :: first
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

  ! Scan down from the top of each convective block. Scale the unresolved
  ! heating of lo:hi by its response to uniform warming at fixed opacity.
  ! This estimates a residual in K, without bounding the temperature error.
  subroutine thermal_balance(y,flux,gross,thermal,error,block)
    real(dp), intent(in) :: y(:),flux(:),gross(:),thermal(:,:)
    real(dp), intent(out) :: error
    integer, intent(out) :: block
    real(dp) :: heating,slope,scale,scaled
    integer :: lo,hi

    error=0
    block=0
    hi=size(y)
    do lo=size(y),1,-1
      heating=flux(hi)
      slope=sum(thermal(hi,lo:hi))
      scale=gross(hi)
      if (lo>1) then
        heating=heating-flux(lo-1)
        slope=slope-sum(thermal(lo-1,lo:hi))
        scale=max(scale,gross(lo-1))
      endif
      if (y(lo)>0) then
        ! The whole block (including an isolated radiative level) must
        ! balance. Internal convective transport cancels.
        heating=abs(heating)
        hi=lo-1
      endif
      ! At a neutral interface upward convection can supply cooling
      ! losses above it. Only positive heating would require downward
      ! transport. Allow for cancellation of the gross radiation streams.
      heating=heating-epsilon(1._dp)*scale
      if (heating<=0) cycle
      ! An unbalanced transparent region has no finite thermal correction.
      if (heating>=huge(1._dp)*min(1._dp,abs(slope))) then
        scaled=huge(1._dp)
      else
        scaled=heating/abs(slope)
      endif
      if (scaled>error) then
        error=scaled
        block=lo-1
      endif
    enddo
  end subroutine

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
    real(dp) :: scale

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
    ! For a closed gap with negative flux, allow only for cancellation
    ! in its own row of the linearized balance. A fixed W/m² threshold
    ! can keep a weakly emitting layer locked to the one below.
    change(1)=.false.
    do j=2,n
      k=row(j)
      change(j)=free(j).and.z(j)<0
      if (free(j).or.w(k)>=0) cycle
      scale=abs(f(k))+dot_product(abs(jac(k,:)),abs(dy))+dot_product(abs(mass(k,:)),abs(dy))/dt
      change(j)=w(k)<-8*epsilon(1._dp)*scale
    enddo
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
    integer :: n
    real(dp) :: z(size(s%y)),w(size(s%y)),cap(size(s%y)),f(size(s%y)),target,forecast
    real(dp) :: limit(size(s%y))
    logical :: loaded(size(s%y)),full,missed

    n=size(s%y)
    limit=s%options%max_temperature_change
    if (s%options%max_temperature_change==0) limit=max(40._dp,(40._dp/300)*s%current%t)
    full=s%options%full_jacobian.or.s%force_full_next
    do
      call propose()
      if (allocated(err).or.result%status=='stalled') return

      ! A large promised improvement that fails to materialize is a
      ! reason to redo this step, once, with all radiative feedbacks.
      ! Neither a rejected trial nor its radiation has been published.
      target=0.5_dp*flux_error(s%y,s%flux)
      forecast=flux_error(z,s%flux+matmul(s%jac,z-s%y))
      missed=forecast<=target.and.flux_error(z,f)>target
      if (full.or..not.missed.or.count(loaded)==1) exit
      result%jacobian_retries=result%jacobian_retries+1
      full=.true.
    enddo

    s%force_full_next=missed
    if (full) result%full_jacobian_steps=result%full_jacobian_steps+1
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

  contains

    ! Reuse columns across constraint pivots and timestep reductions.
    ! A retry with full derivatives starts at the same accepted state
    ! and the same attempted timestep, with a fresh set of columns.
    subroutine propose()
      integer :: attempt,it,j
      logical :: free(n),change(n),good,oriented,seen(n,2*n+2)
      real(dp) :: pred(n)

      loaded=.false.
      s%jac=0
      s%mass=0
      if (.not.s%chained.or.full) s%tangent=0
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
            call derivative(j,err)
            if (allocated(err)) return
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
          good=all(abs(pred)<=limit)
          if (.not.good) result%rejections%predicted_change=result%rejections%predicted_change+1
        endif
        if (good) then
          call decode(z,s%trial,1,good)
          if (.not.good) result%rejections%reconstruction=result%rejections%reconstruction+1
        endif
        if (good) then
          good=all(abs(s%trial%t-s%current%t)<=limit)
          if (.not.good) result%rejections%temperature_change=result%rejections%temperature_change+1
        endif
        if (good) then
          good=maxval(abs(s%trial%t-s%current%t-pred))<=s%options%max_temperature_error
          if (.not.good) result%rejections%temperature_error=result%rejections%temperature_error+1
        endif
        if (good) then
          result%radiation_calls=result%radiation_calls+1
          call radiation(s%trial,f,cap,err)
          return
        endif
        result%rejected=result%rejected+1
        s%dt=s%dt*s%options%dt_reduction
      enddo
      result%status='stalled'
    end subroutine

    subroutine derivative(j,msg)
      integer, intent(in) :: j
      character(:), allocatable, intent(out) :: msg
      real(dp) :: eps,slope,noise,cap_eps
      integer :: fd_try
      logical :: good

      ! The surface perturbation moves the grid and may alter every
      ! opacity. Always compute it with a complete radiation call.
      if (j==1.or.full.or..not.s%chained) then
        eps=s%options%jacobian_eps
        ! For a full gap derivative, two nearby radiation calls can be
        ! indistinguishable in a weakly emitting layer. Balance roundoff
        ! in the derivative (noise/eps) against a forward difference
        ! error of order slope*eps/T. Limit the increase to 0.5% of T.
        if (full.and.j>1) then
          slope=abs(s%thermal(j,j)-s%thermal(j-1,j))
          noise=epsilon(1._dp)*s%gross(j)
          cap_eps=0.005_dp*s%current%t(j)
          if (noise>0.and.cap_eps>eps) then
            if (noise*s%current%t(j)>=slope*cap_eps**2) then
              eps=cap_eps
            else
              eps=max(eps,sqrt(noise*s%current%t(j)/slope))
            endif
          endif
        endif
        do fd_try=1,8
          z=s%y
          z(j)=z(j)+eps
          if (z(j)==s%y(j)) then
            good=.false.
            exit
          endif
          if (j>1) s%trial=s%current
          call decode(z,s%trial,j,good)
          if (good) exit
          ! Try the other side without ever evaluating a negative gap.
          if (eps>0.and.s%y(j)>=eps) then
            eps=-eps
          else
            eps=abs(eps)/2
          endif
        enddo
        if (.not.good) then
          msg='Unable to evaluate perturbed parcel profile for RCE Jacobian'
          return
        endif
        s%tangent(:,j)=(s%trial%t-s%current%t)/eps
      endif
      if (j==1.or.full) then
        result%radiation_calls=result%radiation_calls+1
        result%radiation_columns=result%radiation_columns+1
        call radiation(s%trial,f,cap,msg)
        if (allocated(msg)) return
        s%jac(:,j)=(f-s%flux)/eps
      else
        s%jac(:,j)=matmul(s%thermal,s%tangent(:,j))
      endif
    end subroutine
  end subroutine
end module
