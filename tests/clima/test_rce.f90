program test_rce
  use clima, only: dp, AdiabatClimate, RCEOptions
  use clima_test_paths, only: fixture_file, data_dir
  use clima_rce_thermo, only: lift_parcel
  use clima_rce_profile, only: RCEColumn, reconstruct, gap_tangents
  use clima_rce_solver, only: storage_column, solve_face, advance, RCEStepper, RCEResult, thermal_balance
  use clima_const, only: Rgas
  use clima_eqns, only: heat_capacity_eval
  implicit none
  type(AdiabatClimate) :: c
  type(RCEColumn) :: col
  character(:), allocatable :: err
  real(dp) :: x(7),g(7),budget(7),p,t,path(50),cp,beta(2),r,h,y(9),guess(9)
  logical :: good
  integer :: j

  c=AdiabatClimate(fixture_file('species.yaml'),fixture_file('settings_rce.yaml'), &
                   fixture_file('sun.txt'),data_dir,err=err)
  if (allocated(err)) error stop err
  h=1.e-6_dp
  x=0
  x(3)=1
  t=300
  p=1.e6_dp
  call heat_capacity_eval(c%sp%g(3)%thermo,t,good,cp)
  if (.not.good) error stop 'fixture heat capacity'
  call lift_parcel(c%sp,c%RH,p,t,x,p*exp(-h),path(:1),g,good)
  if (.not.good) error stop 'dry lift'
  if (abs(log(t/path(1))/h-Rgas*1.e-7_dp/cp)>1.e-6_dp) error stop 'dry slope'

  ! Saturated steam must remain on the saturation curve, including
  ! across the freezing point. No dry gas is available for normalization.
  x=0
  x(1)=1
  p=c%sp%g(1)%sat%sat_pressure(t)
  call lift_parcel(c%sp,c%RH,p,t,x,p/10,path,g,good)
  if (.not.good) error stop 'pure steam'
  if (abs(c%sp%g(1)%sat%sat_pressure(path(50))*10/p-1)>1.e-7_dp) error stop 'pure saturation'

  ! Graham zero-dry limit for two saturated vapors.
  t=200
  do j=1,2
    associate(s=>c%sp%g(j)%sat)
      x(j)=s%sat_pressure(t)
      beta(j)=s%latent_heat(t)*s%mu/(Rgas*t)
    end associate
  enddo
  p=sum(x)
  x=x/p
  r=1/dot_product(x(:2),beta)
  call lift_parcel(c%sp,c%RH,p,t,x,p*exp(-h),path(:1),g,good)
  if (.not.good) error stop 'two wet vapors'
  if (abs(log(t/path(1))/h-r)>1.e-6_dp) error stop 'two vapor slope'
  if (abs(sum(g)-1)>1.e-12_dp.or.minval(g)<0) error stop 'mole balance'

  ! An initial dry predictor crosses the steep critical fit in this
  ! ocean case. Its implicit saturated solution stays above 647 K.
  t=647.01322225080276_dp
  h=0.00983495944941324_dp
  p=207589932.14533874_dp
  x=0
  x(1)=.99522995534817171_dp
  x(3)=1-x(1)
  call lift_parcel(c%sp,c%RH,p*exp(h),t,x,p,path(:1),g,good)
  if (.not.good) error stop 'critical transition failed'
  if (path(1)<=647.or.path(1)>=t) error stop 'critical temperature'
  if (abs(c%sp%g(1)%sat%sat_pressure(path(1))/p-g(1))>1.e-10_dp) error stop 'critical saturation'

  budget=0
  budget(:3)=[270.e6_dp,5.e6_dp,1.e6_dp]
  y=0
  y(1)=260
  y(4)=15
  call reconstruct(c%sp,c%RH,budget,100._dp,.01_dp,y,col,.false.,good)
  if (.not.good) error stop 'reconstruct'
  guess=col%t
  call reconstruct(c%sp,c%RH,budget,100._dp,.01_dp,guess,col,.true.,good)
  if (.not.good.or.maxval(abs(guess-y))>1.e-9_dp) error stop 'gap round trip'
  if (maxval(abs(sum(col%x,dim=1)-1))>1.e-12_dp) error stop 'column normalization'
  if (maxval(abs(budget-col%condensed-col%p(1)*col%x(:,1)))>1.e-6_dp) error stop 'surface budget'
  call test_tangents()
  call test_temperature_domain()
  call test_thermal_balance()
  call test_refresh()
  call test_weak_derivative()
  call test_faces()
  call test_small_gap()
  call test_retries()

  ! The public entry points exercise the same implicit step. A nearly
  ! pure, fully convective column needs only a surface derivative.
  block
    real(dp) :: initial(c%nz),final(c%nz)
    type(RCEOptions) :: options
    integer :: steps
    c%P_top=100
    c%rad%photon_scale_factor=1.02_dp
    budget=0
    budget(1)=1.e7_dp
    budget(3)=100
    initial=190
    call c%initialize_stepper(budget,260._dp,initial,['N2','N2'],[1.e6_dp],reshape([1._dp,1._dp],[1,2]),err=err)
    if (.not.allocated(err).or.c%stepper_active()) error stop 'duplicate dry gas'
    call c%initialize_stepper(budget,260._dp,initial,err=err)
    if (allocated(err)) error stop err
    do while (c%rce_result%status=='running')
      call c%step(err)
      if (allocated(err)) error stop err
    enddo
    if (.not.c%rce_result%converged.or.abs(c%T_surf-263.699_dp)>.05_dp) error stop 'cold branch'
    final=c%T
    steps=c%rce_result%steps
    if (c%rce_result%radiation_calls/=1+2*steps) error stop 'unneeded derivatives'
    call c%destroy_stepper()
    call c%solve_rce(budget,260._dp,initial,options,err)
    if (allocated(err)) error stop err
    if (c%stepper_active().or.c%rce_result%steps/=steps) error stop 'stepper lifetime'
    associate(res=>c%rce_result)
      if (any((res%temperature_gap==0).neqv.c%convecting_with_below)) error stop 'temperature gap'
      if (abs(res%top_imbalance)>res%flux_error.or.res%flux_error>res%flux_tolerance) error stop 'flux diagnostics'
    end associate
    if (maxval(abs(c%T-final))>1.e-9_dp) error stop 'mismatched trajectories'
  end block

  ! Put the surface just below the end of the nitrogen fit. The forward
  ! derivative probe and first heating step both cross it. The solver
  ! must switch sides for the derivative and shorten the step.
  block
    real(dp) :: initial(c%nz)
    c%sp%g(3)%thermo%temps(2)=300.001_dp
    c%rad%photon_scale_factor=3
    budget=0
    budget(2:3)=[400._dp,1.e6_dp]
    initial=220
    call c%solve_rce(budget,300._dp,initial,RCEOptions(max_steps=1),err)
    if (allocated(err)) error stop err
    if (c%rce_result%steps/=1.or.c%rce_result%rejections%reconstruction==0) error stop 'heat capacity retry'
    if (c%T_surf<=300.or.c%T_surf>=300.001_dp) error stop 'temperature outside fit after retry'
  end block

contains
  subroutine test_temperature_domain()
    use clima_types, only: Species
    type(Species) :: sp
    type(RCEColumn) :: profile
    real(dp) :: partial(7),state(3)
    logical :: valid

    sp=c%sp
    partial=0
    partial(3)=1.e6_dp
    ! Both the parcel and the environment can be cold or hot if the
    ! heat capacity fit covers the temperatures encountered.
    state=30
    call reconstruct(sp,c%RH,partial,9.e5_dp,.01_dp,state,profile,.true.,valid)
    if (.not.valid) error stop 'cold nitrogen column'
    state=2400
    call reconstruct(sp,c%RH,partial,9.e5_dp,.01_dp,state,profile,.true.,valid)
    if (.not.valid) error stop 'hot nitrogen column'

    ! No subsequent parcel lift would catch invalid data at the top.
    state=[300._dp,300._dp,6001._dp]
    call reconstruct(sp,c%RH,partial,9.e5_dp,.01_dp,state,profile,.true.,valid)
    if (valid) error stop 'missing heat capacity at top'
    sp%g(3)%thermo%data=0
    state=300
    call reconstruct(sp,c%RH,partial,9.e5_dp,.01_dp,state,profile,.true.,valid)
    if (valid) error stop 'zero mixture heat capacity'
  end subroutine

  subroutine test_tangents()
    type(RCEColumn) :: trial
    real(dp) :: jac(9,9),state(9)
    integer :: i
    ! Compare the propagated and directly perturbed moist profiles.
    call gap_tangents(c%sp,c%RH,col,y,100._dp,.01_dp,jac,good)
    if (.not.good) error stop 'gap tangents'
    do i=2,9
      trial=col
      state=y
      state(i)=state(i)+.001_dp
      call reconstruct(c%sp,c%RH,budget,100._dp,.01_dp,state,trial,.false.,good,first=i)
      if (.not.good) error stop 'gap perturbation'
      if (maxval(abs(jac(:,i)-(trial%t-col%t)/.001_dp))>.005_dp) error stop 'propagated temperature derivative'
    enddo
  end subroutine

  subroutine test_thermal_balance()
    real(dp) :: state(4),flux(4),gross(4),thermal(4,4),err_k
    integer :: base
    state=[300._dp,0._dp,1._dp,0._dp]
    ! Internal convective fluxes cancel, even for the surface block.
    flux=[10._dp,.001_dp,20._dp,0._dp]
    gross=300
    thermal=0
    thermal(2,:)=[-1._dp,-1._dp,.0005_dp,.0005_dp]
    thermal(4,3:)=-.0005_dp
    call thermal_balance(state,flux,gross,thermal,err_k,base)
    if (base/=2.or.abs(err_k-.5_dp)>1.e-6_dp) error stop 'weakly emitting block'
    thermal=0
    call thermal_balance(state,flux,gross,thermal,err_k,base)
    if (err_k<1.e10_dp) error stop 'unbalanced transparent block'
    flux(2)=epsilon(1._dp)*gross(2)
    call thermal_balance(state,flux,gross,thermal,err_k,base)
    if (err_k/=0) error stop 'balanced transparent block'

    ! The whole upper block balances. Its top cell alone would need
    ! downward convection, even though the flux is less than 1e-10 W/m².
    flux(2)=0
    flux(3)=-6.e-11_dp
    thermal(4,4)=-1.e-11_dp
    call thermal_balance(state,flux,gross,thermal,err_k,base)
    if (base/=3.or.abs(err_k-6)>0.01_dp) error stop 'weakly heated neutral layer'
    flux(3)=-flux(3)
    call thermal_balance(state,flux,gross,thermal,err_k,base)
    if (err_k/=0) error stop 'upward convection can balance cooling'
  end subroutine

  subroutine test_refresh()
    type(RCEStepper) :: s,nonlinear
    type(RCEResult) :: result
    character(:), allocatable :: msg
    logical :: valid

    s%y=[300._dp,2._dp]
    s%flux=[0._dp,1._dp]
    s%gross=[300._dp,300._dp]
    s%capacity=[1._dp,1._dp]
    allocate(s%jac(2,2),s%mass(2,2),s%tangent(2,2),s%thermal(2,2))
    call simple_column(s%y,s%current,1,valid)
    s%dt=100
    ! Deliberately overestimate the cooling slope. The first trial moves
    ! only 0.2 K. The complete derivative should give 1/(1+1/dt) K.
    s%thermal=0
    s%thermal(2,2)=-5
    nonlinear=s
    call advance(s,result,simple_column,cooling,msg)
    if (allocated(msg)) error stop msg
    if (result%jacobian_retries/=1.or.result%full_jacobian_steps/=1) error stop 'missed refresh'
    if (result%steps/=1.or.result%pseudo_time/=100.or.result%rejected/=0) error stop 'refresh advanced clock'
    if (result%radiation_columns/=3.or.result%radiation_calls/=5) error stop 'refresh accounting'
    if (abs(s%y(2)-2-100._dp/101)>1.e-10_dp.or.s%force_full_next) error stop 'refresh state'

    ! With a curved flux law even the full derivative misses. Accept
    ! once and start the next step with full derivatives as well.
    result=RCEResult()
    call advance(nonlinear,result,simple_column,curved_cooling,msg)
    if (allocated(msg)) error stop msg
    if (.not.nonlinear%force_full_next.or.result%jacobian_retries/=1) error stop 'lost full derivative request'
    call advance(nonlinear,result,simple_column,curved_cooling,msg)
    if (allocated(msg)) error stop msg
    if (result%full_jacobian_steps/=2.or.result%jacobian_retries/=1) error stop 'repeated cheap proposal'
  end subroutine

  subroutine test_weak_derivative()
    type(RCEStepper) :: s
    type(RCEResult) :: result
    character(:), allocatable :: msg
    logical :: valid

    s%y=[300._dp,2._dp]
    s%gross=[2000._dp,2000._dp]
    s%flux=[0._dp,0._dp]
    s%capacity=[1._dp,1._dp]
    allocate(s%jac(2,2),s%mass(2,2),s%tangent(2,2),s%thermal(2,2))
    call simple_column(s%y,s%current,1,valid)
    s%thermal=0
    s%thermal(2,2)=-1.e-12_dp
    s%options%full_jacobian=.true.
    s%dt=1
    call advance(s,result,simple_column,weak_cooling,msg)
    if (allocated(msg)) error stop msg
    ! At 1000 W/m² the signal from a 0.02 K perturbation rounds away.
    if (abs(s%jac(2,2)+1.e-12_dp)>5.e-14_dp) error stop 'unresolved weak derivative'
    if (result%radiation_columns/=2) error stop 'extra radiation perturbation'
  end subroutine

  subroutine weak_cooling(column,flux,capacity,msg)
    type(RCEColumn), intent(in) :: column
    real(dp), intent(out) :: flux(:),capacity(:)
    character(:), allocatable, intent(out) :: msg
    real(dp) :: outgoing
    outgoing=1000._dp+1.e-12_dp*(column%t(2)-302)
    flux=[300._dp-column%t(1),1000._dp-outgoing]
    capacity=1
  end subroutine

  subroutine curved_cooling(column,flux,capacity,msg)
    type(RCEColumn), intent(in) :: column
    real(dp), intent(out) :: flux(:),capacity(:)
    character(:), allocatable, intent(out) :: msg
    call cooling(column,flux,capacity,msg)
    flux(2)=flux(2)+0.8_dp*(column%t(2)-302)**2
  end subroutine

  subroutine cooling(column,flux,capacity,msg)
    type(RCEColumn), intent(in) :: column
    real(dp), intent(out) :: flux(:),capacity(:)
    character(:), allocatable, intent(out) :: msg
    flux=[300._dp,303._dp]-column%t
    capacity=1
  end subroutine

  subroutine test_small_gap()
    real(dp) :: state(2),flux(2),a(2,2),mass(2,2),z(2),w(2),dt
    logical :: free(2),change(2),orientation,ok
    a=0
    mass=reshape([1.e6_dp,2.e6_dp,0._dp,1.e6_dp],[2,2])
    dt=2.e-4_dp
    state=[300._dp,2.e-10_dp]
    flux=[2._dp,0._dp]
    free=.true.
    ! The open solution has a -6e-10 K gap. Clipping it would introduce
    ! a 3 W/m^2 top imbalance. Closing it changes the surface increment.
    call solve_face(state,flux,a,mass,dt,free,z,w,change,orientation,ok)
    if (.not.ok.or..not.change(2)) error stop 'tiny negative gap must close'
    free(2)=.false.
    call solve_face(state,flux,a,mass,dt,free,z,w,change,orientation,ok)
    if (.not.ok.or.any(change).or.z(2)/=0) error stop 'closed gap'
    if (maxval(abs(w-[1.5_dp,0._dp]))>1.e-10_dp) error stop 'closed flux'
    if (maxval(abs(flux-matmul(mass,z-state)/dt-w))>1.e-3_dp) error stop 'step imbalance'

    ! At zero gap and zero flux either assignment is valid.
    state(2)=0
    flux=0
    call solve_face(state,flux,a,mass,dt,free,z,w,change,orientation,ok)
    if (.not.ok.or.any(change).or.any(z/=state).or.any(w/=0)) error stop 'neutral tie'
    flux(1)=-3.e-10_dp
    call solve_face(state,flux,a,mass,dt,free,z,w,change,orientation,ok)
    if (.not.ok.or..not.change(2)) error stop 'weak negative flux must open a gap'
    flux(1)=0
    free(2)=.true.
    call solve_face(state,flux,a,mass,dt,free,z,w,change,orientation,ok)
    if (.not.ok.or.any(change).or.any(z/=state).or.any(w/=0)) error stop 'open tie'
  end subroutine

  subroutine test_retries()
    type(RCEStepper) :: s
    type(RCEResult) :: result
    character(:), allocatable :: msg
    logical :: valid
    ! With unit capacities and top flux 2*gap, dt=1 cycles between
    ! faces, dt=1/2 is singular on the open face, dt=1/4 succeeds.
    s%y=[300._dp,0._dp]
    s%flux=[-1._dp,0._dp]
    s%gross=[1._dp,1._dp]
    s%capacity=[1._dp,1._dp]
    allocate(s%jac(2,2),s%mass(2,2),s%tangent(2,2),s%thermal(2,2))
    s%thermal=0
    call simple_column(s%y,s%current,1,valid)
    s%options%full_jacobian=.true.
    s%dt=1
    s%options%dt_reduction=0.5_dp
    s%options%dt_growth=3
    s%options%jacobian_eps=1
    call advance(s,result,simple_column,simple_flux,msg)
    if (allocated(msg)) error stop msg
    if (result%steps/=1.or.result%dt/=0.25_dp.or.s%dt/=0.75_dp) error stop 'retry timestep'
    if (result%rejected/=2.or.result%rejections%cycle/=1.or.result%rejections%linear_solve/=1) error stop 'reasons'
    if (result%max_constraint_iterations/=2.or.result%linear_solves/=6) error stop 'constraint counts'
    if (result%jacobian_columns/=2.or.result%radiation_calls/=3) error stop 'reuse on retry'
    if (any(s%y/=[299.75_dp,1._dp])) error stop 'retry state'
  end subroutine

  subroutine simple_column(state,column,first,valid)
    integer, intent(in) :: first
    real(dp), intent(inout) :: state(:)
    type(RCEColumn), intent(inout) :: column
    logical, intent(out) :: valid
    column%t=[state(1),state(1)+state(2)]
    valid=.true.
  end subroutine

  subroutine simple_flux(column,flux,capacity,msg)
    type(RCEColumn), intent(in) :: column
    real(dp), intent(out) :: flux(:),capacity(:)
    character(:), allocatable, intent(out) :: msg
    flux=[-1._dp,2*(column%t(2)-column%t(1))]
    capacity=1
  end subroutine

  subroutine test_faces()
    real(dp) :: state(3),flux(3),a(3,3),mass(3,3),z(3),w(3),storage(3)
    logical :: free(3),change(3),orientation,ok
    call storage_column(1,[2._dp,3._dp,1._dp],[1._dp,-2._dp,3._dp],storage)
    if (any(storage/=[8._dp,2._dp,5._dp])) error stop 'block storage'
    ! W = (gap1-3, gap2+2, 301-Ts). Both constraints must switch.
    state=[300._dp,0._dp,1._dp]
    flux=[-3._dp,3._dp,1._dp]
    a=0
    a(1,2)=1
    a(2,3)=1
    a(3,1)=-1
    mass=0
    free=state>0
    call solve_face(state,flux,a,mass,1._dp,free,z,w,change,orientation,ok)
    if (.not.ok.or.any(change.neqv.[.false.,.true.,.true.])) error stop 'pivot'
    free=free.neqv.change
    call solve_face(state,flux,a,mass,1._dp,free,z,w,change,orientation,ok)
    if (.not.ok.or.any(change).or..not.orientation) error stop 'valid face'
    if (any(z/=[301._dp,3._dp,0._dp]).or.any(w/=[0._dp,2._dp,0._dp])) error stop 'solution'
    a(3,1)=1
    call solve_face(state,flux,a,mass,1._dp,free,z,w,change,orientation,ok)
    if (.not.ok.or.orientation) error stop 'reversed orientation'
    a(3,1)=0
    call solve_face(state,flux,a,mass,1._dp,free,z,w,change,orientation,ok)
    if (ok) error stop 'singular face'
  end subroutine
end program
