subroutine clima_rce_start(ptr,ng,budget,ts,nz,t,max_steps,atol,dt,eps,dlnp,solve,err) bind(c)
  use clima, only: AdiabatClimate, RCEOptions
  type(c_ptr), value :: ptr
  integer(c_int), value :: ng,nz,max_steps
  real(c_double), intent(in) :: budget(ng), t(nz)
  real(c_double), value :: ts,atol,dt,eps,dlnp
  logical(c_bool), value :: solve
  character(c_char), intent(out) :: err(err_len+1)
  type(AdiabatClimate), pointer :: c
  type(RCEOptions) :: options
  character(:), allocatable :: msg

  call c_f_pointer(ptr,c)
  options=RCEOptions(max_steps,atol,dt,eps,dlnp)
  if (solve) then
    call c%solve_rce(budget,ts,t,msg,options)
  else
    call c%initialize_stepper(budget,ts,t,msg,options)
  endif
  err(1)=c_null_char
  if (allocated(msg)) call copy_string_ftoc(msg,err)
end subroutine

subroutine clima_rce_step(ptr,err) bind(c)
  use clima, only: AdiabatClimate
  type(c_ptr), value :: ptr
  character(c_char), intent(out) :: err(err_len+1)
  type(AdiabatClimate), pointer :: c
  character(:), allocatable :: msg

  call c_f_pointer(ptr,c)
  call c%step(msg)
  err(1)=c_null_char
  if (allocated(msg)) call copy_string_ftoc(msg,err)
end subroutine

subroutine clima_rce_destroy(ptr) bind(c)
  use clima, only: AdiabatClimate
  type(c_ptr), value :: ptr
  type(AdiabatClimate), pointer :: c
  call c_f_pointer(ptr,c)
  call c%destroy_stepper()
end subroutine

logical(c_bool) function clima_rce_active(ptr) bind(c)
  use clima, only: AdiabatClimate
  type(c_ptr), value :: ptr
  type(AdiabatClimate), pointer :: c
  call c_f_pointer(ptr,c)
  clima_rce_active=c%stepper_active()
end function

subroutine clima_rce_result(ptr,status,steps,rejected,calls,solves,time,dt,residual,top,gaps,flux,has_flux) bind(c)
  use clima, only: AdiabatClimate
  type(c_ptr), value :: ptr
  character(c_char), intent(out) :: status(33)
  integer(c_int), intent(out) :: steps,rejected,calls,solves
  real(c_double), intent(out) :: time,dt,residual,top,gaps(*),flux(*)
  logical(c_bool), intent(out) :: has_flux
  type(AdiabatClimate), pointer :: c
  call c_f_pointer(ptr,c)
  associate(r=>c%rce_result)
    call copy_string_ftoc(r%status,status)
    steps=r%steps
    rejected=r%rejected
    calls=r%radiation_calls
    solves=r%linear_solves
    time=r%pseudo_time
    dt=r%dt
    residual=r%residual
    top=r%top
    if (allocated(r%gaps)) gaps(:c%nz)=r%gaps
    has_flux=allocated(r%convective_flux)
    if (has_flux) flux(:c%nz)=r%convective_flux
  end associate
end subroutine
