subroutine clima_rce_defaults(max_steps, flux_atol, dt_initial, jacobian_eps, max_dlnp, &
                              dt_growth, dt_reduction, max_temperature_change, max_temperature_error, &
                              thermal_atol, full_jacobian, flux_rtol) bind(c)
  use clima, only: RCEOptions
  integer(c_int), intent(out) :: max_steps
  real(c_double), intent(out) :: flux_atol, dt_initial, jacobian_eps, max_dlnp
  real(c_double), intent(out) :: dt_growth, dt_reduction, max_temperature_change, max_temperature_error
  real(c_double), intent(out) :: thermal_atol, flux_rtol
  logical(c_bool), intent(out) :: full_jacobian
  type(RCEOptions), parameter :: defaults = RCEOptions()

  max_steps = defaults%max_steps
  flux_atol = defaults%flux_atol
  flux_rtol = defaults%flux_rtol
  dt_initial = defaults%dt_initial
  jacobian_eps = defaults%jacobian_eps
  max_dlnp = defaults%max_dlnp
  dt_growth = defaults%dt_growth
  dt_reduction = defaults%dt_reduction
  max_temperature_change = defaults%max_temperature_change
  max_temperature_error = defaults%max_temperature_error
  thermal_atol = defaults%thermal_atol
  full_jacobian = defaults%full_jacobian
end subroutine

subroutine clima_rce_start(ptr,ng,budget,ts,nz,t,max_steps,atol,dt,eps,dlnp, &
                               growth,reduction,max_change,max_error,thermal_atol,full_jacobian,flux_rtol, &
                               ns,names,np,pressures,weights,solve,err) bind(c)
  use clima, only: AdiabatClimate, RCEOptions, s_str_len
  type(c_ptr), value :: ptr
  integer(c_int), value :: ng,nz,max_steps
  real(c_double), intent(in) :: budget(ng), t(nz)
  real(c_double), value :: ts,atol,dt,eps,dlnp,growth,reduction,max_change,max_error
  real(c_double), value :: thermal_atol,flux_rtol
  logical(c_bool), value :: full_jacobian,solve
  integer(c_int), value :: ns,np
  character(kind=c_char), intent(in) :: names(ns*s_str_len+1)
  real(c_double), intent(in) :: pressures(np),weights(np,ns)
  character(s_str_len) :: sp_custom(ns)
  integer :: i,j
  character(c_char), intent(out) :: err(err_len+1)
  type(AdiabatClimate), pointer :: c
  type(RCEOptions) :: options
  character(:), allocatable :: msg

  call c_f_pointer(ptr,c)
  options=RCEOptions(max_steps=max_steps,flux_atol=atol,dt_initial=dt,jacobian_eps=eps,max_dlnp=dlnp, &
                     dt_growth=growth,dt_reduction=reduction,max_temperature_change=max_change, &
                     max_temperature_error=max_error,thermal_atol=thermal_atol,full_jacobian=logical(full_jacobian), &
                     flux_rtol=flux_rtol)
  if (ns>0) then
    do i=1,ns
      do j=1,s_str_len
        sp_custom(i)(j:j)=names(j+(i-1)*s_str_len)
      enddo
    enddo
    if (solve) then
      call c%solve_rce(budget,ts,t,sp_custom,pressures,weights,options,msg)
    else
      call c%initialize_stepper(budget,ts,t,sp_custom,pressures,weights,options,msg)
    endif
  else if (solve) then
    call c%solve_rce(budget,ts,t,options,msg)
  else
    call c%initialize_stepper(budget,ts,t,options,msg)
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

subroutine clima_rce_result(ptr,status,steps,rejected,calls,solves,columns,max_iterations,rejections, &
                           time,dt,flux_error,top_imbalance,temperature_gap,flux,has_flux,thermal_error,thermal_block, &
                           radiation_columns,thermal_responses,jacobian_retries,full_jacobian_steps,flux_tolerance) bind(c)
  use clima, only: AdiabatClimate
  type(c_ptr), value :: ptr
  character(c_char), intent(out) :: status(33)
  integer(c_int), intent(out) :: steps,rejected,calls,solves,columns,max_iterations,rejections(8)
  real(c_double), intent(out) :: time,dt,flux_error,top_imbalance,temperature_gap(*),flux(*)
  logical(c_bool), intent(out) :: has_flux
  real(c_double), intent(out) :: thermal_error,flux_tolerance
  integer(c_int), intent(out) :: thermal_block,radiation_columns,thermal_responses,jacobian_retries,full_jacobian_steps
  type(AdiabatClimate), pointer :: c
  call c_f_pointer(ptr,c)
  associate(r=>c%rce_result)
    call copy_string_ftoc(r%status,status)
    steps=r%steps
    rejected=r%rejected
    calls=r%radiation_calls
    solves=r%linear_solves
    columns=r%jacobian_columns
    max_iterations=r%max_constraint_iterations
    associate(a=>r%rejections)
      rejections=[a%cycle,a%iteration_limit,a%linear_solve,a%orientation, &
                  a%predicted_change,a%reconstruction,a%temperature_change,a%temperature_error]
    end associate
    time=r%pseudo_time
    dt=r%dt
    flux_error=r%flux_error
    flux_tolerance=r%flux_tolerance
    top_imbalance=r%top_imbalance
    thermal_error=r%thermal_error
    thermal_block=r%thermal_block
    radiation_columns=r%radiation_columns
    thermal_responses=r%thermal_responses
    jacobian_retries=r%jacobian_retries
    full_jacobian_steps=r%full_jacobian_steps
    if (allocated(r%temperature_gap)) temperature_gap(:c%nz)=r%temperature_gap
    has_flux=allocated(r%convective_flux)
    if (has_flux) flux(:c%nz)=r%convective_flux
  end associate
end subroutine
