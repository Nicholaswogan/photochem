submodule(clima_adiabat) clima_adiabat_stepper
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: k_boltz, N_avo
  use clima_eqns, only: gravity
  use clima_rce_profile, only: RCEColumn, reconstruct, gap_tangents
  use clima_radtran, only: thermal_response
  use clima_rce_solver, only: advance, flux_error, thermal_balance
  implicit none
contains

  module procedure stepper_active
    stepper_active=allocated(self%stepper)
  end procedure

  module procedure destroy_stepper
    if (allocated(self%stepper)) deallocate(self%stepper)
  end procedure

  module procedure solve_rce_default
    call self%initialize_stepper(P_i_surf,T_surf_guess,T_guess,options,err)
    if (.not.allocated(err)) call integrate(self,err)
  end procedure

  module procedure solve_rce_custom
    call self%initialize_stepper(P_i_surf,T_surf_guess,T_guess,sp_custom,P_custom,mix_custom,options,err)
    if (.not.allocated(err)) call integrate(self,err)
  end procedure

  subroutine integrate(self,err)
    class(AdiabatClimate), intent(inout) :: self
    character(:), allocatable, intent(out) :: err
    do while (self%rce_result%status=='running')
      call self%step(err)
      if (allocated(err)) exit
    enddo
    call self%destroy_stepper()
  end subroutine

  module procedure initialize_stepper_default
    call start(self,P_i_surf,T_surf_guess,T_guess,options,err=err)
  end procedure

  module procedure initialize_stepper_custom
    call start(self,P_i_surf,T_surf_guess,T_guess,options,sp_custom,P_custom,mix_custom,err)
  end procedure

  subroutine start(self,P_i_surf,T_surf_guess,T_guess,options,sp_custom,P_custom,mix_custom,err)
    class(AdiabatClimate), intent(inout) :: self
    real(dp), intent(in) :: P_i_surf(:),T_surf_guess,T_guess(:)
    type(RCEOptions), optional, intent(in) :: options
    character(*), optional, intent(in) :: sp_custom(:)
    real(dp), optional, intent(in) :: P_custom(:),mix_custom(:,:)
    character(:), allocatable, intent(out) :: err
    type(RCEStepper), allocatable :: s
    integer :: n
    logical :: good

    if (allocated(self%stepper)) then
      err='An RCE stepper is already active. Destroy it before restarting.'
      return
    endif
    n=self%nz+1
    if (size(P_i_surf)/=self%sp%ng.or.size(T_guess)/=self%nz) then
      err='Expected one surface pressure per gas and one temperature per layer'
      return
    endif
    if (.not.all(ieee_is_finite(P_i_surf)).or..not.ieee_is_finite(self%P_top).or. &
        .not.all(ieee_is_finite(self%RH)).or..not.all(ieee_is_finite(T_guess)).or. &
        .not.ieee_is_finite(T_surf_guess)) then
      err='RCE requires finite pressures, temperatures and relative humidities'
      return
    endif
    if (any(P_i_surf<0).or.self%P_top<=0.or.any(self%RH<0).or.any(self%RH>1)) then
      err='RCE requires nonnegative pressure budgets, positive P_top and RH in [0,1]'
      return
    endif
    if (any(T_guess<=0).or.T_surf_guess<=0) then
      err='RCE requires finite positive temperatures'
      return
    endif
    allocate(s)
    if (present(sp_custom)) then
      allocate(s%mix)
      call s%mix%init(self%species_names,sp_custom,P_custom,mix_custom,err)
      if (allocated(err)) return
    endif
    if (present(options)) s%options=options
    associate(o=>s%options)
      if (.not.all(ieee_is_finite([o%flux_atol,o%flux_rtol,o%thermal_atol,o%dt_initial,o%jacobian_eps,o%max_dlnp, &
                                    o%dt_growth,o%dt_reduction,o%max_temperature_change,o%max_temperature_error]))) then
        err='RCE options must be finite'
        return
      endif
      if (min(o%flux_atol,o%flux_rtol)<0.or.max(o%flux_atol,o%flux_rtol)==0) then
        err='RCE requires nonnegative flux_atol and flux_rtol with at least one positive tolerance'
        return
      endif
      if (o%thermal_atol<0) then
        err='RCE requires nonnegative thermal_atol'
        return
      endif
      if (o%max_temperature_change<0.or.o%max_temperature_error<=0) then
        err='RCE requires max_temperature_change >= 0 and max_temperature_error > 0'
        return
      endif
      if (o%dt_growth<1.or.o%dt_reduction<=0.or.o%dt_reduction>=1) then
        err='RCE requires dt_growth >= 1 and 0 < dt_reduction < 1'
        return
      endif
      if (o%max_steps<1.or.o%dt_initial<=0.or.o%jacobian_eps<=0.or. &
          o%max_dlnp<1.e-5_dp.or.o%max_dlnp>0.1_dp) then
        err='Invalid RCE options. Use positive values and max_dlnp in [1e-5, 0.1]'
        return
      endif
    end associate
    s%dt=s%options%dt_initial
    s%budget=P_i_surf
    s%y=[T_surf_guess,T_guess]
    allocate(s%flux(n),s%gross(n),s%capacity(n),s%jac(n,n),s%tangent(n,n),s%mass(n,n),s%thermal(n,n))
    call reconstruct(self%sp,self%RH,s%budget,self%P_top,s%options%max_dlnp,s%y,s%current,.true.,good,s%mix)
    if (.not.good) then
      err='Cannot construct initial RCE column. Check surface pressure, heat capacity ranges and parcel thermodynamics.'
      return
    endif
    self%rce_result=RCEResult(radiation_calls=1)
    call evaluate(self,s%current,s%flux,s%capacity,err)
    if (allocated(err)) return
    call publish(self,s,err)
    if (allocated(err)) return
    call move_alloc(s,self%stepper)
  end subroutine

  module procedure step
    type(RCEStepper), allocatable :: s
    character(:), allocatable :: restore_error
    integer :: i,n,cost
    if (.not.allocated(self%stepper)) then
      err='Initialize the RCE stepper before stepping'
      return
    endif
    if (self%rce_result%status/='running') then
      err='The RCE stepper has stopped. Check the result and restart if needed.'
      return
    endif
    ! Separate the workspace from self while mutating the radiation model.
    call move_alloc(self%stepper,s)
    ! Use local parcel derivatives only when fewer layer evaluations
    ! are expected than for separate perturbations above the open gaps.
    ! A failed local derivative falls back to direct perturbations.
    s%chained=.false.
    if (.not.s%options%full_jacobian.and..not.s%force_full_next) then
      n=size(s%y)
      cost=sum([(merge(n-i+1,0,s%y(i)>0),i=2,n)])
      if (cost>(count(s%current%x(:,1)>0)+1)*(n-1)) then
        call gap_tangents(self%sp,self%RH,s%current,s%y,self%P_top,s%options%max_dlnp,s%tangent,s%chained,s%mix)
      endif
    endif
    call advance(s,self%rce_result,decode,radiation,err)
    if (allocated(err).or.self%rce_result%status=='stalled') then
      ! A derivative evaluation may have changed the radiation workspace.
      if (allocated(err)) self%rce_result%status='error'
      self%rce_result%radiation_calls=self%rce_result%radiation_calls+1
      call evaluate(self,s%current,s%flux,s%capacity,restore_error)
      if (allocated(restore_error)) err='Failed to restore accepted atmosphere: '//restore_error
    else
      call publish(self,s,err)
      if (allocated(err)) self%rce_result%status='error'
    endif
    call move_alloc(s,self%stepper)
  contains
    subroutine decode(y,col,first,good)
      integer, intent(in) :: first
      real(dp), intent(inout) :: y(:)
      type(RCEColumn), intent(inout) :: col
      logical, intent(out) :: good
      call reconstruct(self%sp,self%RH,s%budget,self%P_top,s%options%max_dlnp,y,col,.false.,good,s%mix,first)
    end subroutine

    subroutine radiation(col,flux,cap,msg)
      type(RCEColumn), intent(in) :: col
      real(dp), intent(out) :: flux(:),cap(:)
      character(:), allocatable, intent(out) :: msg
      call evaluate(self,col,flux,cap,msg)
    end subroutine
  end procedure

  ! Use the parent's geometry and radiative grid as scratch. Only accepted
  ! columns are visible between public steps. Positive flux is downward.
  subroutine evaluate(self,col,flux,cap,err)
    class(AdiabatClimate), intent(inout) :: self
    type(RCEColumn), intent(in) :: col
    real(dp), intent(out) :: flux(:),cap(:)
    character(:), allocatable, intent(out) :: err
    integer :: i
    real(dp) :: density

    self%T_surf=col%t(1)
    self%T=col%t(2:)
    self%P_surf=col%p(1)
    self%P=col%p(2:)
    self%f_i_surf=col%x(:,1)
    self%f_i=transpose(col%x(:,2:))
    call self%compute_altitude(err)
    if (allocated(err)) return
    call self%interpolate_particles(self%P,err)
    if (allocated(err)) return
    do i=1,self%nz
      density=self%P(i)/(k_boltz*self%T(i))
      self%densities(i,:)=self%f_i(i,:)*density
      cap(i+1)=col%cp(i+1)*density*self%dz(i)*1.e4_dp/N_avo
    enddo
    cap(1)=cap(2)
    if (minval(cap)<=0.or..not.all(ieee_is_finite(cap))) then
      err='Nonpositive or invalid RCE heat capacity'
      return
    endif
    if (associated(self%albedo_fcn)) self%rad%surface_albedo=self%albedo_fcn(self%T_surf)
    call self%radiative_fluxes(compute_solar=.true.,compute_opacity=.true.,trial=.true.,flux=flux,err=err)
    if (allocated(err)) return
    flux=(flux+self%surface_heat_flow)*1.e-3_dp
    if (.not.all(ieee_is_finite(flux))) err='Nonfinite RCE flux'
  end subroutine

  subroutine publish(self,s,err)
    class(AdiabatClimate), intent(inout) :: self
    type(RCEStepper), intent(inout) :: s
    character(:), allocatable, intent(out) :: err
    real(dp) :: molality(self%sp%ng),grav,power
    integer :: j,n

    n=self%nz+1
    call AdiabatClimate_set_convecting_zones(self,s%y(2:)==0,err)
    if (allocated(err)) return
    call self%rad%publish_radiation()
    ! Snapshot the accepted optical state before any Jacobian probes.
    call thermal_response(self%rad,s%current%t,s%thermal,err)
    if (allocated(err)) return
    self%rce_result%thermal_responses=self%rce_result%thermal_responses+1
    self%sp_custom=.false.
    self%super_saturated=.false.
    associate(p=>s%current%p,t=>s%current%t)
      self%lapse_rate=log(t(2:)/t(:n-1))/log(p(2:)/p(:n-1))
      self%lapse_rate_intended=log((t(2:)-s%y(2:))/t(:n-1))/log(p(2:)/p(:n-1))
    end associate
    grav=gravity(self%planet_radius,self%planet_mass,0._dp)
    self%N_ocean=0
    do j=1,self%sp%ng
      self%N_atmos(j)=sum(self%densities(:,j)*self%dz)/N_avo
      self%N_surface(j)=s%current%condensed(j)/(self%sp%g(j)%mass*grav)
      if (associated(self%ocean_fcns(j)%fcn)) then
        call self%ocean_fcns(j)%fcn(self%T_surf,self%sp%ng,self%f_i_surf*self%P_surf/1.e6_dp,molality,self%ocean_args_p)
        self%N_ocean(:,j)=molality*self%N_surface(j)*self%sp%g(j)%mass/1.e3_dp
        self%N_ocean(j,j)=0
      endif
    enddo
    ! Use the accepted stellar fluxes, including reflection and the
    ! actual illumination geometry. The gross streams set the scale of
    ! subtraction noise in net fluxes, including deep in the column.
    associate(sw=>self%rad%wrk_sol,lw=>self%rad%wrk_ir)
      power=abs(sw%fdn_n(n)-sw%fup_n(n)+self%surface_heat_flow)*1.e-3_dp
      s%gross=(sw%fdn_n+sw%fup_n+lw%fdn_n+lw%fup_n)*1.e-3_dp
    end associate
    associate(r=>self%rce_result)
      r%temperature_gap=s%y(2:)
      r%top_imbalance=s%flux(n)
      r%flux_error=flux_error(s%y,s%flux)
      r%flux_tolerance=max(s%options%flux_atol,s%options%flux_rtol*power)
      call thermal_balance(s%y,s%flux,s%gross,s%thermal,r%thermal_error,r%thermal_block)
      r%converged=r%flux_error<=r%flux_tolerance.and. &
                  (s%options%thermal_atol==0.or.r%thermal_error<=s%options%thermal_atol)
      r%status='running'
      if (r%steps>=s%options%max_steps) r%status='max_steps'
      if (r%converged) then
        r%status='converged'
        r%convective_flux=merge(max(s%flux(:n-1),0._dp),0._dp,r%temperature_gap==0)
      endif
    end associate
  end subroutine
end submodule
