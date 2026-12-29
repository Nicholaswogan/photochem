submodule(clima_adiabat) clima_adiabat_stepper
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: k_boltz, N_avo
  use clima_eqns, only: heat_capacity_eval, gravity
  use clima_radiation, only: net_flux
  use clima_rce_profile, only: RCEColumn, reconstruct
  use clima_rce_solver, only: advance, flux_error
  implicit none
contains

  module procedure stepper_active
    stepper_active=allocated(self%stepper)
  end procedure

  module procedure destroy_stepper
    if (allocated(self%stepper)) deallocate(self%stepper)
  end procedure

  module procedure solve_rce
    call self%initialize_stepper(P_i_surf,T_surf_guess,T_guess,options,err)
    if (allocated(err)) return
    do while (self%rce_result%status=='running')
      call self%step(err)
      if (allocated(err)) exit
    enddo
    call self%destroy_stepper()
  end procedure

  module procedure initialize_stepper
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
    if (.not.all(ieee_is_finite(P_i_surf)).or.any(P_i_surf<0).or. &
        .not.ieee_is_finite(self%P_top).or.self%P_top<=0.or. &
        .not.all(ieee_is_finite(self%RH)).or.any(self%RH<0).or.any(self%RH>1)) then
      err='RCE requires nonnegative pressure budgets, positive P_top and RH in [0,1]'
      return
    endif
    if (.not.all(ieee_is_finite(T_guess)).or.any(T_guess<=0).or..not.ieee_is_finite(T_surf_guess)) then
      err='RCE requires finite positive temperatures'
      return
    endif
    allocate(s)
    if (present(options)) s%options=options
    associate(o=>s%options)
      if (.not.all(ieee_is_finite([o%dt_growth,o%dt_reduction,o%max_temperature_change,o%max_temperature_error])).or. &
          o%dt_growth<1.or.o%dt_reduction<=0.or.o%dt_reduction>=1.or. &
          o%max_temperature_change<=0.or.o%max_temperature_error<=0) then
        err='RCE requires dt_growth >= 1, 0 < dt_reduction < 1 and positive finite temperature limits'
        return
      endif
      if (.not.all(ieee_is_finite([o%flux_atol,o%dt_initial,o%jacobian_eps,o%max_dlnp])).or. &
          o%max_steps<1.or.o%flux_atol<=0.or.o%dt_initial<=0.or.o%jacobian_eps<=0.or. &
          o%max_dlnp<1.e-5_dp.or.o%max_dlnp>0.1_dp) then
        err='Invalid RCE options. Use positive values and max_dlnp in [1e-5, 0.1]'
        return
      endif
    end associate
    s%dt=s%options%dt_initial
    s%budget=P_i_surf
    s%y=[T_surf_guess,T_guess]
    allocate(s%flux(n),s%capacity(n),s%jac(n,n),s%tangent(n,n),s%mass(n,n))
    call reconstruct(self%sp,self%RH,s%budget,self%P_top,s%options%max_dlnp,s%y,s%current,.true.,good)
    if (.not.good) then
      err='Cannot construct initial RCE column. Check surface pressure, thermodynamics and 80-1800 K range.'
      return
    endif
    self%rce_result=RCEResult(radiation_calls=1)
    call evaluate(self,s%current,s%flux,s%capacity,err)
    if (allocated(err)) return
    call publish(self,s,err)
    if (allocated(err)) return
    call move_alloc(s,self%stepper)
  end procedure

  module procedure step
    type(RCEStepper), allocatable :: s
    character(:), allocatable :: restore_error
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
    call advance(s,self%rce_result,decode,radiation,err)
    if (allocated(err).or.self%rce_result%status=='stalled') then
      ! A derivative evaluation may have changed the radiation workspace.
      if (allocated(err)) self%rce_result%status='error'
      self%rce_result%radiation_calls=self%rce_result%radiation_calls+1
      call evaluate(self,s%current,s%flux,s%capacity,restore_error)
      if (allocated(restore_error)) err='Failed to restore accepted atmosphere: '//restore_error
    else
      call publish(self,s,err)
    endif
    call move_alloc(s,self%stepper)
  contains
    subroutine decode(y,col,good)
      real(dp), intent(inout) :: y(:)
      type(RCEColumn), intent(inout) :: col
      logical, intent(out) :: good
      call reconstruct(self%sp,self%RH,s%budget,self%P_top,s%options%max_dlnp,y,col,.false.,good)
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
    integer :: i,j,stride
    real(dp) :: cp,tau,k,f
    logical :: found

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
    cap=0
    do i=1,self%nz
      self%densities(i,:)=self%f_i(i,:)*self%P(i)/(k_boltz*self%T(i))
      do j=1,self%sp%ng
        if (self%f_i(i,j)==0) cycle
        call heat_capacity_eval(self%sp%g(j)%thermo,self%T(i),found,cp)
        if (.not.found) then
          err='Heat capacity unavailable for '//trim(self%species_names(j))
          return
        endif
        cap(i+1)=cap(i+1)+cp*self%densities(i,j)
      enddo
      cap(i+1)=cap(i+1)*self%dz(i)*1.e4_dp/N_avo
    enddo
    cap(1)=cap(2)
    if (minval(cap)<=0.or..not.all(ieee_is_finite(cap))) then
      err='Nonpositive or invalid RCE heat capacity'
      return
    endif
    if (associated(self%albedo_fcn)) self%rad%surface_albedo=self%albedo_fcn(self%T_surf)
    call self%copy_atm_to_radiative_grid()
    stride=merge(2,1,self%double_radiative_grid)
    if (allocated(self%rad%adding)) then
      ! Keep trial spectra private until the new column is accepted.
      call self%rad%stage_radiation(self%T_surf,self%T_r,self%P_r/1.e6_dp,self%densities_r,self%dz_r, &
        self%pdensities_r,self%pradii_r,self%scale_height_r,.true.,.true.,err)
      if (allocated(err)) return
      associate(a=>self%rad%adding)
        if (self%tidally_locked_dayside) then
          call self%redistribution_from_fluxes(a%ir,a%solar,tau,k,f,err)
          if (allocated(err)) return
          a%enhancement=4*f
        endif
        call net_flux(a%ir,a%solar,a%enhancement,a%flux)
        flux=(a%flux(1:stride*self%nz+1:stride)+self%surface_heat_flow)*1.e-3_dp
      end associate
    else
      call self%rad%radiate(self%T_surf,self%T_r,self%P_r/1.e6_dp,self%densities_r,self%dz_r, &
        self%pdensities_r,self%pradii_r,compute_solar=.true.,compute_opacity=.true., &
        scale_height=self%scale_height_r,err=err)
      if (allocated(err)) return
      if (self%tidally_locked_dayside) then
        call self%heat_redistribution_parameters(tau,k,f,err)
        if (allocated(err)) return
        call self%rad%apply_radiation_enhancement(4*f)
      endif
      flux=(self%rad%f_total(1:stride*self%nz+1:stride)+self%surface_heat_flow)*1.e-3_dp
    endif
    if (.not.all(ieee_is_finite(flux))) err='Nonfinite RCE flux'
  end subroutine

  subroutine publish(self,s,err)
    class(AdiabatClimate), intent(inout) :: self
    type(RCEStepper), intent(in) :: s
    character(:), allocatable, intent(out) :: err
    real(dp) :: molality(self%sp%ng),grav
    integer :: j,n

    n=self%nz+1
    call AdiabatClimate_set_convecting_zones(self,s%y(2:)==0,err)
    if (allocated(err)) return
    call self%rad%publish_radiation()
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
    associate(r=>self%rce_result)
      r%temperature_gap=s%y(2:)
      r%top_imbalance=s%flux(n)
      r%flux_error=flux_error(s%y,s%flux)
      r%converged=r%flux_error<=s%options%flux_atol
      r%status='running'
      if (r%steps>=s%options%max_steps) r%status='max_steps'
      if (r%converged) then
        r%status='converged'
        r%convective_flux=merge(max(s%flux(:n-1),0._dp),0._dp,r%temperature_gap==0)
      endif
    end associate
  end subroutine
end submodule
