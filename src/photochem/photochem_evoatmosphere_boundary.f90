submodule(photochem_evoatmosphere) photochem_evoatmosphere_boundary
  implicit none

contains

  module subroutine get_reaction_rate(self, reaction_index, rate, err)
    class(EvoAtmosphere), intent(in) :: self
    integer, intent(in) :: reaction_index
    class(BaseRate), allocatable, intent(out) :: rate
    character(:), allocatable, intent(out) :: err

    call validate_rate_index(self, reaction_index, err)
    if (allocated(err)) return
    allocate(rate, source=self%dat%rx(reaction_index)%rp)
  end subroutine

  module subroutine update_reaction_rate(self, reaction_index, rate, err)
    use, intrinsic :: iso_c_binding, only: c_associated
    use photochem_data, only: ElementaryRate, ThreeBodyRate, FalloffRate
    class(EvoAtmosphere), intent(inout) :: self
    integer, intent(in) :: reaction_index
    class(BaseRate), intent(in) :: rate
    character(:), allocatable, intent(out) :: err

    integer :: rate_kind

    call validate_rate_index(self, reaction_index, err)
    if (allocated(err)) return
    if (c_associated(self%wrk%sun%cvode_mem)) then
      err = 'Call destroy_stepper before updating a reaction rate.'
      return
    endif

    associate (current => self%dat%rx(reaction_index)%rp)
      if (.not. same_type_as(current, rate)) then
        err = 'Cannot change the reaction rate type.'
        return
      endif
      rate_kind = current%rxtype
      select type (rate)
      type is (ElementaryRate)
        call validate_arrhenius(rate%A, rate%b, rate%Ea, err)
        if (allocated(err)) return
      type is (ThreeBodyRate)
        call validate_arrhenius(rate%A, rate%b, rate%Ea, err)
        if (allocated(err)) return
        select type (current)
        type is (ThreeBodyRate)
          call validate_efficiencies(current%eff, rate%eff, err)
          if (allocated(err)) return
        end select
      type is (FalloffRate)
        select type (current)
        type is (FalloffRate)
          call validate_falloff(current, rate, err)
          if (allocated(err)) return
        end select
      end select
    end associate

    self%dat%rx(reaction_index)%rp = rate
    self%dat%rx(reaction_index)%rp%rxtype = rate_kind
  end subroutine

  subroutine validate_rate_index(self, reaction_index, err)
    use photochem_enum, only: ElementaryRateType, ThreeBodyRateType, FalloffRateType
    class(EvoAtmosphere), intent(in) :: self
    integer, intent(in) :: reaction_index
    character(:), allocatable, intent(out) :: err

    if (.not. allocated(self%wrk)) then
      err = 'Configure the model before accessing reaction rates.'
      return
    endif
    if (reaction_index < 1 .or. reaction_index > self%dat%nrT) then
      err = 'Reaction index is out of range.'
      return
    endif
    select case (self%dat%rx(reaction_index)%rp%rxtype)
    case (ElementaryRateType, ThreeBodyRateType, FalloffRateType)
    case default
      err = 'This reaction rate type does not support parameter editing.'
    end select
  end subroutine

  subroutine validate_arrhenius(A, b, Ea, err)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(dp), intent(in) :: A, b, Ea
    character(:), allocatable, intent(out) :: err

    if (.not. all(ieee_is_finite([A, b, Ea]))) then
      err = 'Rate parameters must be finite.'
    elseif (A <= 0.0_dp) then
      err = 'Pre-exponential factors must be positive.'
    endif
  end subroutine

  subroutine validate_efficiencies(current, updated, err)
    use photochem_data, only: Efficiencies
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(Efficiencies), intent(in) :: current, updated
    character(:), allocatable, intent(out) :: err
    integer :: n

    n = current%n_eff
    if (updated%n_eff /= n) then
      err = 'Cannot change the collider species list.'
      return
    endif
    if (.not. ieee_is_finite(updated%def_eff)) then
      err = 'Collider efficiencies must be finite.'
      return
    endif
    if (updated%def_eff < 0.0_dp) then
      err = 'Collider efficiencies must be nonnegative.'
      return
    endif
    if (n == 0) return

    if (.not. allocated(updated%eff_sp_inds) .or. .not. allocated(updated%efficiencies)) then
      err = 'Supply the existing collider species and their efficiencies.'
      return
    endif
    if (size(updated%eff_sp_inds) /= n .or. size(updated%efficiencies) /= n) then
      err = 'Cannot change the collider species list.'
      return
    endif
    if (any(updated%eff_sp_inds /= current%eff_sp_inds)) then
      err = 'Cannot change the collider species list.'
      return
    endif
    if (.not. all(ieee_is_finite(updated%efficiencies))) then
      err = 'Collider efficiencies must be finite.'
    elseif (any(updated%efficiencies < 0.0_dp)) then
      err = 'Collider efficiencies must be nonnegative.'
    endif
  end subroutine

  subroutine validate_falloff(current, updated, err)
    use photochem_data, only: FalloffRate
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(FalloffRate), intent(in) :: current, updated
    character(:), allocatable, intent(out) :: err

    if (updated%falloff_type /= current%falloff_type) then
      err = 'Cannot change the falloff type.'
      return
    endif
    if ((allocated(updated%A_T) .neqv. allocated(current%A_T)) .or. &
        (allocated(updated%T1) .neqv. allocated(current%T1)) .or. &
        (allocated(updated%T2) .neqv. allocated(current%T2)) .or. &
        (allocated(updated%T3) .neqv. allocated(current%T3))) then
      err = 'Cannot change which Troe parameters are present.'
      return
    endif
    if (allocated(updated%A_T)) then
      if (.not. all(ieee_is_finite([updated%A_T, updated%T1, updated%T3]))) then
        err = 'Troe parameters must be finite.'
        return
      endif
      if (updated%T1 == 0.0_dp .or. updated%T3 == 0.0_dp) then
        err = 'Troe parameters T1 and T3 must be nonzero.'
        return
      endif
    endif
    if (allocated(updated%T2)) then
      if (.not. ieee_is_finite(updated%T2)) then
        err = 'Troe parameters must be finite.'
        return
      endif
    endif
    call validate_arrhenius(updated%A0, updated%b0, updated%Ea0, err)
    if (allocated(err)) return
    call validate_arrhenius(updated%Ainf, updated%binf, updated%Eainf, err)
    if (allocated(err)) return
    call validate_efficiencies(current%eff, updated%eff, err)
  end subroutine

  module subroutine set_reaction_rate_multiplier(self, reaction, multiplier, err)
    use, intrinsic :: iso_c_binding, only: c_associated
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use photochem_enum, only: PhotolysisRateType

    class(EvoAtmosphere), intent(inout) :: self
    integer, intent(in) :: reaction
    real(dp), intent(in) :: multiplier
    character(:), allocatable, intent(out) :: err

    if (.not. allocated(self%wrk)) then
      err = 'Configure the model before setting a reaction rate multiplier.'
      return
    endif
    if (c_associated(self%wrk%sun%cvode_mem)) then
      err = 'Call destroy_stepper before setting a reaction rate multiplier.'
      return
    endif
    if (reaction < 1 .or. reaction > self%dat%nrT) then
      err = 'Reaction index is out of range.'
      return
    endif
    if (reaction > self%dat%nrF .or. self%dat%rx(reaction)%rp%rxtype == PhotolysisRateType) then
      err = 'Reaction rate multipliers can only be set for forward non-photolysis reactions.'
      return
    endif
    if (.not. ieee_is_finite(multiplier)) then
      err = 'Reaction rate multiplier must be positive and finite.'
      return
    endif
    if (multiplier <= 0.0_dp) then
      err = 'Reaction rate multiplier must be positive and finite.'
      return
    endif

    self%var%reaction_rate_multiplier(reaction) = multiplier
  end subroutine

  module subroutine gas_fluxes(self, surf_fluxes, top_fluxes, err)
    class(EvoAtmosphere), target, intent(inout) :: self
    real(dp), intent(out) :: surf_fluxes(:)
    real(dp), intent(out) :: top_fluxes(:)
    character(:), allocatable, intent(out) :: err

    real(dp) :: rhs(self%var%neqs)
    real(dp) :: diffusive_production
    real(dp) :: chemical_production
    type(PhotochemData), pointer :: dat
    type(PhotochemVars), pointer :: var
    type(PhotochemWrk), pointer :: wrk

    integer :: i

    call self%require_atmosphere_initialized('gas_fluxes', err)
    if (allocated(err)) return

    dat => self%dat
    var => self%var
    wrk => self%wrk

    if (size(surf_fluxes) /= dat%nq .or. size(top_fluxes) /= dat%nq) then
      err = "Input fluxes to gas_fluxes has the wrong dimensions"
      return
    endif

    call self%chemistry_right_hand_side(wrk%usol, rhs, err)
    if (allocated(err)) return

    ! surface flux is molecules required to sustain the lower boundary
    ! chemical production + diffusion production = total change in lower cell
    do i = 1,dat%nq
      diffusive_production = (wrk%DU(i,1)*wrk%usol(i,2) + wrk%ADU(i,1)*wrk%usol(i,2) &
                            + wrk%DD(i,1)*wrk%usol(i,1) + wrk%ADD(i,1)*wrk%usol(i,1)) &
                              *var%dz(1)
      chemical_production = rhs(i)*var%dz(1)
      surf_fluxes(i) = -(diffusive_production + chemical_production)
    enddo

    ! fluxes going into or out of the top of the atmosphere.
    do i = 1,dat%nq
      diffusive_production = &
         (wrk%DD(i,var%nz)*wrk%usol(i,var%nz) + wrk%ADD(i,var%nz)*wrk%usol(i,var%nz) &
        + wrk%DL(i,var%nz)*wrk%usol(i,var%nz-1) + wrk%ADL(i,var%nz)*wrk%usol(i,var%nz-1)) &
          *var%dz(var%nz)

      chemical_production = rhs(i + (var%nz-1)*dat%nq)*var%dz(var%nz)
      top_fluxes(i) = diffusive_production + chemical_production
    enddo

  end subroutine

  module subroutine set_lower_bc(self, species, bc_type, vdep, den, press, flux, height, err)
    use photochem_enum, only: MosesBC, VelocityBC, DensityBC, PressureBC, FluxBC, VelocityDistributedFluxBC
    class(EvoAtmosphere), intent(inout) :: self
    character(len=*), intent(in) :: species
    character(len=*), intent(in) :: bc_type
    real(dp), optional, intent(in) :: vdep
    real(dp), optional, intent(in) :: den
    real(dp), optional, intent(in) :: press
    real(dp), optional, intent(in) :: flux
    real(dp), optional, intent(in) :: height
    character(:), allocatable, intent(out) :: err

    integer :: ind

    ind = findloc(self%dat%species_names(1:self%dat%nq), trim(species), 1)
    if (ind == 0) then
      err = "Cannot change boundary condition of '"//trim(species)// &
            "' because it is not in the list of species"
      return
    endif
    if (self%dat%there_are_particles) then
      if (ind <= self%dat%np .and. bc_type /= 'vdep') then
        err = 'Particles must have a deposition velocity lower boundary condition.'
        return
      endif
    endif

    if (bc_type == 'vdep') then
      if (.not. present(vdep)) then
        err = "To change boundary condition to deposition"// &
              " velocity must supply the 'vdep' argument"
        return
      endif
      self%var%lowerboundcond(ind) = VelocityBC
      self%var%lower_vdep(ind) = vdep

    elseif (bc_type == 'den') then
      if (.not. present(den)) then
        err = "To change boundary condition to fixed density"// &
              " you must supply the 'den' argument"
        return
      endif
      self%var%lowerboundcond(ind) = DensityBC
      self%var%lower_fix_den(ind) = den

    elseif (bc_type == 'press') then
      if (.not. present(press)) then
        err = "To change boundary condition to fixed pressure"// &
              " you must supply the 'press' argument"
        return
      endif
      self%var%lowerboundcond(ind) = PressureBC
      self%var%lower_fix_press(ind) = press

    elseif (bc_type == 'flux') then
      if (.not. present(flux)) then
        err = "To change boundary condition to a surface flux"// &
              " must supply the 'flux' argument"
        return
      endif
      self%var%lowerboundcond(ind) = FluxBC
      self%var%lower_flux(ind) = flux

    elseif (bc_type == 'vdep + dist flux') then
      if (.not.present(vdep) .or. .not.present(flux) .or. .not.present(height)) then
        err = "To change boundary condition to deposition velocity with"// &
              " a distributed flux, must supply the 'vdep', 'flux', and 'height' arguments"
        return
      endif
      self%var%lowerboundcond(ind) = VelocityDistributedFluxBC
      self%var%lower_vdep(ind) = vdep
      self%var%lower_flux(ind) = flux
      self%var%lower_dist_height(ind) = height

    elseif (bc_type == 'Moses') then
      self%var%lowerboundcond(ind) = MosesBC
    else
      err = "Boundary condition type '"//trim(bc_type)//"' is not a valid"// &
            " boundary condition type"
      return
    endif

  end subroutine

  module subroutine set_upper_bc(self, species, bc_type, veff, flux, err)
    use photochem_enum, only: VelocityBC, FluxBC
    use photochem_enum, only: DiffusionLimHydrogenEscape
    class(EvoAtmosphere), intent(inout) :: self
    character(len=*), intent(in) :: species
    character(len=*), intent(in) :: bc_type
    real(dp), optional, intent(in) :: veff
    real(dp), optional, intent(in) :: flux
    character(:), allocatable, intent(out) :: err

    integer :: ind(1)

    ind = findloc(self%dat%species_names(1:self%dat%nq), trim(species))
    if (ind(1) == 0) then
      err = "Cannot change boundary condition of '"//trim(species)// &
            "' because it is not in the list of species"
      return
    endif

    if (self%dat%H_escape_type == DiffusionLimHydrogenEscape) then
      if (species == "H2") then
        err = "You cannot change the boundary condition for H2 because"// &
              " diffusion limited H2 escape is on."
        return
      endif
      if (species == "H") then
        err = "You cannot change the boundary condition for H because"// &
              " diffusion limited H escape is on."
        return
      endif
    endif

    if (bc_type == 'veff') then
      if (.not. present(veff)) then
        err = "To change boundary condition to effusion"// &
              " velocity must supply the 'veff' argument"
        return
      endif
      self%var%upperboundcond(ind(1)) = VelocityBC
      self%var%upper_veff(ind(1)) = veff

    elseif (bc_type == 'flux') then
      if (.not. present(flux)) then
        err = "To change boundary condition to a flux"// &
              " must supply the 'flux' argument"
        return
      endif
      self%var%upperboundcond(ind(1)) = FluxBC
      self%var%upper_flux(ind(1)) = flux

    else
      err = "Boundary condition type '"//trim(bc_type)//"' is not a valid"// &
            " upper boundary condition type"
      return
    endif

  end subroutine

  module subroutine set_rate_fcn(self, species, fcn, err)
    use photochem_vars, only: time_dependent_rate_fcn
    class(EvoAtmosphere), target, intent(inout) :: self
    character(*), intent(in) :: species
    procedure(time_dependent_rate_fcn), pointer :: fcn
    character(:), allocatable, intent(inout) :: err

    integer :: ind

    ind = findloc(self%dat%species_names(1:self%dat%nq), species, 1)
    if (ind == 0) then
      err = 'Species "'//species//'" is not in the list of species, '// &
            'or is a short-lived species.'
      return
    endif

    self%var%rate_fcns(ind)%fcn => fcn

  end subroutine

end submodule
