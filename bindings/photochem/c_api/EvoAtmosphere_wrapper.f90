  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!! allocator and destroyer !!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  function allocate_evoatmosphere() result(ptr) bind(c)
    type(c_ptr) :: ptr
    type(EvoAtmosphere), pointer :: pc
    allocate(pc)
    ptr = c_loc(pc)
  end function
  
  subroutine deallocate_evoatmosphere(ptr) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    type(EvoAtmosphere), pointer :: pc
    character(:), allocatable :: err_f
    
    call c_f_pointer(ptr, pc)
    deallocate(pc)
  end subroutine
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!! subroutine wrappers  !!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine evoatmosphere_model_state_wrapper(ptr, state_ptr, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr, state_ptr
    character(c_char), intent(out) :: err(err_len+1)
    type(EvoAtmosphere), pointer :: pc
    type(EvoAtmosphereState), pointer :: state
    type(EvoAtmosphereState) :: candidate
    character(:), allocatable :: err_f

    call c_f_pointer(ptr, pc)
    call c_f_pointer(state_ptr, state)
    candidate = pc%model_state(err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    else
      state = candidate
    endif
  end subroutine

  subroutine evoatmosphere_initialize_from_state_wrapper(ptr, state_ptr, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr, state_ptr
    character(c_char), intent(out) :: err(err_len+1)
    type(EvoAtmosphere), pointer :: pc
    type(EvoAtmosphereState), pointer :: state
    character(:), allocatable :: err_f

    call c_f_pointer(ptr, pc)
    call c_f_pointer(state_ptr, state)
    call pc%initialize_from_state(state, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine
  
  subroutine evoatmosphere_create_wrapper(ptr, mechanism_file, &
                                        settings_file, flux_file, &
                                        atmosphere_txt, atmosphere_txt_present, &
                                        data_dir, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: mechanism_file(*)
    character(kind=c_char), intent(in) :: settings_file(*)
    character(kind=c_char), intent(in) :: flux_file(*)
    character(kind=c_char), intent(in) :: atmosphere_txt(*)
    logical(c_bool), intent(in) :: atmosphere_txt_present
    character(kind=c_char), intent(in) :: data_dir(*)
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(len=:), allocatable :: mechanism_file_f
    character(len=:), allocatable :: settings_file_f
    character(len=:), allocatable :: flux_file_f
    character(len=:), allocatable :: atmosphere_txt_f
    character(len=:), allocatable :: data_dir_f
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    allocate(character(len=len_cstring(mechanism_file))::mechanism_file_f)
    allocate(character(len=len_cstring(settings_file))::settings_file_f)
    allocate(character(len=len_cstring(flux_file))::flux_file_f)
    allocate(character(len=len_cstring(data_dir))::data_dir_f)
    
    call copy_string_ctof(mechanism_file, mechanism_file_f)
    call copy_string_ctof(settings_file, settings_file_f)
    call copy_string_ctof(flux_file, flux_file_f)
    call copy_string_ctof(data_dir, data_dir_f)

    if (atmosphere_txt_present) then
      allocate(character(len=len_cstring(atmosphere_txt))::atmosphere_txt_f)
      call copy_string_ctof(atmosphere_txt, atmosphere_txt_f)
      pc = EvoAtmosphere(mechanism_file_f, settings_file_f, flux_file_f, &
                         atmosphere_txt_f, data_dir_f, err_f)
    else
      pc = EvoAtmosphere(mechanism_file_f, settings_file_f, flux_file_f, &
                         data_dir_f, err_f)
    endif
    
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_atmosphere_initialized_get(ptr, val) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    logical(c_bool), intent(out) :: val
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    val = pc%atmosphere_initialized
  end subroutine

  subroutine evoatmosphere_initialize_atmosphere_z_wrapper(ptr, nprofile, z, &
                                                            temperature, edd, &
                                                            surface_pressure, &
                                                            nq, mix, mix_present, np, &
                                                            particle_radius, &
                                                            err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nprofile, nq, np
    real(c_double), intent(in) :: z(nprofile), temperature(nprofile), edd(nprofile)
    real(c_double), intent(in) :: surface_pressure
    real(c_double), intent(in) :: mix(nq,nprofile), particle_radius(np,nprofile)
    logical(c_bool), intent(in) :: mix_present
    character(kind=c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    if (mix_present) then
      call pc%initialize_atmosphere_z(z, temperature, edd, surface_pressure, &
                                      mix, particle_radius, err_f)
    else
      call pc%initialize_atmosphere_z(z, temperature, edd, surface_pressure, &
                                      particle_radius=particle_radius, err=err_f)
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_initialize_atmosphere_p_wrapper(ptr, nprofile, &
                                                            pressure, &
                                                            temperature, edd, &
                                                            nq, mix, mix_present, np, &
                                                            particle_radius, &
                                                            persistent, trop_p, &
                                                            mode, hydro_pressure, &
                                                            maintain_toa_pressure, &
                                                            target_pressure, &
                                                            err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nprofile, nq, np, mode
    real(c_double), intent(in) :: pressure(nprofile), temperature(nprofile)
    real(c_double), intent(in) :: edd(nprofile)
    real(c_double), intent(in) :: mix(nq,nprofile), particle_radius(np,nprofile)
    logical(c_bool), intent(in) :: mix_present
    logical(c_bool), intent(in) :: persistent, hydro_pressure
    logical(c_bool), intent(in) :: maintain_toa_pressure
    real(c_double), intent(in) :: trop_p, target_pressure
    character(kind=c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    logical :: persistent_f, maintain_toa_pressure_f, hydro_pressure_f

    call c_f_pointer(ptr, pc)
    persistent_f = persistent
    hydro_pressure_f = hydro_pressure
    maintain_toa_pressure_f = maintain_toa_pressure
    if (mix_present) then
      call initialize_with_options(mix)
    else
      call initialize_with_options()
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif

  contains

    subroutine initialize_with_options(mix_f)
      real(c_double), optional, intent(in) :: mix_f(nq,nprofile)

      call pc%initialize_atmosphere_p(pressure, temperature, edd, mix_f, &
                                      particle_radius, persistent=persistent_f, &
                                      trop_p=trop_p, mode=mode, &
                                      hydro_pressure=hydro_pressure_f, &
                                      maintain_toa_pressure=maintain_toa_pressure_f, &
                                      target_pressure=target_pressure, err=err_f)
    end subroutine

  end subroutine

  subroutine evoatmosphere_dat_get(ptr, ptr1) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    type(c_ptr), intent(out) :: ptr1
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    ptr1 = c_loc(pc%dat)
  end subroutine

  subroutine evoatmosphere_var_get(ptr, ptr1) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    type(c_ptr), intent(out) :: ptr1
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    ptr1 = c_loc(pc%var)
  end subroutine

  subroutine evoatmosphere_wrk_get(ptr, ptr1) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    type(c_ptr), intent(out) :: ptr1
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    ptr1 = c_loc(pc%wrk)
  end subroutine

  subroutine evoatmosphere_prep_atmosphere_wrapper(ptr, nq, nz, usol, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nq, nz
    real(c_double), intent(in) :: usol(nq, nz)
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    call pc%prep_atmosphere(usol, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_right_hand_side_wrapper(ptr, neqs, tn, usol, rhs, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: neqs
    real(c_double), intent(in) :: tn, usol(neqs)
    real(c_double), intent(out) :: rhs(neqs)
    character(c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    call pc%right_hand_side(neqs, tn, usol, rhs, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine

  subroutine evoatmosphere_jacobian_wrapper(ptr, lda_neqs, neqs, tn, usol, jac, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: lda_neqs, neqs
    real(c_double), intent(in) :: tn, usol(neqs)
    real(c_double), intent(out) :: jac(lda_neqs)
    character(c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    call pc%jacobian(lda_neqs, neqs, tn, usol, jac, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine

  subroutine evoatmosphere_get_reaction_rate_wrapper(ptr, reaction, capacity, kind, falloff, &
                                                      params, n, ids, efficiencies, err) bind(c)
    use photochem_data, only: BaseRate, ElementaryRate, ThreeBodyRate, FalloffRate, ColliderEfficiencies => Efficiencies
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: reaction, capacity
    integer(c_int), intent(out) :: kind, falloff, n, ids(capacity)
    real(c_double), intent(out) :: params(11), efficiencies(capacity)
    character(c_char), intent(out) :: err(err_len+1)
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    class(BaseRate), allocatable, target :: rate
    type(ColliderEfficiencies), pointer :: colliders

    call c_f_pointer(ptr, pc)
    err(1) = c_null_char
    call pc%get_reaction_rate(reaction, rate, err_f)
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
      return
    endif

    kind = rate%rxtype
    falloff = 0
    params = 0.0_c_double
    n = 0
    nullify(colliders)
    select type (rate)
    type is (ElementaryRate)
      params(:3) = [rate%A, rate%b, rate%Ea]
    type is (ThreeBodyRate)
      params(:3) = [rate%A, rate%b, rate%Ea]
      colliders => rate%eff
    type is (FalloffRate)
      falloff = rate%falloff_type
      params(:6) = [rate%A0, rate%b0, rate%Ea0, rate%Ainf, rate%binf, rate%Eainf]
      if (allocated(rate%A_T)) params(7) = rate%A_T
      if (allocated(rate%T1)) params(8) = rate%T1
      if (allocated(rate%T2)) params(9) = rate%T2
      if (allocated(rate%T3)) params(10) = rate%T3
      colliders => rate%eff
    end select

    if (associated(colliders)) then
      n = colliders%n_eff
      if (n > capacity) then
        call copy_string_ftoc('Insufficient space for collider efficiencies.', err)
        return
      endif
      if (n > 0) then
        ids(:n) = colliders%eff_sp_inds
        efficiencies(:n) = colliders%efficiencies
      endif
      params(11) = colliders%def_eff
    endif
  end subroutine

  subroutine evoatmosphere_update_reaction_rate_wrapper(ptr, reaction, capacity, kind, falloff, &
                                                         params, supplied, n, ids, efficiencies, err) bind(c)
    use photochem_data, only: BaseRate, ElementaryRate, ThreeBodyRate, FalloffRate, ColliderEfficiencies => Efficiencies
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: reaction, capacity
    integer(c_int), intent(in) :: kind, falloff, n, ids(capacity)
    real(c_double), intent(in) :: params(11), efficiencies(capacity)
    logical(c_bool), intent(in) :: supplied(5) ! A_T, T1, T2, T3, default efficiency
    character(c_char), intent(out) :: err(err_len+1)
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    class(BaseRate), allocatable, target :: rate
    type(ColliderEfficiencies), pointer :: colliders
    integer :: i, source_index

    call c_f_pointer(ptr, pc)
    err(1) = c_null_char
    call pc%get_reaction_rate(reaction, rate, err_f)
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
      return
    endif

    if (kind /= rate%rxtype) then
      call copy_string_ftoc('Cannot change the reaction rate type.', err)
      return
    endif

    nullify(colliders)
    select type (rate)
    type is (ElementaryRate)
      rate%A = params(1)
      rate%b = params(2)
      rate%Ea = params(3)
    type is (ThreeBodyRate)
      rate%A = params(1)
      rate%b = params(2)
      rate%Ea = params(3)
      colliders => rate%eff
    type is (FalloffRate)
      if (falloff /= rate%falloff_type) then
        call copy_string_ftoc('Cannot change the falloff type.', err)
        return
      endif
      if (any(supplied(:4) .and. .not. &
              [allocated(rate%A_T), allocated(rate%T1), allocated(rate%T2), allocated(rate%T3)])) then
        call copy_string_ftoc('A supplied Troe parameter is unavailable for this falloff type.', err)
        return
      endif
      rate%A0 = params(1)
      rate%b0 = params(2)
      rate%Ea0 = params(3)
      rate%Ainf = params(4)
      rate%binf = params(5)
      rate%Eainf = params(6)
      if (supplied(1)) rate%A_T = params(7)
      if (supplied(2)) rate%T1 = params(8)
      if (supplied(3)) rate%T2 = params(9)
      if (supplied(4)) rate%T3 = params(10)
      colliders => rate%eff
    end select

    if (associated(colliders)) then
      if (supplied(5)) colliders%def_eff = params(11)
      ! A negative count indicates that the caller omitted collider efficiencies.
      if (n >= 0) then
        if (n /= colliders%n_eff .or. n > capacity) then
          call copy_string_ftoc('Cannot change the collider species list.', err)
          return
        endif
        do i = 1, n
          source_index = findloc(ids(:n), colliders%eff_sp_inds(i), dim=1)
          if (source_index == 0) then
            call copy_string_ftoc('Cannot change the collider species list.', err)
            return
          endif
          colliders%efficiencies(i) = efficiencies(source_index)
        enddo
      endif
    endif

    call pc%update_reaction_rate(reaction, rate, err_f)
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine

  subroutine evoatmosphere_set_reaction_rate_multiplier_wrapper(ptr, reaction, multiplier, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: reaction
    real(c_double), intent(in) :: multiplier
    character(c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    call pc%set_reaction_rate_multiplier(reaction, multiplier, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine

  subroutine evoatmosphere_out2atmosphere_txt_wrapper(ptr, filename, number_of_decimals, overwrite, clip, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: filename(*)
    integer(c_int), intent(in) :: number_of_decimals
    logical(c_bool), intent(in) :: overwrite, clip
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(len=:), allocatable :: filename_f
    logical :: overwrite_f, clip_f
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    allocate(character(len=len_cstring(filename))::filename_f)
    call copy_string_ctof(filename, filename_f)
    overwrite_f = overwrite
    clip_f = clip
    
    call pc%out2atmosphere_txt(filename_f, number_of_decimals, overwrite_f, clip_f, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
    
  end subroutine

  subroutine evoatmosphere_gas_fluxes_wrapper(ptr, nq, surf_fluxes, top_fluxes, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nq
    real(c_double), intent(out) :: surf_fluxes(nq)
    real(c_double), intent(out) :: top_fluxes(nq)
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    call pc%gas_fluxes(surf_fluxes,top_fluxes,err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_set_lower_bc_wrapper(ptr, species, bc_type, vdep, den, press, flux, height, missing, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: species(*)
    character(kind=c_char), intent(in) :: bc_type(*)
    real(c_double), intent(in) :: vdep
    real(c_double), intent(in) :: den
    real(c_double), intent(in) :: press
    real(c_double), intent(in) :: flux
    real(c_double), intent(in) :: height
    logical(c_bool), intent(in) :: missing
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(len=:), allocatable :: species_f
    character(len=:), allocatable :: bc_type_f
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    
    allocate(character(len=len_cstring(species))::species_f)
    allocate(character(len=len_cstring(bc_type))::bc_type_f)
    
    call copy_string_ctof(species, species_f)
    call copy_string_ctof(bc_type, bc_type_f)

    if (missing) then
      call pc%set_lower_bc(species_f, bc_type_f, err=err_f)
    else
      call pc%set_lower_bc(species_f, bc_type_f, vdep=vdep, den=den, press=press, flux=flux, height=height, err=err_f)
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine
  
  subroutine evoatmosphere_set_upper_bc_wrapper(ptr, species, bc_type, veff, flux, missing, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: species(*)
    character(kind=c_char), intent(in) :: bc_type(*)
    real(c_double), intent(in) :: veff
    real(c_double), intent(in) :: flux
    logical(c_bool), intent(in) :: missing
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(len=:), allocatable :: species_f
    character(len=:), allocatable :: bc_type_f
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    
    allocate(character(len=len_cstring(species))::species_f)
    allocate(character(len=len_cstring(bc_type))::bc_type_f)
    
    call copy_string_ctof(species, species_f)
    call copy_string_ctof(bc_type, bc_type_f)

    if (missing) then
      call pc%set_upper_bc(species_f, bc_type_f, err=err_f)
    else
      call pc%set_upper_bc(species_f, bc_type_f, veff=veff, flux=flux, err=err_f)
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_set_rate_fcn_wrapper(ptr, species_c, fcn_c, err) bind(c)
    use photochem_vars, only: time_dependent_rate_fcn
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: species_c(*)
    type(c_funptr), value, intent(in) :: fcn_c
    character(kind=c_char), intent(out) :: err(err_len+1)

    type(EvoAtmosphere), pointer :: pc
    procedure(time_dependent_rate_fcn), pointer :: fcn_f
    character(:), allocatable :: species_f
    character(:), allocatable :: err_f

    ! Cast the void pointer to wrapped object.
    call c_f_pointer(ptr, pc)

    ! Copy c string to f string.
    allocate(character(len=len_cstring(species_c))::species_f)
    call copy_string_ctof(species_c, species_f)

    ! Convert c function pointer to a fortran function pointer (unsafe).
    call c_f_procpointer(fcn_c, fcn_f)

    ! Call the function.
    call pc%set_rate_fcn(species_f, fcn_f, err_f)

    ! Set error, if there is one.
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif 
  end subroutine

  subroutine evoatmosphere_set_temperature_wrapper(ptr, nz, temperature, &
                                                trop_alt, trop_alt_present, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nz
    real(c_double), intent(in) :: temperature(nz)
    real(c_double), intent(in) :: trop_alt
    logical(c_bool), intent(in) :: trop_alt_present
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    if (trop_alt_present) then
      call pc%set_temperature(temperature, trop_alt, err_f)
    else
      call pc%set_temperature(temperature, err=err_f)
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
    
  end subroutine

  subroutine evoatmosphere_set_press_temp_edd_wrapper(ptr, P_dim1, P, T_dim1, T, edd_dim1, edd, &
                                                      trop_p, &
                                                      hydro_pressure, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: P_dim1
    real(c_double), intent(in) :: P(P_dim1)
    integer(c_int), intent(in) :: T_dim1
    real(c_double), intent(in) :: T(T_dim1)
    integer(c_int), intent(in) :: edd_dim1
    real(c_double), intent(in) :: edd(edd_dim1)
    real(c_double), intent(in) :: trop_p
    logical(c_bool), intent(in) :: hydro_pressure
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    logical :: hydro_pressure_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)

    hydro_pressure_f = hydro_pressure
    
    call pc%set_press_temp_edd(P, T, edd, trop_p=trop_p, &
                             hydro_pressure=hydro_pressure_f, err=err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
    
  end subroutine

  subroutine evoatmosphere_set_press_temp_edd_profile_wrapper(ptr, P_dim1, P, T_dim1, T, &
                                                      edd_dim1, edd, trop_p, mode, &
                                                      hydro_pressure, &
                                                      maintain_toa_pressure, &
                                                      target_pressure, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: P_dim1
    real(c_double), intent(in) :: P(P_dim1)
    integer(c_int), intent(in) :: T_dim1
    real(c_double), intent(in) :: T(T_dim1)
    integer(c_int), intent(in) :: edd_dim1
    real(c_double), intent(in) :: edd(edd_dim1)
    real(c_double), intent(in) :: trop_p
    logical(c_bool), intent(in) :: hydro_pressure
    logical(c_bool), intent(in) :: maintain_toa_pressure
    real(c_double), intent(in) :: target_pressure
    integer(c_int), intent(in) :: mode
    character(kind=c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    logical :: hydro_pressure_f, maintain_toa_pressure_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    hydro_pressure_f = hydro_pressure
    maintain_toa_pressure_f = maintain_toa_pressure
    call pc%set_press_temp_edd_profile(P, T, edd, trop_p=trop_p, mode=mode, &
                                     hydro_pressure=hydro_pressure_f, &
                                     maintain_toa_pressure=maintain_toa_pressure_f, &
                                     target_pressure=target_pressure, err=err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)

  end subroutine

  subroutine evoatmosphere_clear_press_temp_edd_profile_wrapper(ptr, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(out) :: err(err_len+1)

    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
    call pc%clear_press_temp_edd_profile(err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)

  end subroutine
  
  subroutine evoatmosphere_update_vertical_grid_wrapper(ptr, TOA_alt, TOA_alt_present, &
                                                     TOA_pressure, TOA_pressure_present, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    real(c_double), intent(in) :: TOA_alt
    logical(c_bool), intent(in) :: TOA_alt_present
    real(c_double), intent(in) :: TOA_pressure
    logical(c_bool), intent(in) :: TOA_pressure_present
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    if (TOA_alt_present .and. .not.TOA_pressure_present) then
      call pc%update_vertical_grid(TOA_alt=TOA_alt, err=err_f)
    elseif (.not.TOA_alt_present .and. TOA_pressure_present) then
      call pc%update_vertical_grid(TOA_pressure=TOA_pressure, err=err_f)
    elseif (TOA_alt_present .and. TOA_pressure_present) then
      call pc%update_vertical_grid(TOA_alt=TOA_alt, TOA_pressure=TOA_pressure, err=err_f)
    elseif (.not.TOA_alt_present .and. .not.TOA_pressure_present) then
      call pc%update_vertical_grid(err=err_f)
    endif

    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
    
  end subroutine

  subroutine evoatmosphere_evolve_wrapper(ptr, filename, tstart, nq, nz, usol, nt, t_eval, overwrite, restart_from_file, &
                                          success, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: filename(*)
    real(c_double), intent(inout) :: tstart
    integer(c_int), intent(in) :: nq, nz
    real(c_double), intent(inout) :: usol(nq, nz)
    integer(c_int), intent(in) :: nt
    real(c_double), intent(in) :: t_eval(nt)
    logical(c_bool), intent(in) :: overwrite
    logical(c_bool), intent(in) :: restart_from_file
    logical(c_bool), intent(out) :: success
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    logical :: overwrite_f, success_f, restart_from_file_f
    character(len=:), allocatable :: filename_f
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    
    call c_f_pointer(ptr, pc)
    
    allocate(character(len=len_cstring(filename))::filename_f)
    call copy_string_ctof(filename, filename_f)
    overwrite_f = overwrite
    restart_from_file_f = restart_from_file
    
    success_f = pc%evolve(filename_f, tstart, usol, t_eval, overwrite=overwrite_f, &
                          restart_from_file=restart_from_file_f, err=err_f)
    success = success_f
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_check_for_convergence_wrapper(ptr, converged, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    logical(c_bool), intent(out) :: converged
    character(len=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
    logical :: converged_f
  
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
  
    converged_f = pc%check_for_convergence(err_f)
    converged = converged_f

    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_initialize_stepper_wrapper(ptr, nq, nz, usol_start, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nq, nz
    real(c_double), intent(in) :: usol_start(nq, nz)
    character(len=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
  
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    
    call pc%initialize_stepper(usol_start, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine
  
  function evoatmosphere_step_wrapper(ptr, err) result(tn) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(len=c_char), intent(out) :: err(err_len+1)
    real(c_double) :: tn
  
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
  
    tn = pc%step(err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end function
  
  subroutine evoatmosphere_destroy_stepper_wrapper(ptr, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(len=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
  
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
  
    call pc%destroy_stepper(err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_initialize_robust_stepper_wrapper(ptr, nq, nz, usol_start, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nq, nz
    real(c_double), intent(in) :: usol_start(nq, nz)
    character(len=c_char), intent(out) :: err(err_len+1)
    
    character(:), allocatable :: err_f
  
    type(EvoAtmosphere), pointer :: pc
    call c_f_pointer(ptr, pc)
    
    call pc%initialize_robust_stepper(usol_start, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  subroutine evoatmosphere_robust_step_wrapper(ptr, give_up, converged, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    logical(c_bool), intent(out) :: give_up, converged
    character(len=c_char), intent(out) :: err(err_len+1)
    
    logical :: give_up_f, converged_f
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc

    call c_f_pointer(ptr, pc)
  
    call pc%robust_step(give_up_f, converged_f, err_f)

    give_up = give_up_f
    converged = converged_f

    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif

  end subroutine

  subroutine evoatmosphere_production_and_loss_wrapper(ptr, species, nq, nz, usol, pl_ptr, err) bind(c)
    use photochem, only: ProductionLoss
    type(c_ptr), value, intent(in) :: ptr
    character(kind=c_char), intent(in) :: species(*)
    integer(c_int), intent(in) :: nq, nz
    real(c_double), intent(in) :: usol(nq, nz)
    type(c_ptr), intent(out) :: pl_ptr
    character(kind=c_char), intent(out) :: err(err_len+1)
    
    character(len=:), allocatable :: species_f
    character(:), allocatable :: err_f
    type(EvoAtmosphere), pointer :: pc
    type(ProductionLoss), pointer :: pl
    
    call c_f_pointer(ptr, pc)
    allocate(pl)
    
    allocate(character(len=len_cstring(species))::species_f)
    call copy_string_ctof(species, species_f)
    
    call pc%production_and_loss(species_f, usol, pl, err_f)
    if (allocated(err_f)) then
      deallocate(pl)
    else
      pl_ptr = c_loc(pl)
    endif
    err(1) = c_null_char
    if (allocated(err_f)) then
      call copy_string_ftoc(err_f, err)
    endif
  end subroutine

  !!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!! getters and setters !!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine evoatmosphere_set_custom_optical_properties_wrapper(ptr, nw, wv, np, P, &
      n1, n2, dtau, w1, w2, w0, g1, g2, g0, tau_mode, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    integer(c_int), intent(in) :: nw, np, n1, n2, w1, w2, g1, g2, tau_mode
    real(c_double), intent(in) :: wv(nw), P(np), dtau(n1,n2), w0(w1,w2), g0(g1,g2)
    character(c_char), intent(out) :: err(err_len+1)
    type(EvoAtmosphere), pointer :: pc
    character(:), allocatable :: err_f
    call c_f_pointer(ptr, pc)
    call pc%set_custom_optical_properties(wv, P, dtau, w0, g0, tau_mode, err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine

  subroutine evoatmosphere_unset_custom_optical_properties_wrapper(ptr, err) bind(c)
    type(c_ptr), value, intent(in) :: ptr
    character(c_char), intent(out) :: err(err_len+1)
    type(EvoAtmosphere), pointer :: pc
    character(:), allocatable :: err_f
    call c_f_pointer(ptr, pc)
    call pc%unset_custom_optical_properties(err_f)
    err(1) = c_null_char
    if (allocated(err_f)) call copy_string_ftoc(err_f, err)
  end subroutine
