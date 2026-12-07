program test_api
  ! This executable contains focused correctness and error-behavior checks for
  ! public EvoAtmosphere operations. See tests/README.md.
  use photochem, only: EvoAtmosphere, EvoAtmosphereState, dp
  use photochem_test_paths, only: test_file, data_file, output_file, data_dir
  implicit none

  call test()
  print *, 'test_api passed'

contains

  subroutine test()
    call test_custom_optical_properties()
    call test_native_reaction_rate_edit()
    call test_troe_falloff()
    call test_initialization_state()
    call test_model_state()
    call test_model_state_hdf5()
    call test_initialize_atmosphere_z()
    call test_initialize_atmosphere_p()
    call test_inferred_initialization_errors()
    call test_condensable_background_initialization()
    call test_initialization_paths_step()
    call test_pressure_tropopause_handoff()
    call test_legacy_file_grid()
    call test_robust_stepper_initialization()
    call test_toa_pressure_maintenance_settings()
    call test_toa_maintenance_requires_robust_stepper()
    call test_periodic_press_temp_edd_profile()
    call test_toa_pressure_maintenance_initialization()
    call test_toa_pressure_maintenance()
    call test_toa_pressure_maintenance_policy()
    call test_robust_stepper_restarts()
    call test_robust_stepper_limits()
    call test_set_press_temp_edd_nonmonotonic()
    call test_update_vertical_grid_inputs()
    call test_update_vertical_grid_pressure()
    call test_update_vertical_grid_repeated()
    call test_update_vertical_grid_particles()
    call test_update_vertical_grid_atomicity()
    call test_methods(data_file('reaction_mechanisms/zahnle_earth.yaml'))
    call test_methods(test_file('no_particle_test.yaml'))
  end subroutine

  subroutine test_native_reaction_rate_edit()
    use photochem, only: BaseRate, ElementaryRate
    type(EvoAtmosphere) :: pc
    class(BaseRate), allocatable :: nominal, edited, current
    character(:), allocatable :: err
    integer :: index
    real(dp) :: original_A

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('settings.yaml'), test_file('sun.txt'), data_dir, err)
    if (allocated(err)) error stop 'Failed to configure rate test model'
    call pc%get_reaction_rate(0, current, err)
    if (.not. allocated(err) .or. allocated(current)) error stop 'Invalid rate index was accepted'
    index = findloc(pc%dat%reaction_equations, 'CH4 + OH => CH3 + H2O', dim=1)
    call pc%get_reaction_rate(index, nominal, err)
    if (allocated(err)) error stop 'Failed to read nominal rate'
    allocate(edited, source=nominal)
    select type (edited)
    type is (ElementaryRate)
      original_A = edited%A
      edited%A = 2.0_dp * original_A
    class default
      error stop 'Rate copy lost its dynamic type'
    end select
    call pc%get_reaction_rate(index, current, err)
    select type (current)
    type is (ElementaryRate)
      if (current%A /= original_A) error stop 'Getter returned a live rate'
    class default
      error stop 'Expected an elementary rate'
    end select
    call pc%update_reaction_rate(index, edited, err)
    if (allocated(err)) error stop 'Failed to update rate'
    call pc%get_reaction_rate(index, current, err)
    select type (current)
    type is (ElementaryRate)
      if (current%A /= 2.0_dp * original_A) error stop 'Native update did not change rate'
    class default
      error stop 'Update changed rate type'
    end select
    call pc%update_reaction_rate(index, nominal, err)
    if (allocated(err)) error stop 'Failed to restore rate'
  end subroutine

  subroutine test_troe_falloff()
    use photochem_eqns, only: Troe_noT2, Troe_withT2
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(dp), parameter :: pressures(3) = [1.0e-4_dp, 1.0_dp, 1.0e4_dp]
    ! Reference values from the Troe formula at 250 K, A=0.5, T1=T3=1000 K.
    real(dp), parameter :: no_T2(3) = [0.9737343683463806_dp, 0.8003958825439815_dp, 0.9974415001209349_dp]
    real(dp), parameter :: with_T2(3) = [0.9825509068755686_dp, 0.8592103954426904_dp, 0.9985388621350377_dp]
    real(dp) :: actual(2)
    integer :: i

    do i = 1, size(pressures)
      actual = [Troe_noT2(0.5_dp, 1000.0_dp, 1000.0_dp, 250.0_dp, pressures(i)), &
                Troe_withT2(0.5_dp, 1000.0_dp, 700.0_dp, 1000.0_dp, 250.0_dp, pressures(i))]
      if (.not. all(ieee_is_finite(actual))) error stop 'Troe falloff returned a nonfinite factor'
      if (any(abs(actual - [no_T2(i), with_T2(i)]) > 1.0e-13_dp)) error stop 'Incorrect Troe falloff factor'
    enddo
  end subroutine

  subroutine test_custom_optical_properties()
    use photochem_vars, only: CustomOpticalProperties
    use photochem_enum, only: TAU_MODE_DZ, TAU_MODE_DLOG10P
    type(CustomOpticalProperties) :: optics
    character(:), allocatable :: err
    real(dp) :: pressure(4), height(4), dz(4), tau(4,2), w0(4,2), g0(4,2)
    real(dp) :: expected(4), input_dtau(2,2), input_w0(2,2), input_g0(2,2)
    input_dtau(:,1) = [4.0_dp, 2.0_dp]
    input_dtau(:,2) = [8.0_dp, 4.0_dp]
    input_w0 = 0.5_dp
    input_g0 = 0.3_dp
    call optics%set_custom_optical_properties([100.0_dp, 300.0_dp], [100.0_dp, 1.0_dp], &
      input_dtau, input_w0, input_g0, TAU_MODE_DZ, err)
    if (allocated(err)) stop 1
    ! The type owns copies, and a rejected replacement preserves the prescription.
    input_dtau = -1.0_dp
    if (any(optics%dtau < 0.0_dp)) error stop 'Optics did not copy the input arrays'
    call optics%set_custom_optical_properties([100.0_dp, 300.0_dp], [100.0_dp, 1.0_dp], &
      input_dtau, input_w0, input_g0, TAU_MODE_DZ, err)
    if (.not.allocated(err)) error stop 'Invalid optical prescription was accepted'
    if (any(optics%dtau < 0.0_dp)) error stop 'Failed setter changed the optical prescription'
    pressure = [1000.0_dp, 10.0_dp, 1.0_dp, 0.1_dp]
    height = [1.0e6_dp, 2.0e6_dp, 3.0e6_dp, 4.0e6_dp]
    dz = 1.0e5_dp
    expected = [4.0_dp, 3.0_dp, 2.0_dp, 2.0_dp]*dz
    optics%tau_mode = TAU_MODE_DZ
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-expected) > 1.0e-8_dp)) error stop 'Incorrect pressure mapping'
    if (any(abs(tau(:,2)-2.0_dp*expected) > 1.0e-8_dp)) error stop 'Incorrect wavelength mapping'
    if (any(abs(w0-0.5_dp) > 1.0e-12_dp)) error stop 'Incorrect custom albedo'
    ! Repeated calls reuse the cache; different wavelength grids must rebuild
    ! it even if the number of wavelength bins is unchanged.
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-expected) > 1.0e-8_dp)) error stop 'Cached interpolation changed'
    call optics%evaluate([150.0_dp, 250.0_dp, 350.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-1.5_dp*expected) > 1.0e-8_dp)) error stop 'Changed wavelengths used a stale cache'
    block
      real(dp) :: tau_one(4,1), albedo_one(4,1), asymmetry_one(4,1)
      call optics%evaluate([50.0_dp, 150.0_dp], pressure, height, dz, tau_one, albedo_one, asymmetry_one, err)
      if (allocated(err)) stop 1
      if (any(abs(tau_one(:,1)-expected) > 1.0e-8_dp)) error stop 'Changed bin count used a stale cache'
    end block

    ! Replacing inputs invalidates an existing cache. Failed setters preserve it.
    input_dtau(:,1) = [12.0_dp, 6.0_dp]
    input_dtau(:,2) = [24.0_dp, 12.0_dp]
    call optics%set_custom_optical_properties([100.0_dp, 300.0_dp], [100.0_dp, 1.0_dp], &
      input_dtau, input_w0, input_g0, TAU_MODE_DZ, err)
    if (allocated(err)) stop 1
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-3.0_dp*expected) > 1.0e-8_dp)) error stop 'Replacement used a stale cache'
    call optics%set_custom_optical_properties([100.0_dp, 300.0_dp], [100.0_dp, 1.0_dp], &
      -input_dtau, input_w0, input_g0, TAU_MODE_DZ, err)
    if (.not.allocated(err)) error stop 'Invalid cached replacement was accepted'
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-3.0_dp*expected) > 1.0e-8_dp)) error stop 'Failed setter changed cached optics'
    call optics%set_custom_optical_properties([100.0_dp, 300.0_dp], [100.0_dp, 1.0_dp], &
      input_dtau/3.0_dp, input_w0, input_g0, TAU_MODE_DLOG10P, err)
    if (allocated(err)) stop 1
    optics%tau_mode = TAU_MODE_DLOG10P
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(abs(tau(:,1)-expected/(height*log(10.0_dp))) > 1.0e-12_dp)) then
      error stop 'Incorrect per-decade conversion'
    endif
    ! Compare cached wavelength mapping and shared pressure weights with two-stage interpolation
    ! on nonuniform source grids, including both extrapolation directions.
    block
      use futils, only: interp
      real(dp) :: source_P(3), source_wv(4), edges(6), centers(5), target_P(4)
      real(dp) :: input_tau(3,4), input_albedo(3,4), input_asymmetry(3,4)
      real(dp) :: spectral_tau(3,5), spectral_albedo(3,5), spectral_asymmetry(3,5)
      real(dp) :: reference_tau(4,5), reference_albedo(4,5), reference_asymmetry(4,5)
      real(dp) :: actual_tau(4,5), actual_albedo(4,5), actual_asymmetry(4,5), width(4)
      integer :: i, j, mode, ierr
      source_P = [1.0e4_dp, 1.0e2_dp, 1.0e-2_dp]
      source_wv = [100.0_dp, 200.0_dp, 400.0_dp, 800.0_dp]
      edges = [10.0_dp, 50.0_dp, 150.0_dp, 350.0_dp, 650.0_dp, 1250.0_dp]
      centers = 0.5_dp*(edges(:5)+edges(2:))
      target_P = [1.0e6_dp, 1.0e3_dp, 1.0_dp, 1.0e-4_dp]
      do j = 1,4
        do i = 1,3
          input_tau(i,j) = 0.1_dp*i**2+j**2
          input_albedo(i,j) = 0.05_dp*i+0.01_dp*j
          input_asymmetry(i,j) = -0.8_dp+0.1_dp*i+0.02_dp*j**2
        enddo
      enddo
      do i = 1,3
        call interp(centers, source_wv, input_tau(i,:), spectral_tau(i,:), ierr=ierr)
        if (ierr /= 0) stop 1
        call interp(centers, source_wv, input_albedo(i,:), spectral_albedo(i,:), ierr=ierr)
        if (ierr /= 0) stop 1
        call interp(centers, source_wv, input_asymmetry(i,:), spectral_asymmetry(i,:), ierr=ierr)
        if (ierr /= 0) stop 1
      enddo
      do j = 1,5
        call interp(log10(target_P(4:1:-1)), log10(source_P(3:1:-1)), spectral_tau(3:1:-1,j), reference_tau(4:1:-1,j), ierr=ierr)
        if (ierr /= 0) stop 1
        call interp(log10(target_P(4:1:-1)), log10(source_P(3:1:-1)), spectral_albedo(3:1:-1,j), &
                    reference_albedo(4:1:-1,j), ierr=ierr)
        if (ierr /= 0) stop 1
        call interp(log10(target_P(4:1:-1)), log10(source_P(3:1:-1)), spectral_asymmetry(3:1:-1,j), &
                    reference_asymmetry(4:1:-1,j), ierr=ierr)
        if (ierr /= 0) stop 1
      enddo
      do mode = TAU_MODE_DZ,TAU_MODE_DLOG10P
        call optics%set_custom_optical_properties(source_wv, source_P, input_tau, input_albedo, &
                                                  input_asymmetry, mode, err)
        if (allocated(err)) stop 1
        call optics%evaluate(edges, target_P, height, dz, actual_tau, actual_albedo, actual_asymmetry, err)
        if (allocated(err)) stop 1
        width = dz
        if (mode == TAU_MODE_DLOG10P) width = width/(height*log(10.0_dp))
        do j = 1,5
          if (any(abs(actual_tau(:,j)-reference_tau(:,j)*width) > &
                  1.0e-12_dp*max(1.0_dp, abs(reference_tau(:,j)*width)))) then
            error stop 'Cached extinction interpolation differs from two-stage interpolation'
          endif
        enddo
        if (any(abs(actual_albedo-reference_albedo) > 1.0e-12_dp)) error stop 'Incorrect cached albedo interpolation'
        if (any(abs(actual_asymmetry-reference_asymmetry) > 1.0e-12_dp)) error stop 'Incorrect cached asymmetry interpolation'
      enddo
      call optics%evaluate(edges, target_P, height(:3), dz, actual_tau, actual_albedo, actual_asymmetry, err)
      if (.not.allocated(err)) error stop 'Incorrect target dimensions were accepted'
    end block

    call optics%unset_custom_optical_properties()
    if (optics%enabled .or. allocated(optics%wavelength) .or. allocated(optics%pressure) .or. &
        allocated(optics%dtau) .or. allocated(optics%w0) .or. allocated(optics%g0)) then
      error stop 'Unset optics retained its input arrays'
    endif
    call optics%evaluate([50.0_dp, 150.0_dp, 450.0_dp], pressure, height, dz, tau, w0, g0, err)
    if (allocated(err)) stop 1
    if (any(tau /= 0.0_dp) .or. any(w0 /= 0.0_dp) .or. any(g0 /= 0.0_dp)) error stop 'Disabled optics not zero'
  end subroutine

  subroutine test_model_state()
    use iso_c_binding, only: c_associated, c_ptr
    use photochem_enum, only: PeriodicPressTempEdd, ContinuousPressTempEdd
    use photochem_eqns, only: gravity
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(EvoAtmosphere) :: source, destination, empty_model
    type(EvoAtmosphereState) :: saved, invalid, captured, constructed
    character(:), allocatable :: err, mechanism
    real(dp) :: P(2), T(2), edd(2), time
    real(dp), allocatable :: expected_gravity(:)
    type(c_ptr) :: stepper_before
    logical :: give_up, converged
    integer :: particles, mode

    call empty_model%initialize_from_state(saved, err)
    if (.not.allocated(err)) error stop 'Restore into an unconstructed model was accepted'
    do particles = 0,1
      mechanism = test_file('no_particle_test.yaml')
      if (particles == 1) mechanism = data_file('reaction_mechanisms/zahnle_earth.yaml')
      do mode = -1,1
        source = EvoAtmosphere(mechanism, test_file('test_settings_minimal.yaml'), &
                              test_file('sun.txt'), test_file('atmosphere.txt'), data_dir, err)
        call check_model_state_error(err)
        destination = EvoAtmosphere(mechanism, test_file('test_settings_minimal.yaml'), &
                                   test_file('sun.txt'), data_dir, err)
        call check_model_state_error(err)
        captured = destination%model_state(err)
        if (.not.allocated(err)) error stop 'Snapshot of an uninitialized atmosphere was accepted'

        if (mode >= 0) then
          P = [2.0_dp*source%wrk%surface_pressure*1.0e6_dp, &
               0.5_dp*source%wrk%pressure_hydro(source%var%nz)]
          T = [300.0_dp, 180.0_dp]
          edd = [3.0e7_dp, 4.0e5_dp]
          call source%set_press_temp_edd_profile(P, T, edd, mode=mode, &
               maintain_toa_pressure=mode == ContinuousPressTempEdd, err=err)
          call check_model_state_error(err)
          ! Save a mismatch to ensure restoration does not remap either mode.
          source%var%temperature = source%var%temperature*1.001_dp
          source%var%edd = source%var%edd*1.002_dp
        endif
        if (particles == 1) source%var%particle_radius = source%var%particle_radius*1.1_dp
        saved = source%model_state(err)
        call check_model_state_error(err)
        invalid = saved
        constructed = model_state_from_fields(invalid, err)
        call check_model_state_error(err)
        if (any(constructed%usol /= saved%usol) .or. &
            any(constructed%temperature /= saved%temperature) .or. &
            any(constructed%particle_radius /= saved%particle_radius)) error stop 'Constructor changed primary arrays'
        invalid%temperature = invalid%temperature + 1.0_dp
        if (any(constructed%temperature /= saved%temperature)) error stop 'Constructor aliases input arrays'
        if (mode >= 0) then
          invalid%press_temp_edd_profile%temperature = T + 1.0_dp
          if (any(constructed%press_temp_edd_profile%temperature /= T)) &
            error stop 'Constructor aliases input profile arrays'
        endif
        saved = constructed
        invalid = saved
        invalid%nq = -1
        constructed = model_state_from_fields(invalid, err)
        if (.not.allocated(err)) error stop 'Constructor accepted invalid species counts'
        invalid = saved
        invalid%species_names(2) = invalid%species_names(1)
        constructed = model_state_from_fields(invalid, err)
        if (.not.allocated(err)) error stop 'Constructor accepted duplicate species names'
        invalid = saved
        invalid%usol = invalid%usol(:,:size(invalid%usol,2)-1)
        constructed = model_state_from_fields(invalid, err)
        if (.not.allocated(err)) error stop 'Constructor accepted inconsistent array shapes'
        invalid = saved
        invalid%z = invalid%z(:0)
        constructed = model_state_from_fields(invalid, err)
        if (.not.allocated(err)) error stop 'Constructor accepted an empty grid'
        invalid = saved
        invalid%dz(1) = -1.0_dp
        constructed = model_state_from_fields(invalid, err)
        if (.not.allocated(err)) error stop 'Constructor accepted invalid geometry'
        if (mode >= 0) then
          invalid = saved
          deallocate(invalid%press_temp_edd_profile%pressure)
          constructed = model_state_from_fields(invalid, err)
          if (.not.allocated(err)) error stop 'Constructor accepted missing enabled profile data'
        endif
        source%var%temperature = source%var%temperature + 1.0_dp
        if (any(saved%temperature == source%var%temperature)) error stop 'Snapshot aliases source arrays'
        if (mode >= 0) then
          source%var%press_temp_edd_profile%temperature = T + 1.0_dp
          if (any(saved%press_temp_edd_profile%temperature /= T)) error stop 'Snapshot aliases profile arrays'
        endif
        ! The saved radius, rather than the constructor radius, sets gravity.
        saved%planet_radius = saved%planet_radius*1.01_dp
        saved%usol(saved%nq,2) = -1.0e-40_dp
        constructed = model_state_from_fields(saved, err)
        call check_model_state_error(err)
        saved = constructed
        destination%var%max_resync_failures = 7
        call destination%initialize_from_state(saved, err)
        call check_model_state_error(err)
        if (.not.destination%atmosphere_initialized) error stop 'Restore did not initialize atmosphere'
        if (destination%var%max_resync_failures /= 7) error stop 'Restore changed general solver settings'
        if (destination%dat%planet_radius /= saved%planet_radius) error stop 'Restore lost radius'
        if (any(destination%var%temperature /= saved%temperature) .or. &
            any(destination%var%edd /= saved%edd) .or. &
            any(destination%var%particle_radius /= saved%particle_radius) .or. &
            any(destination%wrk%usol /= saved%usol)) error stop 'Restore changed primary arrays'
        if (destination%var%press_temp_edd_profile%enabled .neqv. (mode >= 0)) &
          error stop 'Restore lost profile enablement'
        if (destination%var%toa_pressure_maintenance%enabled .neqv. &
            (mode == ContinuousPressTempEdd)) error stop 'Restore lost TOA enablement'
        if (allocated(expected_gravity)) deallocate(expected_gravity)
        allocate(expected_gravity(destination%var%nz))
        call gravity(saved%planet_radius, saved%planet_mass, saved%z, expected_gravity)
        if (any(destination%var%grav /= expected_gravity)) error stop 'Restore did not regenerate gravity'
        if (allocated(destination%var%gibbs_energy)) then
          if (.not.all(ieee_is_finite(destination%var%gibbs_energy))) error stop 'Invalid restored thermodynamics'
        endif

        call destination%initialize_robust_stepper(destination%wrk%usol, err)
        call check_model_state_error(err)
        stepper_before = destination%wrk%sun%cvode_mem
        captured = destination%model_state(err)
        call check_model_state_error(err)
        if (.not.c_associated(stepper_before, destination%wrk%sun%cvode_mem)) &
          error stop 'Snapshot changed the active stepper'
        invalid = saved
        invalid%species_names(1) = 'incompatible'
        call destination%initialize_from_state(invalid, err)
        if (.not.allocated(err)) error stop 'Incompatible species were accepted'
        invalid = saved
        invalid%dz(1) = -1.0_dp
        call destination%initialize_from_state(invalid, err)
        if (.not.allocated(err)) error stop 'Invalid geometry was accepted'
        invalid = saved
        deallocate(invalid%usol)
        call destination%initialize_from_state(invalid, err)
        if (.not.allocated(err)) error stop 'Missing densities were accepted'
        invalid = saved
        invalid%planet_mass = invalid%planet_mass*1.01_dp
        constructed = model_state_from_fields(invalid, err)
        call check_model_state_error(err)
        call destination%initialize_from_state(invalid, err)
        if (.not.allocated(err)) error stop 'Incompatible planet mass was accepted'
        invalid = saved
        invalid%temperature = invalid%temperature(:size(invalid%temperature)-1)
        call destination%initialize_from_state(invalid, err)
        if (.not.allocated(err)) error stop 'Incompatible layer count was accepted'
        if (mode >= 0) then
          invalid = saved
          deallocate(invalid%press_temp_edd_profile%pressure)
          call destination%initialize_from_state(invalid, err)
          if (.not.allocated(err)) error stop 'Missing enabled profile data were accepted'
        endif
        if (destination%dat%reverse) then
          invalid = saved
          invalid%temperature = 1.0e9_dp
          call destination%initialize_from_state(invalid, err)
          if (.not.allocated(err)) error stop 'Candidate with unsupported thermodynamics was accepted'
        endif
        if (.not.c_associated(stepper_before, destination%wrk%sun%cvode_mem)) &
          error stop 'Validation failure destroyed the stepper'
        if (any(destination%wrk%usol /= captured%usol)) error stop 'Validation failure changed densities'
        call destination%initialize_from_state(saved, err)
        call check_model_state_error(err)
        if (c_associated(destination%wrk%sun%cvode_mem) .or. destination%wrk%robust_stepper_initialized) &
          error stop 'Successful restore retained an active stepper'
        captured = saved
        call destination%initialize_robust_stepper(destination%wrk%usol, err)
        call check_model_state_error(err)
        call destination%robust_step(give_up, converged, err)
        call check_model_state_error(err)
        time = destination%wrk%tn
        if (.not.ieee_is_finite(time) .or. time <= 0.0_dp) error stop 'Restored model could not step'
        if (any(saved%temperature /= captured%temperature)) error stop 'Destination changed snapshot'
      enddo
    enddo

    ! Short-lived gases occupy metadata entries but not rows of usol.
    source = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                           test_file('test_settings_short_lived.yaml'), &
                           test_file('sun.txt'), test_file('atmosphere.txt'), data_dir, err)
    call check_model_state_error(err)
    saved = source%model_state(err)
    call check_model_state_error(err)
    constructed = model_state_from_fields(saved, err)
    call check_model_state_error(err)
    if (constructed%nsl /= 2 .or. size(constructed%usol,1) /= saved%nq .or. &
        size(constructed%species_names) /= saved%nq+saved%nsl+2) error stop 'Constructor lost short-lived partition'
    call source%initialize_from_state(constructed, err)
    call check_model_state_error(err)

    ! The primary-field constructor owns and validates custom optics too.
    block
      real(dp) :: opacity(2,2), albedo(2,2), asymmetry(2,2)
      opacity = 1.0e-7_dp
      albedo = 0.5_dp
      asymmetry = 0.3_dp
      call saved%custom_optical_properties%set_custom_optical_properties( &
        [1.0_dp, 1.0e9_dp], [1.0e9_dp, 1.0e-12_dp], opacity, albedo, asymmetry, 2, err)
      call check_model_state_error(err)
      constructed = model_state_from_fields(saved, err)
      call check_model_state_error(err)
      if (.not.constructed%custom_optical_properties%enabled) error stop 'Constructor lost custom optics'
      if (constructed%custom_optical_properties%tau_mode /= 2) error stop 'Constructor lost optical mode'
      saved%custom_optical_properties%dtau = 2.0_dp*opacity
      if (any(constructed%custom_optical_properties%dtau /= opacity)) error stop 'Constructor aliased custom optics'
      invalid = saved
      invalid%custom_optical_properties%dtau = -opacity
      constructed = model_state_from_fields(invalid, err)
      if (.not.allocated(err)) error stop 'Constructor accepted invalid custom optics'
    end block

  end subroutine

  subroutine test_model_state_hdf5()
    use h5fortran, only: hdf5_file
    use hdf5, only: h5ldelete_f
    type(EvoAtmosphere) :: source, destination
    type(EvoAtmosphereState) :: saved, loaded, before, invalid
    type(hdf5_file) :: h
    character(:), allocatable :: err, filename, mechanism
    real(dp) :: P(2), T(2), edd(2)
    integer :: particles, mode, unit, status

    filename = output_file('atmosphere-state.h5')
    do particles = 0,1
      mechanism = test_file('no_particle_test.yaml')
      if (particles == 1) mechanism = data_file('reaction_mechanisms/zahnle_earth.yaml')
      do mode = -1,1
        source = EvoAtmosphere(mechanism, test_file('test_settings_minimal.yaml'), &
                              test_file('sun.txt'), test_file('atmosphere.txt'), data_dir, err)
        call check_model_state_error(err)
        if (mode >= 0) then
          P = [2.0_dp*source%wrk%surface_pressure*1.0e6_dp, &
               0.5_dp*source%wrk%pressure_hydro(source%var%nz)]
          T = [300.0_dp, 180.0_dp]
          edd = [3.0e7_dp, 4.0e5_dp]
          call source%set_press_temp_edd_profile(P, T, edd, mode=mode, &
               maintain_toa_pressure=.true., err=err)
          call check_model_state_error(err)
          source%var%temperature = source%var%temperature*1.001_dp
        endif
        saved = source%model_state(err)
        call check_model_state_error(err)
        ! Also preserve allocated empty arrays in a disabled profile.
        if (mode < 0) saved%press_temp_edd_profile%pressure = [real(dp) ::]
        saved%press_temp_edd_profile%temperature_tol = 0.003_dp
        saved%press_temp_edd_profile%edd_tol = 0.02_dp
        saved%press_temp_edd_profile%extreme_factor = 8.0_dp
        saved%press_temp_edd_profile%hydro_pressure = .false.
        if (mode >= 0) then
          saved%toa_pressure_maintenance%target_pressure = 0.2_dp
          saved%toa_pressure_maintenance%pressure_factor = 2.0_dp
          saved%toa_pressure_maintenance%extreme_pressure_factor = 7.0_dp
        endif
        saved%usol(saved%nq,2) = -1.0e-40_dp
        call saved%save_to_h5(filename, err)
        call check_model_state_error(err)
        loaded = EvoAtmosphereState(filename, err)
        call check_model_state_error(err)
        call check_hdf5_state_equal(saved, loaded)
        loaded%temperature = loaded%temperature + 1.0_dp
        call loaded%initialize_from_h5(filename, err)
        call check_model_state_error(err)
        call check_hdf5_state_equal(saved, loaded)
        destination = EvoAtmosphere(mechanism, test_file('test_settings_minimal.yaml'), &
                                   test_file('sun.txt'), data_dir, err)
        call check_model_state_error(err)
        call destination%initialize_from_state(loaded, err)
        call check_model_state_error(err)
        if (any(destination%var%temperature /= saved%temperature)) error stop 'HDF5 restore resynced temperature'

        invalid = saved
        invalid%temperature(1) = -1.0_dp
        call invalid%save_to_h5(filename, err)
        if (.not.allocated(err)) error stop 'Saving invalid state was accepted'
        loaded = EvoAtmosphereState(filename, err)
        call check_model_state_error(err)
        call check_hdf5_state_equal(saved, loaded)
      enddo
    enddo

    before = loaded
    call loaded%initialize_from_h5(test_file('does-not-exist.h5'), err)
    if (.not.allocated(err)) error stop 'Missing state file was accepted'
    call check_hdf5_state_equal(before, loaded)
    call loaded%initialize_from_h5(test_file('sun.txt'), err)
    if (.not.allocated(err)) error stop 'Non-HDF5 state file was accepted'
    call check_hdf5_state_equal(before, loaded)
    call h%open(filename, 'r+')
    call h%write('schema_version', 999)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'Unsupported state schema was accepted'
    call check_hdf5_state_equal(before, loaded)
    call h%open(filename, 'r+')
    call h%write('schema_version', 1)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'Schema-1 state was accepted'
    call check_hdf5_state_equal(before, loaded)
    call before%save_to_h5(filename, err)
    call check_model_state_error(err)
    call h%open(filename, 'r+')
    call h%write('press_temp_edd_profile/enabled', 2)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'Invalid state boolean was accepted'
    call check_hdf5_state_equal(before, loaded)
    call before%save_to_h5(filename, err)
    call check_model_state_error(err)
    call h%open(filename, 'r+')
    call h5ldelete_f(h%lid, 'atmosphere/temperature', status)
    if (status /= 0) error stop 'Could not prepare malformed dataset test'
    call h%write('atmosphere/temperature', [1,2])
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'Wrong state dataset type was accepted'
    call check_hdf5_state_equal(before, loaded)
    call before%save_to_h5(filename, err)
    call check_model_state_error(err)
    call h%open(filename, 'r+')
    call h5ldelete_f(h%lid, 'atmosphere/temperature', status)
    if (status /= 0) error stop 'Could not prepare malformed rank test'
    call h%write('atmosphere/temperature', 300.0_dp)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'Wrong state dataset rank was accepted'
    call check_hdf5_state_equal(before, loaded)
    call before%save_to_h5(filename, err)
    call check_model_state_error(err)
    call h%open(filename, 'r+')
    call h%write('atmosphere/temperature', -before%temperature)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'State file with invalid physical values was accepted'
    call check_hdf5_state_equal(before, loaded)
    call h%open(filename, 'w')
    call h%write('schema_version', 2)
    call h%close()
    call loaded%initialize_from_h5(filename, err)
    if (.not.allocated(err)) error stop 'State file with missing datasets was accepted'
    call check_hdf5_state_equal(before, loaded)
    call loaded%save_to_h5(output_file('missing-state-directory/state.h5'), err)
    if (.not.allocated(err)) error stop 'Save into a missing directory was accepted'
    open(newunit=unit, file=filename, status='old')
    close(unit, status='delete')
  end subroutine

  subroutine check_hdf5_state_equal(a, b)
    type(EvoAtmosphereState), intent(in) :: a, b
    if (a%nq /= b%nq .or. a%ng /= b%ng .or. a%nsl /= b%nsl .or. &
        any(a%species_names /= b%species_names) .or. a%planet_mass /= b%planet_mass .or. &
        a%planet_radius /= b%planet_radius .or. a%bottom_atmos /= b%bottom_atmos .or. &
        a%top_atmos /= b%top_atmos .or. a%trop_alt /= b%trop_alt .or. &
        any(a%z /= b%z) .or. any(a%dz /= b%dz) .or. any(a%temperature /= b%temperature) .or. &
        any(a%edd /= b%edd) .or. any(a%usol /= b%usol) .or. &
        any(shape(a%particle_radius) /= shape(b%particle_radius)) .or. &
        any(a%particle_radius /= b%particle_radius)) error stop 'HDF5 round trip changed state'
    if ((a%press_temp_edd_profile%enabled .neqv. b%press_temp_edd_profile%enabled) .or. &
        a%press_temp_edd_profile%mode /= b%press_temp_edd_profile%mode .or. &
        (a%press_temp_edd_profile%hydro_pressure .neqv. b%press_temp_edd_profile%hydro_pressure) .or. &
        a%press_temp_edd_profile%trop_p /= b%press_temp_edd_profile%trop_p .or. &
        a%press_temp_edd_profile%temperature_tol /= b%press_temp_edd_profile%temperature_tol .or. &
        a%press_temp_edd_profile%edd_tol /= b%press_temp_edd_profile%edd_tol .or. &
        a%press_temp_edd_profile%extreme_factor /= b%press_temp_edd_profile%extreme_factor .or. &
        (a%toa_pressure_maintenance%enabled .neqv. b%toa_pressure_maintenance%enabled) .or. &
        a%toa_pressure_maintenance%target_pressure /= b%toa_pressure_maintenance%target_pressure .or. &
        a%toa_pressure_maintenance%pressure_factor /= b%toa_pressure_maintenance%pressure_factor .or. &
        a%toa_pressure_maintenance%extreme_pressure_factor /= b%toa_pressure_maintenance%extreme_pressure_factor) &
      error stop 'HDF5 round trip changed configuration'
    call check_hdf5_optional_array(a%press_temp_edd_profile%pressure, b%press_temp_edd_profile%pressure)
    call check_hdf5_optional_array(a%press_temp_edd_profile%temperature, b%press_temp_edd_profile%temperature)
    call check_hdf5_optional_array(a%press_temp_edd_profile%edd, b%press_temp_edd_profile%edd)
  end subroutine

  subroutine check_hdf5_optional_array(a, b)
    real(dp), allocatable, intent(in) :: a(:), b(:)
    if (allocated(a) .neqv. allocated(b)) error stop 'HDF5 changed array allocation'
    if (.not.allocated(a)) return
    if (size(a) /= size(b)) error stop 'HDF5 changed array shape'
    if (any(a /= b)) error stop 'HDF5 changed array values'
  end subroutine

  function model_state_from_fields(fields, err) result(state)
    type(EvoAtmosphereState), intent(in) :: fields
    character(:), allocatable, intent(out) :: err
    type(EvoAtmosphereState) :: state

    state = EvoAtmosphereState( &
      species_names=fields%species_names, &
      nq=fields%nq, &
      ng=fields%ng, &
      nsl=fields%nsl, &
      planet_mass=fields%planet_mass, &
      bottom_atmos=fields%bottom_atmos, &
      top_atmos=fields%top_atmos, &
      trop_alt=fields%trop_alt, &
      z=fields%z, &
      dz=fields%dz, &
      temperature=fields%temperature, &
      edd=fields%edd, &
      particle_radius=fields%particle_radius, &
      usol=fields%usol, &
      planet_radius=fields%planet_radius, &
      press_temp_edd_profile=fields%press_temp_edd_profile, &
      toa_pressure_maintenance=fields%toa_pressure_maintenance, &
      custom_optical_properties=fields%custom_optical_properties, &
      err=err &
    )

  end function

  subroutine check_model_state_error(err)
    character(:), allocatable, intent(in) :: err
    if (allocated(err)) then
      print *, err
      stop 1
    endif
  end subroutine

  subroutine test_update_vertical_grid_inputs()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use photochem_const, only: k_boltz
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: z_before(:), usol_before(:,:), gas_mix_top(:)
    real(dp) :: top_before, invalid_alt, z_top, density_top, pressure_top, temperature_top

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    top_before = pc%var%top_atmos
    z_before = pc%var%z
    usol_before = pc%wrk%usol
    z_top = pc%var%z(pc%var%nz)
    density_top = sum(pc%wrk%usol(pc%dat%ng_1:,pc%var%nz))
    pressure_top = density_top*k_boltz*pc%var%temperature(pc%var%nz)
    temperature_top = pc%var%temperature(pc%var%nz)
    gas_mix_top = pc%wrk%usol(pc%dat%ng_1:,pc%var%nz)/density_top

    call pc%update_vertical_grid(err=err)
    if (.not.allocated(err)) then
      print *, 'A vertical-grid update without a target was accepted'
      stop 1
    endif
    deallocate(err)
    call pc%update_vertical_grid(TOA_alt=top_before, TOA_pressure=1.0_dp, err=err)
    if (.not.allocated(err)) then
      print *, 'A vertical-grid update with two targets was accepted'
      stop 1
    endif
    deallocate(err)

    invalid_alt = ieee_value(0.0_dp, ieee_quiet_nan)
    call pc%update_vertical_grid(TOA_alt=invalid_alt, err=err)
    if (.not.allocated(err)) then
      print *, 'A nonfinite TOA altitude was accepted'
      stop 1
    endif
    deallocate(err)
    call pc%update_vertical_grid(TOA_alt=pc%var%bottom_atmos, err=err)
    if (.not.allocated(err)) then
      print *, 'A TOA altitude at the model bottom was accepted'
      stop 1
    endif
    deallocate(err)
    call pc%update_vertical_grid(TOA_pressure=0.0_dp, err=err)
    if (.not.allocated(err)) then
      print *, 'A zero TOA pressure was accepted'
      stop 1
    endif
    deallocate(err)
    call pc%update_vertical_grid(TOA_pressure=invalid_alt, err=err)
    if (.not.allocated(err)) then
      print *, 'A nonfinite TOA pressure was accepted'
      stop 1
    endif
    deallocate(err)

    if (pc%var%top_atmos /= top_before .or. any(pc%var%z /= z_before) .or. &
        any(pc%wrk%usol /= usol_before)) then
      print *, 'A rejected vertical-grid target changed model state'
      stop 1
    endif

    ! Exercise both directions through the candidate-remapping path and check
    ! the hydrostatic policy used above the old model domain.
    call pc%update_vertical_grid(TOA_alt=1.20_dp*top_before, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%top_atmos /= 1.20_dp*top_before .or. &
        .not.all(ieee_is_finite(pc%var%z)) .or. any(pc%var%dz <= 0.0_dp) .or. &
        .not.all(ieee_is_finite(pc%wrk%usol)) .or. &
        any(sum(pc%wrk%usol(pc%dat%ng_1:,:),dim=1) <= 0.0_dp)) then
      print *, 'Raising the TOA produced an invalid candidate grid'
      stop 1
    endif
    call check_hydrostatic_extension(pc, z_top, pressure_top, temperature_top, gas_mix_top)
    call pc%update_vertical_grid(TOA_alt=0.98_dp*top_before, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%top_atmos /= 0.98_dp*top_before .or. &
        .not.all(ieee_is_finite(pc%var%z)) .or. any(pc%var%dz <= 0.0_dp) .or. &
        .not.all(ieee_is_finite(pc%wrk%usol))) then
      print *, 'Lowering the TOA produced an invalid candidate grid'
      stop 1
    endif

  end subroutine

  subroutine test_update_vertical_grid_repeated()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: top_initial, target_pressure, target_altitude
    integer :: i

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    top_initial = pc%var%top_atmos
    target_pressure = pc%wrk%pressure(pc%var%nz)

    ! Alternate explicit-altitude remaps with pressure-targeted remaps. This
    ! catches cumulative ownership, allocation, and remapping failures without
    ! requiring a long integration in routine tests.
    do i = 1,3
      if (mod(i,2) == 1) then
        target_altitude = 1.08_dp*top_initial
      else
        target_altitude = 0.94_dp*top_initial
      endif
      call pc%update_vertical_grid(TOA_alt=target_altitude, err=err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      call check_repeated_grid_state(pc)

      call pc%update_vertical_grid(TOA_pressure=target_pressure, err=err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (abs(log10(pc%wrk%pressure(pc%var%nz)/target_pressure)) > 2.0e-8_dp) then
        print *, 'Repeated regrid missed its TOA pressure target'
        stop 1
      endif
      call check_repeated_grid_state(pc)
    enddo

  end subroutine

  subroutine test_toa_pressure_maintenance_settings()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2), P_bad(2)
    real(dp) :: target_before, target_explicit

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    if (pc%var%toa_pressure_maintenance%pressure_factor /= 3.0_dp) then
      print *, 'TOA maintenance default pressure factor changed unexpectedly'
      stop 1
    endif
    if (pc%var%toa_pressure_maintenance%extreme_pressure_factor <= &
        pc%var%toa_pressure_maintenance%pressure_factor) then
      print *, 'TOA maintenance extreme pressure factor default is invalid'
      stop 1
    endif

    ! Automatic TOA maintenance must not be enabled without a persistent
    ! pressure-based T-Kzz profile.
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = 1.0e-7_dp
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'TOA maintenance was accepted without a persistent profile'
      stop 1
    endif
    if (index(err, 'requires an enabled persistent pressure-based') == 0) then
      print *, 'TOA maintenance was accepted without a persistent profile'
      stop 1
    endif
    deallocate(err)

    pc%var%press_temp_edd_profile%enabled = .true.

    ! The extreme factor must be finite and greater than the ordinary factor.
    pc%var%toa_pressure_maintenance%pressure_factor = 3.0_dp
    pc%var%toa_pressure_maintenance%extreme_pressure_factor = 2.0_dp
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'An invalid TOA maintenance extreme factor was accepted'
      stop 1
    endif
    if (index(err, 'extreme_pressure_factor') == 0) then
      print *, 'An invalid TOA maintenance extreme factor returned an unclear error'
      stop 1
    endif
    deallocate(err)

    pc%var%toa_pressure_maintenance%extreme_pressure_factor = 10.0_dp
    pc%var%nconverged_but_restarted_limit = -1
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'A negative converged-restart limit was accepted'
      stop 1
    endif
    if (index(err, 'nconverged_but_restarted_limit') == 0) then
      print *, 'A negative converged-restart limit returned an unclear error'
      stop 1
    endif
    deallocate(err)
    pc%var%nconverged_but_restarted_limit = 7

    ! The multiplicative factor must not be less than one.
    pc%var%toa_pressure_maintenance%pressure_factor = 0.5_dp
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'An invalid TOA maintenance pressure factor was accepted'
      stop 1
    endif
    if (index(err, 'pressure_factor') == 0) then
      print *, 'An invalid TOA maintenance pressure factor was accepted'
      stop 1
    endif
    deallocate(err)

    ! Setting a persistent pressure profile enables maintenance by default and
    ! uses the standard 0.1 dynes/cm^2 target.
    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    target_before = pc%wrk%pressure(pc%var%nz)
    if (.not.pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%toa_pressure_maintenance%target_pressure /= 0.1_dp) then
      print *, 'Persistent profile did not initialize default TOA maintenance'
      stop 1
    endif

    ! An explicitly supplied target overrides the current pressure baseline.
    target_explicit = 0.75_dp*target_before
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., target_pressure=target_explicit, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%toa_pressure_maintenance%target_pressure /= target_explicit) then
      print *, 'Explicit TOA maintenance target was not installed'
      stop 1
    endif

    call pc%set_press_temp_edd_profile(P, T, edd, &
         target_pressure=0.0_dp, err=err)
    if (.not.allocated(err) .or. .not.pc%var%press_temp_edd_profile%enabled .or. &
        .not.pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%toa_pressure_maintenance%target_pressure /= target_explicit) then
      print *, 'Invalid TOA maintenance target changed model state'
      stop 1
    endif
    deallocate(err)

    ! A failed profile replacement must preserve the existing profile and
    ! maintenance state, including its target.
    P_bad = [P(2), P(1)]
    call pc%set_press_temp_edd_profile(P_bad, T, edd, &
         maintain_toa_pressure=.false., err=err)
    if (.not.allocated(err) .or. .not.pc%var%press_temp_edd_profile%enabled .or. &
        .not.pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%toa_pressure_maintenance%target_pressure /= target_explicit) then
      print *, 'Failed profile replacement changed TOA maintenance state'
      stop 1
    endif
    deallocate(err)

    ! Explicitly disabling maintenance leaves the persistent profile enabled.
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%toa_pressure_maintenance%enabled .or. &
        .not.pc%var%press_temp_edd_profile%enabled) then
      print *, 'Explicitly disabled TOA maintenance was not honored'
      stop 1
    endif

    call pc%clear_press_temp_edd_profile(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%toa_pressure_maintenance%enabled) then
      print *, 'Clearing the persistent profile left TOA maintenance enabled'
      stop 1
    endif

  end subroutine

  subroutine test_toa_maintenance_requires_robust_stepper()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    character(len=64) :: filename
    real(dp) :: tstart, t_eval(1)
    logical :: success

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    pc%var%toa_pressure_maintenance%enabled = .true.

    call pc%initialize_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'Basic stepper accepted TOA-pressure maintenance'
      stop 1
    endif
    if (index(err, 'only supported by') == 0 .or. &
        .not.pc%wrk%robust_stepper_initialized) then
      print *, 'Basic-stepper TOA error was unclear or destroyed the active stepper'
      stop 1
    endif
    deallocate(err)

    filename = 'unused_toa_rejected_evolution.dat'
    tstart = 0.0_dp
    t_eval = [1.0_dp]
    success = pc%evolve(trim(filename), tstart, pc%wrk%usol, t_eval, err=err)
    if (.not.allocated(err)) then
      print *, 'evolve accepted TOA-pressure maintenance'
      stop 1
    endif
    if (index(err, 'not supported by') == 0 .or. &
        .not.pc%wrk%robust_stepper_initialized) then
      print *, 'evolve TOA error was unclear or destroyed the active stepper'
      stop 1
    endif
    if (success) then
      print *, 'evolve succeeded while TOA-pressure maintenance was enabled'
      stop 1
    endif
    deallocate(err)

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_periodic_press_temp_edd_profile()
    use iso_c_binding, only: c_ptr, c_associated
    use photochem_enum, only: PeriodicPressTempEdd, ContinuousPressTempEdd
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2), P_bad(2), t_eval(1), t_before, tstart
    real(dp), allocatable :: temperature_before(:), edd_before(:), usol_trial(:,:)
    logical :: give_up, converged, success, toa_enabled
    integer :: toa_mode, attempt
    type(c_ptr) :: stepper_before

    ! Both maintenance combinations must keep the profile fixed between
    ! resyncs, and finish a scheduled resync with consistent P-T-Kzz.
    do toa_mode = 0,1
      toa_enabled = toa_mode == 1
      pc = make_pressure_test_model(err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
           0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
      T = [300.0_dp, 180.0_dp]
      edd = [3.0e7_dp, 4.0e5_dp]

      ! Invalid periodic installation must fail before enabling either mode.
      P_bad = [-1.0_dp, -2.0_dp]
      call pc%set_press_temp_edd_profile(P_bad, T, edd, mode=PeriodicPressTempEdd, &
           maintain_toa_pressure=toa_enabled, err=err)
      if (.not.allocated(err) .or. pc%var%press_temp_edd_profile%enabled .or. &
          pc%var%toa_pressure_maintenance%enabled) then
        print *, 'Invalid periodic installation was accepted or changed maintenance state'
        stop 1
      endif
      deallocate(err)

      call pc%set_press_temp_edd_profile(P, T, edd, mode=PeriodicPressTempEdd, &
           maintain_toa_pressure=toa_enabled, err=err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      call check_press_temp_edd_profile(pc, P, T, edd)
      temperature_before = pc%var%temperature
      edd_before = pc%var%edd

      ! A failed replacement preserves both the installed inputs and the
      ! mapped atmospheric state, including the periodic mode.
      call pc%set_press_temp_edd_profile(P(:1), T, edd, mode=PeriodicPressTempEdd, &
           maintain_toa_pressure=.not.toa_enabled, err=err)
      if (.not.allocated(err)) then
        print *, 'Mismatched periodic profile lengths were accepted'
        stop 1
      endif
      deallocate(err)
      if (any(pc%var%press_temp_edd_profile%pressure /= P) .or. &
          pc%var%press_temp_edd_profile%mode /= PeriodicPressTempEdd .or. &
          (pc%var%toa_pressure_maintenance%enabled .neqv. toa_enabled)) then
        print *, 'Failed periodic replacement changed profile configuration'
        stop 1
      endif
      if (any(pc%var%temperature /= temperature_before) .or. any(pc%var%edd /= edd_before)) then
        print *, 'Failed periodic replacement changed the mapped atmosphere'
        stop 1
      endif

      call pc%set_press_temp_edd_profile(P, T, edd, mode=-1, err=err)
      if (.not.allocated(err)) then
        print *, 'Unknown pressure-profile mode was accepted'
        stop 1
      endif
      deallocate(err)
      if (pc%var%press_temp_edd_profile%mode /= PeriodicPressTempEdd) then
        print *, 'Rejected profile mode changed the installed mode'
        stop 1
      endif

      ! Trial-state preparation must leave periodic T and Kzz fixed, even
      ! when the gas column changes enough to require a different mapping.
      usol_trial = 1.2_dp*pc%wrk%usol
      call pc%prep_atmosphere(usol_trial, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (any(pc%var%temperature /= temperature_before) .or. any(pc%var%edd /= edd_before)) then
        print *, 'Atmospheric preparation remapped a periodic profile'
        stop 1
      endif

      pc%var%toa_pressure_maintenance%target_pressure = pc%wrk%pressure(pc%var%nz)
      pc%var%nsteps_before_conv_check = 1
      pc%var%nsteps_before_reinit = 2
      pc%var%equilibrium_time = huge(1.0_dp)
      call pc%initialize_robust_stepper(usol_trial, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      call check_press_temp_edd_profile(pc, P, T, edd)

      ! Isolate the periodic-mode rejection from the independent TOA guard.
      if (.not.toa_enabled) then
        call pc%initialize_stepper(pc%wrk%usol, err)
        if (.not.allocated(err)) then
          print *, 'Basic stepper accepted a periodic profile'
          stop 1
        endif
        if (index(err, 'robust stepper') == 0 .or. .not.pc%wrk%robust_stepper_initialized) then
          print *, 'Periodic-mode rejection was unclear or destroyed the robust session'
          stop 1
        endif
        deallocate(err)
        t_eval = [1.0_dp]
        tstart = 0.0_dp
        success = pc%evolve('unused_periodic_evolution.dat', tstart, pc%wrk%usol, t_eval, err=err)
        if (.not.allocated(err)) then
          print *, 'evolve accepted a periodic profile'
          stop 1
        endif
        if (success .or. index(err, 'robust stepper') == 0 .or. .not.pc%wrk%robust_stepper_initialized) then
          print *, 'evolve periodic-mode rejection was unclear or destroyed the robust session'
          stop 1
        endif
        deallocate(err)
      endif

      ! Introduce a known moderate mismatch without changing the active
      ! atmosphere. It must wait for the segment boundary before resyncing.
      temperature_before = pc%var%temperature
      edd_before = pc%var%edd
      T = 1.01_dp*T
      edd = 1.02_dp*edd
      pc%var%press_temp_edd_profile%temperature = T
      pc%var%press_temp_edd_profile%edd = edd
      call pc%robust_step(give_up, converged, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (give_up .or. converged .or. pc%wrk%nsteps /= 1 .or. &
          any(pc%var%temperature /= temperature_before) .or. any(pc%var%edd /= edd_before)) then
        print *, 'Moderate periodic mismatch did not wait for the scheduled restart'
        stop 1
      endif
      t_before = pc%wrk%tn
      call pc%robust_step(give_up, converged, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (give_up .or. converged .or. pc%wrk%nsteps /= 0 .or. &
          pc%wrk%nsteps_total /= 2 .or. pc%wrk%tn <= t_before .or. &
          pc%wrk%nconverged_but_restarted /= 0) then
        print *, 'Scheduled periodic resync lost time, counters, or chemistry convergence state'
        stop 1
      endif
      call check_press_temp_edd_profile(pc, P, T, edd)
      if (toa_enabled) then
        if (abs(pc%wrk%pressure(pc%var%nz)/ &
            pc%var%toa_pressure_maintenance%target_pressure-1.0_dp) > 2.0e-8_dp) then
          print *, 'Combined periodic and TOA resync missed the pressure target'
          stop 1
        endif
      endif

      ! Extreme profile drift must resync immediately, even before chemistry
      ! converges, without consuming the chemistry-converged restart allowance.
      T = 1.1_dp*T
      pc%var%press_temp_edd_profile%temperature = T
      call pc%robust_step(give_up, converged, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (give_up .or. converged .or. pc%wrk%nsteps /= 0 .or. &
          pc%wrk%nsteps_total /= 3 .or. pc%wrk%nconverged_but_restarted /= 0) then
        print *, 'Extreme periodic drift did not resync immediately before chemistry convergence'
        stop 1
      endif
      call check_press_temp_edd_profile(pc, P, T, edd)

      ! With chemistry converged, the same extreme profile drift consumes one
      ! allowance. The next drift must give up without changing the atmosphere.
      pc%var%equilibrium_time = -1.0_dp
      pc%var%nconverged_but_restarted_limit = 1
      T = 1.1_dp*T
      pc%var%press_temp_edd_profile%temperature = T
      call pc%robust_step(give_up, converged, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (give_up .or. converged .or. pc%wrk%nconverged_but_restarted /= 1 .or. pc%wrk%nsteps /= 0) then
        print *, 'Chemistry-converged extreme periodic resync did not consume its allowance'
        stop 1
      endif
      call check_press_temp_edd_profile(pc, P, T, edd)
      temperature_before = pc%var%temperature
      pc%var%press_temp_edd_profile%temperature = 1.1_dp*T
      call pc%robust_step(give_up, converged, err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (.not.give_up .or. converged .or. pc%wrk%nconverged_but_restarted /= 1 .or. &
          any(pc%var%temperature /= temperature_before)) then
        print *, 'Extreme periodic drift bypassed the exhausted convergence-restart allowance'
        stop 1
      endif
      call pc%destroy_stepper(err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      call pc%clear_press_temp_edd_profile(err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
      if (pc%var%press_temp_edd_profile%enabled .or. &
          pc%var%press_temp_edd_profile%mode /= ContinuousPressTempEdd) then
        print *, 'Clearing a periodic profile did not restore the default mode'
        stop 1
      endif
    enddo

    ! A valid input profile can fail to map when extrapolation outside its
    ! pressure range would produce a nonpositive temperature. In periodic
    ! mode the accepted atmosphere still uses the previous, valid T-z profile.
    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc%set_press_temp_edd_profile(P, T, edd, mode=PeriodicPressTempEdd, &
         maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc%var%max_resync_failures = 2
    pc%var%equilibrium_time = -1.0_dp
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    stepper_before = pc%wrk%sun%cvode_mem
    temperature_before = pc%var%temperature
    edd_before = pc%var%edd
    pc%var%press_temp_edd_profile%pressure = 1.0e-12_dp*P
    pc%var%press_temp_edd_profile%temperature = [300.0_dp, 600.0_dp]

    do attempt = 1,3
      t_before = pc%wrk%tn
      call pc%robust_step(give_up, converged, err)
      if (attempt <= 2) then
        if (allocated(err)) then
          print *, 'Periodic measurement did not permit its configured retries: '//err
          stop 1
        endif
      else
        if (.not.allocated(err)) then
          print *, 'Periodic measurement did not enforce the failure limit'
          stop 1
        endif
        if (index(err, 'failure limit exceeded') == 0 .or. &
            index(err, 'non-positive') == 0) then
          print *, 'Periodic measurement lost its original mapping error: '//err
          stop 1
        endif
        deallocate(err)
      endif
      if (give_up .or. converged .or. pc%wrk%n_resync_failures /= attempt .or. &
          pc%wrk%nsteps_total /= attempt .or. pc%wrk%nsteps /= attempt .or. &
          pc%wrk%tn <= t_before .or. pc%wrk%tn /= pc%wrk%t_history(1) .or. &
          pc%wrk%nerrors_total /= 0 .or. pc%wrk%nconverged_but_restarted /= 0 .or. &
          .not.pc%wrk%robust_stepper_initialized .or. &
          .not.c_associated(pc%wrk%sun%cvode_mem, stepper_before) .or. &
          any(pc%var%temperature /= temperature_before) .or. any(pc%var%edd /= edd_before)) then
        print *, 'Periodic measurement failure lost accepted state or falsely reported convergence'
        stop 1
      endif
    enddo

    ! Repairing the prescription allows measurement to succeed, but only a
    ! successful resync resets the shared failure counter.
    pc%var%press_temp_edd_profile%pressure = P
    pc%var%press_temp_edd_profile%temperature = T
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. .not.converged .or. pc%wrk%n_resync_failures /= 3) then
      if (allocated(err)) print *, trim(err)
      print *, 'Successful periodic measurement incorrectly reset the failure counter'
      stop 1
    endif
    pc%var%press_temp_edd_profile%edd = 2.0_dp*edd
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. converged .or. pc%wrk%n_resync_failures /= 0 .or. &
        pc%wrk%nsteps /= 0 .or. pc%wrk%nsteps_total /= 5) then
      if (allocated(err)) print *, trim(err)
      print *, 'Successful periodic resync did not reset measurement failures'
      stop 1
    endif

    ! Validation failures remain hard and do not consume measurement retries.
    pc%var%press_temp_edd_profile%temperature_tol = -1.0_dp
    t_before = pc%wrk%tn
    call pc%robust_step(give_up, converged, err)
    if (.not.allocated(err)) then
      print *, 'Invalid periodic configuration did not fail immediately'
      stop 1
    endif
    deallocate(err)
    if (pc%wrk%n_resync_failures /= 0 .or. pc%wrk%nsteps_total /= 5 .or. pc%wrk%tn /= t_before) then
      print *, 'Configuration validation consumed a step or a measurement retry'
      stop 1
    endif
    pc%var%press_temp_edd_profile%temperature_tol = 0.005_dp

    ! Recoverable measurement errors must not bypass the total-step ceiling.
    pc%var%press_temp_edd_profile%pressure = 1.0e-12_dp*P
    pc%var%press_temp_edd_profile%temperature = [300.0_dp, 600.0_dp]
    pc%var%nsteps_before_giveup = 6
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. .not.give_up .or. converged .or. &
        pc%wrk%nsteps_total /= 6 .or. pc%wrk%n_resync_failures /= 1) then
      if (allocated(err)) print *, trim(err)
      print *, 'Periodic measurement failure bypassed the total-step ceiling'
      stop 1
    endif

  end subroutine

  subroutine test_toa_pressure_maintenance_initialization()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp) :: target_pressure, top_before
    logical :: maintenance_enabled

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc%set_press_temp_edd_profile(P, T, edd, hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    target_pressure = 0.95_dp*pc%wrk%pressure(pc%var%nz)
    top_before = pc%var%top_atmos
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc%var%toa_pressure_maintenance%pressure_factor = 1.01_dp
    pc%var%equilibrium_time = huge(1.0_dp)

    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    maintenance_enabled = pc%wrk%robust_stepper_initialized .and. &
                          pc%wrk%nsteps_total == 0 .and. &
                          pc%var%top_atmos /= top_before .and. &
                          abs(pc%wrk%pressure(pc%var%nz)/target_pressure-1.0_dp) < 2.0e-5_dp
    if (.not.maintenance_enabled) then
      print *, 'Robust initialization did not preflight the TOA pressure'
      stop 1
    endif

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_toa_pressure_maintenance()
    type(EvoAtmosphere) :: pc, pc_failure
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp) :: target_pressure, top_before, t_before
    logical :: give_up, converged

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Start inside the band so this test exercises runtime maintenance after
    ! initialization rather than the initialization preflight itself.
    target_pressure = pc%wrk%pressure(pc%var%nz)
    top_before = pc%var%top_atmos
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc%var%toa_pressure_maintenance%pressure_factor = 1.01_dp
    pc%var%equilibrium_time = -1.0_dp
    t_before = pc%wrk%tn

    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    target_pressure = 0.95_dp*pc%wrk%pressure(pc%var%nz)
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    call pc%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged .or. &
        pc%wrk%nsteps_total /= 1 .or. pc%wrk%nsteps /= 0 .or. &
        pc%wrk%tn <= t_before .or. pc%var%top_atmos == top_before .or. &
        .not.pc%wrk%robust_stepper_initialized .or. &
        .not.pc%var%press_temp_edd_profile%enabled .or. &
        abs(pc%wrk%pressure(pc%var%nz)/target_pressure-1.0_dp) > 2.0e-5_dp) then
      print *, 'Successful TOA maintenance did not restart and retarget the robust stepper'
        stop 1
    endif

    ! Once the pressure is back within the multiplicative band, chemistry can
    ! converge on the following step without another regrid.
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. .not.converged .or. &
        pc%wrk%nsteps_total /= 2 .or. pc%wrk%nsteps /= 1) then
      if (allocated(err)) print *, trim(err)
      print *, 'TOA maintenance did not gate convergence correctly after regridding'
      stop 1
    endif

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! A bounded maintenance failure permits the configured number of failed
    ! attempts, then reports the underlying bracketing error visibly.
    pc_failure = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc_failure%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc_failure%var%toa_pressure_maintenance%enabled = .true.
    ! Keep initialization inside the band; move the target out of reach only
    ! after the robust session has started so runtime failure handling is tested.
    pc_failure%var%toa_pressure_maintenance%target_pressure = &
         pc_failure%wrk%pressure(pc_failure%var%nz)
    pc_failure%var%max_resync_failures = 1
    pc_failure%var%equilibrium_time = -1.0_dp
    call pc_failure%initialize_robust_stepper(pc_failure%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc_failure%var%toa_pressure_maintenance%target_pressure = 1.0e100_dp
    call pc_failure%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. converged .or. &
        pc_failure%wrk%n_resync_failures /= 1 .or. &
        .not.pc_failure%wrk%robust_stepper_initialized) then
      if (allocated(err)) print *, trim(err)
      print *, 'A recoverable TOA-maintenance failure was handled incorrectly'
      stop 1
    endif
    call pc_failure%robust_step(give_up, converged, err)
    if (.not.allocated(err)) then
      print *, 'TOA-maintenance failure limit was not enforced visibly'
      stop 1
    endif
    if (index(err, 'failure limit exceeded') == 0 .or. &
        pc_failure%wrk%n_resync_failures /= 2 .or. &
        .not.pc_failure%wrk%robust_stepper_initialized) then
      if (allocated(err)) print *, trim(err)
      print *, 'TOA-maintenance failure limit was not enforced visibly'
      stop 1
    endif
    deallocate(err)
    call pc_failure%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_toa_pressure_maintenance_policy()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp) :: target_pressure, top_before, t_before
    logical :: give_up, converged

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! A target at twice the current pressure is still inside the default
    ! factor-three band, so a chemically converged step must not regrid.
    target_pressure = 2.0_dp*pc%wrk%pressure(pc%var%nz)
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc%var%equilibrium_time = -1.0_dp
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. .not.converged .or. &
        pc%wrk%nsteps_total /= 1 .or. &
        pc%wrk%nsteps /= 1) then
      if (allocated(err)) print *, trim(err)
      print *, 'TOA pressure inside the factor band triggered an update'
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! An ordinary mismatch should not trigger an immediate update. It should
    ! be corrected after chemistry converges or the current segment ends.
    target_pressure = pc%wrk%pressure(pc%var%nz)
    top_before = pc%var%top_atmos
    t_before = pc%wrk%tn
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc%var%toa_pressure_maintenance%pressure_factor = 1.01_dp
    pc%var%nsteps_before_conv_check = 1
    pc%var%nsteps_before_reinit = 2
    pc%var%equilibrium_time = huge(1.0_dp)
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    target_pressure = 0.95_dp*pc%wrk%pressure(pc%var%nz)
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure

    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. converged .or. &
        pc%wrk%nsteps_total /= 1 .or. pc%wrk%nsteps /= 1 .or. &
        pc%var%top_atmos /= top_before) then
      if (allocated(err)) print *, trim(err)
      print *, 'Ordinary TOA mismatch triggered an immediate update'
      stop 1
    endif

    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. converged .or. &
        pc%wrk%nsteps_total /= 2 .or. &
        pc%wrk%nsteps /= 0 .or. &
        pc%wrk%tn <= t_before .or. pc%var%top_atmos == top_before) then
      if (allocated(err)) print *, trim(err)
      print *, 'Ordinary TOA mismatch was not corrected at segment restart'
      stop 1
    endif

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    pc = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! An extreme mismatch is corrected on the first accepted step, before
    ! chemistry convergence or the ordinary segment restart is due.
    target_pressure = pc%wrk%pressure(pc%var%nz)
    top_before = pc%var%top_atmos
    pc%var%toa_pressure_maintenance%enabled = .true.
    pc%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc%var%toa_pressure_maintenance%pressure_factor = 1.01_dp
    pc%var%toa_pressure_maintenance%extreme_pressure_factor = 1.1_dp
    pc%var%equilibrium_time = huge(1.0_dp)
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc%var%toa_pressure_maintenance%target_pressure = &
         0.8_dp*pc%wrk%pressure(pc%var%nz)
    call pc%robust_step(give_up, converged, err)
    if (allocated(err) .or. give_up .or. converged .or. &
        pc%wrk%nsteps_total /= 1 .or. pc%wrk%nsteps /= 0 .or. &
        pc%var%top_atmos == top_before .or. &
        abs(pc%wrk%pressure(pc%var%nz)/ &
            pc%var%toa_pressure_maintenance%target_pressure-1.0_dp) > 2.0e-5_dp) then
      if (allocated(err)) print *, trim(err)
      print *, 'Extreme TOA mismatch was not corrected immediately'
      stop 1
    endif

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine check_repeated_grid_state(model)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(EvoAtmosphere), intent(in) :: model

    if (.not.all(ieee_is_finite(model%var%z)) .or. &
        .not.all(ieee_is_finite(model%wrk%usol)) .or. &
        .not.all(ieee_is_finite(model%wrk%pressure)) .or. &
        any(model%var%dz <= 0.0_dp) .or. &
        any(model%wrk%pressure <= 0.0_dp) .or. &
        any(sum(model%wrk%usol(model%dat%ng_1:,:),dim=1) <= 0.0_dp)) then
      print *, 'Repeated vertical regridding produced an invalid atmosphere'
      stop 1
    endif

  end subroutine

  subroutine test_update_vertical_grid_pressure()
    type(EvoAtmosphere) :: reference_high, reference_low
    type(EvoAtmosphere) :: pc_endpoint, pc_high, pc_low, pc_failure
    character(:), allocatable :: err
    real(dp), allocatable :: z_before(:), usol_before(:,:)
    real(dp) :: top_initial, top_high, top_low
    real(dp) :: pressure_initial, pressure_high, pressure_low

    reference_high = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    top_initial = reference_high%var%top_atmos
    top_high = 1.40_dp*top_initial
    call reference_high%update_vertical_grid(TOA_alt=top_high, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pressure_high = reference_high%wrk%pressure(reference_high%var%nz)

    reference_low = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    top_low = 0.80_dp*top_initial
    call reference_low%update_vertical_grid(TOA_alt=top_low, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pressure_low = reference_low%wrk%pressure(reference_low%var%nz)
    if (pressure_high >= pressure_low) then
      print *, 'Reference TOA pressure was not monotonic with model-top altitude'
      stop 1
    endif

    pc_endpoint = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pressure_initial = pc_endpoint%wrk%pressure(pc_endpoint%var%nz)
    call pc_endpoint%update_vertical_grid(TOA_pressure=pressure_initial, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call check_pressure_target(pc_endpoint, top_initial, pressure_initial, 'endpoint')

    pc_high = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc_high%update_vertical_grid(TOA_pressure=pressure_high, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call check_pressure_target(pc_high, top_high, pressure_high, 'raised top')

    pc_low = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc_low%update_vertical_grid(TOA_pressure=pressure_low, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call check_pressure_target(pc_low, top_low, pressure_low, 'lowered top')

    pc_failure = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    z_before = pc_failure%var%z
    usol_before = pc_failure%wrk%usol
    call pc_failure%update_vertical_grid(TOA_pressure=1.0e100_dp, err=err)
    if (.not.allocated(err)) then
      print *, 'An unreachable TOA pressure was accepted'
      stop 1
    endif
    if (index(err,'maximum reachable pressure') == 0 .or. &
        any(pc_failure%var%z /= z_before) .or. &
        any(pc_failure%wrk%usol /= usol_before)) then
      print *, 'Failed TOA-pressure bracketing was unclear or changed model state'
      stop 1
    endif
    deallocate(err)

  end subroutine

  function make_pressure_test_model(err) result(pc)
    character(:), allocatable, intent(out) :: err
    type(EvoAtmosphere) :: pc

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, err)
  end function

  subroutine check_pressure_target(pc, expected_top, target_pressure, label)
    type(EvoAtmosphere), intent(in) :: pc
    real(dp), intent(in) :: expected_top, target_pressure
    character(*), intent(in) :: label

    real(dp) :: pressure_result

    pressure_result = pc%wrk%pressure(pc%var%nz)
    if (abs(pc%var%top_atmos/expected_top-1.0_dp) > 2.0e-8_dp .or. &
        abs(log10(pressure_result/target_pressure)) > 2.0e-8_dp) then
      print *, 'Bracketed TOA-pressure solve missed the ',trim(label),' target'
      stop 1
    endif
  end subroutine

  subroutine test_update_vertical_grid_particles()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: particle_mix_top(:), particle_radius_top(:)
    real(dp) :: top_before, z_top, density_top, density_layer
    integer :: i, first_extended

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    top_before = pc%var%top_atmos
    z_top = pc%var%z(pc%var%nz)
    density_top = sum(pc%wrk%usol(pc%dat%ng_1:,pc%var%nz))
    particle_mix_top = pc%wrk%usol(1:pc%dat%npq,pc%var%nz)/density_top
    particle_radius_top = pc%var%particle_radius(:,pc%var%nz)

    call pc%update_vertical_grid(TOA_alt=1.20_dp*top_before, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    first_extended = findloc(pc%var%z > z_top, .true., dim=1)
    if (first_extended == 0) then
      print *, 'Particle regrid test did not extend beyond the old top center'
      stop 1
    endif
    do i = first_extended,pc%var%nz
      density_layer = sum(pc%wrk%usol(pc%dat%ng_1:,i))
      if (maxval(abs(pc%wrk%usol(1:pc%dat%npq,i)/density_layer- &
                     particle_mix_top)) > 1.0e-12_dp .or. &
          maxval(abs(pc%var%particle_radius(:,i)/particle_radius_top-1.0_dp)) > &
          1.0e-12_dp) then
        print *, 'Particle abundance or radius was not constant above the old model top'
        stop 1
      endif
    enddo

  end subroutine

  subroutine test_update_vertical_grid_atomicity()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: z_before(:), usol_before(:,:), temperature_before(:)
    real(dp), allocatable :: particle_radius_before(:,:), particle_radius_valid(:,:)
    real(dp) :: top_before, surface_pressure_before, tn, tn_before
    integer :: nsteps_before
    integer :: i, optical_particle

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    optical_particle = 0
    do i = 1,pc%dat%np
      if (pc%dat%part_xs_file(i)%ThereIsData) then
        optical_particle = i
        exit
      endif
    enddo
    if (optical_particle == 0) then
      print *, 'Atomic regrid test requires a particle with optical data'
      stop 1
    endif

    ! Keep a valid copy so the active stepper can be checked after the
    ! intentionally invalid candidate input has been tested.
    particle_radius_valid = pc%var%particle_radius

    ! Optical cross-section data require radii strictly inside their tabulated
    ! interval. Use a clearly out-of-range value after CVODE is active.
    pc%var%particle_radius(optical_particle,pc%var%nz) = &
        0.5_dp*pc%dat%part_xs_file(optical_particle)%radii(1)
    top_before = pc%var%top_atmos
    surface_pressure_before = pc%wrk%surface_pressure
    z_before = pc%var%z
    usol_before = pc%wrk%usol
    temperature_before = pc%var%temperature
    particle_radius_before = pc%var%particle_radius
    tn_before = pc%wrk%tn
    nsteps_before = pc%wrk%nsteps
    call pc%update_vertical_grid(TOA_alt=1.20_dp*top_before, err=err)
    if (.not.allocated(err)) then
      print *, 'Invalid candidate optical properties were accepted during regridding'
      stop 1
    endif
    deallocate(err)
    if (pc%var%top_atmos /= top_before .or. &
        pc%wrk%surface_pressure /= surface_pressure_before .or. &
        any(pc%var%z /= z_before) .or. any(pc%wrk%usol /= usol_before) .or. &
        any(pc%var%temperature /= temperature_before) .or. &
        any(pc%var%particle_radius /= particle_radius_before) .or. &
        pc%wrk%tn /= tn_before .or. pc%wrk%nsteps /= nsteps_before) then
      print *, 'Failed candidate preparation changed committed model state'
      stop 1
    endif

    ! Directly changing a live radius is outside the normal public API and
    ! makes the model invalid independently of the failed update. Restore the
    ! valid pre-injection state before checking that CVODE itself survived.
    pc%var%particle_radius = particle_radius_valid
    tn = pc%step(err)
    if (allocated(err) .or. tn <= 0.0_dp) then
      if (allocated(err)) print *, trim(err)
      print *, 'Failed regridding did not preserve the active stepper'
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_set_press_temp_edd_nonmonotonic()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp), allocatable :: temperature_before(:), edd_before(:)

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Construct a deterministic actual-pressure inversion between the bottom
    ! two layers. Constant input temperature makes pressure proportional to
    ! gas density in actual-pressure mode.
    pc%wrk%usol(:,2) = 2.0_dp*pc%wrk%usol(:,1)
    P = [1.0e7_dp, 1.0_dp]
    T = [200.0_dp, 200.0_dp]
    edd = [1.0e7_dp, 1.0e7_dp]
    allocate(temperature_before(pc%var%nz), edd_before(pc%var%nz))
    temperature_before = pc%var%temperature
    edd_before = pc%var%edd

    ! A positive tropopause pressure is invalid when gas rainout is disabled.
    call pc%set_press_temp_edd(P, T, edd, 1.0e5_dp, &
                               hydro_pressure=.false., err=err)
    if (.not.allocated(err)) then
      print *, 'A tropopause was accepted while gas rainout was disabled'
      stop 1
    endif
    if (index(err, 'only be supplied when gas rainout is enabled') == 0) then
      print *, 'Disabled-rainout tropopause returned an unclear error'
      stop 1
    endif
    deallocate(err)

    ! With rainout enabled, the same input must still reject nonmonotonic
    ! actual pressure because the tropopause altitude would be ambiguous.
    pc%dat%gas_rainout = .true.
    call pc%set_press_temp_edd(P, T, edd, 1.0e5_dp, &
                               hydro_pressure=.false., err=err)
    if (.not.allocated(err)) then
      print *, 'A tropopause was mapped through nonmonotonic actual pressure'
      stop 1
    endif
    if (index(err, 'actual pressure is not strictly decreasing between layers 1 and 2') == 0) then
      print *, 'Nonmonotonic actual pressure returned an unclear error'
      stop 1
    endif
    if (any(pc%var%temperature /= temperature_before) .or. &
        any(pc%var%edd /= edd_before)) then
      print *, 'Failed pressure-profile mapping changed model state'
      stop 1
    endif
    deallocate(err)

  end subroutine

  subroutine test_robust_stepper_limits()
    use iso_c_binding, only: c_associated
    use fcvode_mod, only: FCVodeFree
    type(EvoAtmosphere) :: pc_errors, pc_steps, pc_converged
    character(:), allocatable :: err
    logical :: give_up, converged
    real(dp) :: P(2), T(2), edd(2), target_pressure, top_before

    pc_errors = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                              test_file('test_settings_minimal.yaml'), &
                              test_file('sun.txt'), &
                              test_file('atmosphere.txt'), &
                              data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! A limit of one permits one recovery restart and gives up on the next
    ! failed step. Forced missing CVODE memory makes both failures immediate.
    pc_errors%var%nerrors_before_giveup = 1
    call pc_errors%initialize_robust_stepper(pc_errors%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call FCVodeFree(pc_errors%wrk%sun%cvode_mem)
    call pc_errors%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged .or. pc_errors%wrk%nerrors_total /= 1 .or. &
        .not.pc_errors%wrk%robust_stepper_initialized .or. &
        .not.c_associated(pc_errors%wrk%sun%cvode_mem)) then
      print *, 'robust error limit did not permit exactly one recovery'
      stop 1
    endif
    call FCVodeFree(pc_errors%wrk%sun%cvode_mem)
    call pc_errors%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.give_up .or. converged .or. &
        pc_errors%wrk%nerrors_total /= 2 .or. &
        pc_errors%wrk%robust_stepper_initialized .or. &
        c_associated(pc_errors%wrk%sun%cvode_mem)) then
      print *, 'robust error limit did not terminate on the next failure'
      stop 1
    endif

    pc_steps = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                             test_file('test_settings_minimal.yaml'), &
                             test_file('sun.txt'), &
                             test_file('atmosphere.txt'), &
                             data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! The accepted-step ceiling is exact and is checked before an otherwise
    ! coincident scheduled restart.
    pc_steps%var%nsteps_before_conv_check = 0
    pc_steps%var%nsteps_before_reinit = 1
    pc_steps%var%nsteps_before_giveup = 1
    pc_steps%var%equilibrium_time = huge(1.0_dp)
    call pc_steps%initialize_robust_stepper(pc_steps%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc_steps%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.give_up .or. converged .or. &
        pc_steps%wrk%nsteps_total /= 1 .or. pc_steps%wrk%nsteps /= 1) then
      print *, 'robust accepted-step limit was not exact'
      stop 1
    endif

    call pc_steps%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    pc_converged = make_pressure_test_model(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    P = [2.0_dp*pc_converged%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc_converged%wrk%pressure_hydro(pc_converged%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]
    call pc_converged%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! A zero allowance gives up when chemistry converges but the ordinary
    ! TOA mismatch still requires a successful resync.
    target_pressure = pc_converged%wrk%pressure(pc_converged%var%nz)
    top_before = pc_converged%var%top_atmos
    pc_converged%var%toa_pressure_maintenance%enabled = .true.
    pc_converged%var%toa_pressure_maintenance%target_pressure = target_pressure
    pc_converged%var%toa_pressure_maintenance%pressure_factor = 1.01_dp
    pc_converged%var%nconverged_but_restarted_limit = 0
    pc_converged%var%equilibrium_time = -1.0_dp
    call pc_converged%initialize_robust_stepper(pc_converged%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc_converged%var%toa_pressure_maintenance%target_pressure = &
         0.95_dp*pc_converged%wrk%pressure(pc_converged%var%nz)
    call pc_converged%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.give_up .or. converged .or. &
        pc_converged%wrk%nsteps_total /= 1 .or. &
        pc_converged%wrk%nconverged_but_restarted /= 0 .or. &
        pc_converged%var%top_atmos /= top_before) then
      print *, 'converged-but-restarted limit was not enforced'
      stop 1
    endif

    ! Extreme drift must obey the same zero allowance, without a grid update.
    pc_converged%var%toa_pressure_maintenance%target_pressure = &
         pc_converged%wrk%pressure(pc_converged%var%nz)/100.0_dp
    call pc_converged%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.give_up .or. converged .or. &
        pc_converged%wrk%nconverged_but_restarted /= 0 .or. &
        pc_converged%var%top_atmos /= top_before) then
      print *, 'Extreme mismatch bypassed the zero convergence-restart limit'
      stop 1
    endif

    ! A successful extreme resync consumes one allowance when chemistry is
    ! converged. Another extreme mismatch must then stop before resyncing.
    pc_converged%var%nconverged_but_restarted_limit = 1
    pc_converged%var%toa_pressure_maintenance%extreme_pressure_factor = 1.02_dp
    pc_converged%var%toa_pressure_maintenance%target_pressure = &
         0.95_dp*pc_converged%wrk%pressure(pc_converged%var%nz)
    call pc_converged%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged .or. pc_converged%wrk%nconverged_but_restarted /= 1 .or. &
        pc_converged%wrk%nsteps /= 0 .or. pc_converged%var%top_atmos == top_before) then
      print *, 'Successful extreme resync did not consume the convergence-restart allowance'
      stop 1
    endif
    top_before = pc_converged%var%top_atmos
    pc_converged%var%toa_pressure_maintenance%target_pressure = &
         0.95_dp*pc_converged%wrk%pressure(pc_converged%var%nz)
    call pc_converged%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.give_up .or. converged .or. pc_converged%wrk%nconverged_but_restarted /= 1 .or. &
        pc_converged%var%top_atmos /= top_before) then
      print *, 'Extreme resync exceeded the convergence-restart allowance'
      stop 1
    endif

    call pc_converged%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_robust_stepper_initialization()
    use iso_c_binding, only: c_associated
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: usol_wrong(:,:)
    logical :: give_up, converged
    integer :: max_order_original
    real(dp) :: reinit_min_density_original

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Predictable validation failures must not disturb an existing ordinary
    ! stepper or claim that a robust session was initialized.
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    pc%var%nerrors_before_giveup = 0
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'invalid robust error limit was accepted'
      stop 1
    endif
    if (.not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'robust-setting validation destroyed the existing stepper'
      stop 1
    endif
    if (pc%wrk%robust_stepper_initialized) then
      print *, 'failed robust validation initialized a robust session'
      stop 1
    endif
    deallocate(err)
    pc%var%nerrors_before_giveup = 10

    pc%var%max_resync_failures = -1
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'negative shared resynchronization failure limit was accepted'
      stop 1
    endif
    if (.not.c_associated(pc%wrk%sun%cvode_mem) .or. pc%wrk%robust_stepper_initialized) then
      print *, 'resynchronization limit validation changed the existing stepper'
      stop 1
    endif
    deallocate(err)
    pc%var%max_resync_failures = 0

    pc%var%nsteps_before_conv_check = pc%var%nsteps_before_reinit
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'invalid robust convergence interval was accepted'
      stop 1
    endif
    if (.not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'robust-interval validation destroyed the existing stepper'
      stop 1
    endif
    deallocate(err)
    pc%var%nsteps_before_conv_check = 300

    reinit_min_density_original = pc%var%reinit_min_density
    pc%var%reinit_min_density = ieee_value(0.0_dp, ieee_quiet_nan)
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'nonfinite robust clipping density was accepted'
      stop 1
    endif
    if (.not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'robust-density validation destroyed the existing stepper'
      stop 1
    endif
    deallocate(err)
    pc%var%reinit_min_density = reinit_min_density_original

    allocate(usol_wrong(pc%dat%nq-1,pc%var%nz))
    call pc%initialize_robust_stepper(usol_wrong, err)
    if (.not.allocated(err)) then
      print *, 'wrong-sized robust initial state was accepted'
      stop 1
    endif
    if (.not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'robust dimension validation destroyed the existing stepper'
      stop 1
    endif
    deallocate(err)

    ! A successful robust initialization commits state and counters together.
    pc%wrk%nsteps_total = 5
    pc%wrk%nerrors_total = 6
    pc%wrk%nconverged_but_restarted = 4
    pc%wrk%n_resync_failures = 3
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not.pc%wrk%robust_stepper_initialized .or. &
        pc%wrk%nsteps_total /= 0 .or. pc%wrk%nerrors_total /= 0 .or. &
        pc%wrk%nconverged_but_restarted /= 0 .or. &
        pc%wrk%n_resync_failures /= 0) then
      print *, 'robust initialization did not commit its state and counters'
      stop 1
    endif
    if (pc%wrk%nsteps /= 0 .or. pc%wrk%tn /= 0.0_dp .or. &
        pc%wrk%t_history(1) /= 0.0_dp) then
      print *, 'public robust initialization did not begin at time zero'
      stop 1
    endif

    ! A rejected ordinary initialization retains the robust session, while a
    ! successful ordinary initialization explicitly replaces it.
    call pc%initialize_stepper(usol_wrong, err)
    if (.not.allocated(err)) then
      print *, 'wrong-sized ordinary initial state was accepted'
      stop 1
    endif
    if (.not.pc%wrk%robust_stepper_initialized .or. &
        .not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'rejected ordinary initialization changed the robust session'
      stop 1
    endif
    deallocate(err)
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%wrk%robust_stepper_initialized) then
      print *, 'ordinary initialization retained stale robust-session state'
      stop 1
    endif
    call pc%robust_step(give_up, converged, err)
    if (.not.allocated(err)) then
      print *, 'robust_step accepted an ordinary stepper'
      stop 1
    endif
    deallocate(err)

    ! An unexpected CVODE setup failure must clean up all partial resources
    ! and must not reset robust counters as if initialization had succeeded.
    pc%wrk%nsteps_total = 7
    pc%wrk%nerrors_total = 8
    max_order_original = pc%var%max_order
    pc%var%max_order = 0
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (.not.allocated(err)) then
      print *, 'invalid CVODE maximum order did not fail setup'
      stop 1
    endif
    if (c_associated(pc%wrk%sun%cvode_mem) .or. &
        allocated(pc%wrk%sun%yvec) .or. allocated(pc%wrk%sun%abstol) .or. &
        associated(pc%wrk%sun%sunvec_y) .or. &
        associated(pc%wrk%sun%abstol_nvec) .or. &
        associated(pc%wrk%sun%sunmat) .or. associated(pc%wrk%sun%sunlin)) then
      print *, 'failed CVODE setup retained partial resources'
      stop 1
    endif
    if (pc%wrk%robust_stepper_initialized .or. &
        pc%wrk%nsteps_total /= 7 .or. pc%wrk%nerrors_total /= 8) then
      print *, 'failed CVODE setup committed robust-session state'
      stop 1
    endif
    deallocate(err)
    pc%var%max_order = max_order_original

    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%wrk%robust_stepper_initialized) then
      print *, 'destroy_stepper retained robust-session state'
      stop 1
    endif

  end subroutine

  subroutine test_robust_stepper_restarts()
    use iso_c_binding, only: c_associated, c_ptr
    use fcvode_mod, only: FCVodeFree
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    logical :: give_up, converged
    real(dp) :: restart_time
    type(c_ptr) :: cvode_mem_before

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Force a scheduled restart after one accepted step. The CVODE allocation
    ! should be reused, while local CVODE/history counters reset at the same
    ! nonzero logical integration time.
    pc%var%nsteps_before_conv_check = 0
    pc%var%nsteps_before_reinit = 1
    call pc%initialize_robust_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    cvode_mem_before = pc%wrk%sun%cvode_mem
    call pc%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged) then
      print *, 'scheduled robust restart returned a terminal result'
      stop 1
    endif
    if (.not.c_associated(cvode_mem_before, pc%wrk%sun%cvode_mem)) then
      print *, 'scheduled robust restart rebuilt compatible CVODE memory'
      stop 1
    endif
    if (pc%wrk%nsteps /= 0 .or. pc%wrk%nsteps_total /= 1 .or. &
        pc%wrk%nerrors_total /= 0 .or. pc%wrk%t_history(1) <= 0.0_dp .or. &
        pc%wrk%tn /= pc%wrk%t_history(1)) then
      print *, 'scheduled robust restart did not preserve time and total counters'
      stop 1
    endif

    ! The first step after a nonzero-time ReInit must retain the forward
    ! direction. Keeping the one-step threshold also exercises a second ReInit.
    restart_time = pc%wrk%t_history(1)
    call pc%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged .or. pc%wrk%nerrors_total /= 0 .or. &
        pc%wrk%nsteps_total /= 2 .or. pc%wrk%t_history(1) <= restart_time) then
      print *, 'first step after scheduled robust restart did not advance'
      stop 1
    endif

    ! A missing CVODE object forces the same recovery path to reconstruct all
    ! infrastructure from the last committed state. Recovery itself must not
    ! run convergence checks, even when the committed time exceeds the limit.
    restart_time = pc%wrk%t_history(1)
    pc%var%nsteps_before_reinit = 1000
    pc%var%equilibrium_time = 0.0_dp
    call FCVodeFree(pc%wrk%sun%cvode_mem)
    call pc%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged) then
      print *, 'robust recovery used failed-step convergence state'
      stop 1
    endif
    if (.not.pc%wrk%robust_stepper_initialized .or. &
        .not.c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'robust recovery did not reconstruct missing CVODE memory'
      stop 1
    endif
    if (pc%wrk%nsteps /= 0 .or. pc%wrk%nsteps_total /= 2 .or. &
        pc%wrk%nerrors_total /= 1 .or. pc%wrk%tn /= restart_time .or. &
        pc%wrk%t_history(1) /= restart_time) then
      print *, 'robust recovery changed committed time or counters'
      stop 1
    endif
    ! Full reconstruction at nonzero time must permit the next forward step.
    pc%var%equilibrium_time = huge(1.0_dp)
    call pc%robust_step(give_up, converged, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (give_up .or. converged .or. pc%wrk%nerrors_total /= 1 .or. &
        pc%wrk%nsteps_total /= 3 .or. pc%wrk%t_history(1) <= restart_time) then
      print *, 'first step after robust fallback reconstruction did not advance'
      stop 1
    endif

    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_initialize_atmosphere_z()
    use iso_c_binding, only: c_associated
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    integer, parameter :: nprofile = 3
    real(dp), parameter :: surface_pressure = 1.0e6_dp
    real(dp), parameter :: fixed_H2_density = 2.5e15_dp
    real(dp) :: z(nprofile), temperature(nprofile), edd(nprofile)
    real(dp), allocatable :: mix(:,:), particle_radius(:,:)
    real(dp), allocatable :: temperature_before(:)
    real(dp) :: profile_pressure(2), profile_temperature(2), profile_edd(2)
    real(dp) :: fraction, expected_temperature, expected_log10edd
    integer :: i, ind_H2

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    allocate(mix(pc%dat%nq,nprofile))
    allocate(particle_radius(pc%dat%npq,nprofile))
    do i = 1,nprofile
      mix(:,i) = pc%wrk%mix(1:pc%dat%nq,1)
    enddo

    z = [0.0_dp, 5.0e6_dp, 1.0e7_dp]
    temperature = [300.0_dp, 240.0_dp, 180.0_dp]
    edd = [1.0e5_dp, 1.0e6_dp, 1.0e7_dp]

    ! A failed replacement must retain both atmospheric and CVODE state.
    profile_pressure = [2.0_dp*maxval(pc%wrk%pressure_hydro), &
                        0.5_dp*minval(pc%wrk%pressure_hydro)]
    profile_temperature = [290.0_dp, 180.0_dp]
    profile_edd = [1.0e5_dp, 1.0e7_dp]
    call pc%set_press_temp_edd_profile(profile_pressure, profile_temperature, &
                                       profile_edd, maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    temperature_before = pc%var%temperature
    z(1) = 1.0_dp
    call pc%initialize_atmosphere_z(z, temperature, edd, surface_pressure, &
                                    mix, particle_radius, err)
    if (.not. allocated(err)) then
      print *, 'invalid altitude initialization did not return an error'
      stop 1
    endif
    if (any(pc%var%temperature /= temperature_before)) then
      print *, 'failed altitude initialization changed atmospheric state'
      stop 1
    endif
    if (.not. c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'failed altitude initialization destroyed the active stepper'
      stop 1
    endif
    if (.not. pc%var%press_temp_edd_profile%enabled) then
      print *, 'failed altitude initialization changed the persistent profile'
      stop 1
    endif

    ! Fixed lower boundary conditions override the supplied bottom mixing
    ! ratio and are reflected in both prepared and canonical initial state.
    deallocate(err)
    call pc%set_lower_bc('H2', 'den', den=fixed_H2_density, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    ind_H2 = findloc(pc%dat%species_names(1:pc%dat%nq), 'H2', 1)
    z(1) = 0.0_dp
    call pc%initialize_atmosphere_z(z, temperature, edd, surface_pressure, &
                                    mix, particle_radius, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    if (.not. pc%atmosphere_initialized) then
      print *, 'altitude initialization did not set lifecycle state'
      stop 1
    endif
    if (c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'successful altitude initialization retained stale CVODE state'
      stop 1
    endif
    if (pc%var%top_atmos /= z(nprofile)) then
      print *, 'altitude initialization did not set the model top'
      stop 1
    endif
    if (pc%var%press_temp_edd_profile%enabled) then
      print *, 'altitude initialization retained a pressure-based profile'
      stop 1
    endif
    if (pc%wrk%usol(ind_H2,1) /= fixed_H2_density) then
      print *, 'altitude initialization did not apply the fixed-density boundary condition'
      stop 1
    endif
    if (any(pc%wrk%pressure_hydro <= 0.0_dp) .or. any(pc%wrk%density_hydro <= 0.0_dp)) then
      print *, 'altitude initialization produced invalid hydrostatic state'
      stop 1
    endif

    do i = 1,pc%var%nz
      fraction = pc%var%z(i)/z(nprofile)
      expected_temperature = temperature(1) + fraction*(temperature(nprofile)-temperature(1))
      expected_log10edd = log10(edd(1)) + fraction*(log10(edd(nprofile))-log10(edd(1)))
      if (abs(pc%var%temperature(i)-expected_temperature) > 1.0e-10_dp) then
        print *, 'altitude initialization mapped temperature incorrectly'
        stop 1
      endif
      if (abs(log10(pc%var%edd(i))-expected_log10edd) > 1.0e-10_dp) then
        print *, 'altitude initialization mapped eddy diffusion incorrectly'
        stop 1
      endif
    enddo

    call test_initialize_atmosphere_z_particles(z, temperature, edd, surface_pressure)
  end subroutine

  subroutine test_initialize_atmosphere_p()
    use iso_c_binding, only: c_associated
    use photochem_enum, only: PeriodicPressTempEdd
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    integer, parameter :: nprofile = 4
    real(dp) :: pressure(nprofile), pressure_bad(nprofile)
    real(dp) :: temperature(nprofile), edd(nprofile)
    real(dp), allocatable :: mix(:,:), particle_radius(:,:)
    real(dp), allocatable :: temperature_before(:)
    real(dp) :: top_before, target_pressure
    integer :: i

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    pressure = [1.0e6_dp, 1.0e5_dp, 1.0e4_dp, 1.0e2_dp]
    temperature = [300.0_dp, 260.0_dp, 220.0_dp, 180.0_dp]
    edd = [1.0e5_dp, 3.0e5_dp, 1.0e6_dp, 1.0e7_dp]
    allocate(mix(pc%dat%nq,nprofile))
    allocate(particle_radius(pc%dat%npq,nprofile))
    do i = 1,nprofile
      mix(:,i) = pc%wrk%mix(1:pc%dat%nq,1)
    enddo

    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, persistent=.true., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%atmosphere_initialized .or. pc%var%top_atmos <= 0.0_dp .or. &
        pc%var%bottom_atmos /= 0.0_dp) then
      print *, 'pressure initialization produced an invalid model domain'
      stop 1
    endif
    if (any(pc%wrk%pressure_hydro(2:) >= &
            pc%wrk%pressure_hydro(:pc%var%nz-1))) then
      print *, 'pressure initialization did not produce decreasing hydrostatic pressure'
      stop 1
    endif
    if (pc%wrk%pressure_hydro(1) >= pressure(1) .or. &
        pc%wrk%pressure_hydro(pc%var%nz) <= pressure(nprofile)) then
      print *, 'pressure initialization did not treat input endpoints as domain boundaries'
      stop 1
    endif
    if (.not. pc%var%press_temp_edd_profile%enabled .or. &
        any(pc%var%press_temp_edd_profile%pressure /= pressure) .or. &
        any(pc%var%press_temp_edd_profile%temperature /= temperature) .or. &
        any(pc%var%press_temp_edd_profile%edd /= edd)) then
      print *, 'pressure initialization did not retain the persistent profile'
      stop 1
    endif
    if (.not.pc%var%toa_pressure_maintenance%enabled .or. &
        abs(pc%var%toa_pressure_maintenance%target_pressure - 0.1_dp) > 1.0e-15_dp) then
      print *, 'persistent pressure initialization did not enable default TOA maintenance'
      stop 1
    endif

    ! The initializer exposes the same maintenance controls as the persistent
    ! profile setter, while retaining the profile itself when maintenance is
    ! explicitly disabled.
    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, persistent=.true., &
                                    mode=PeriodicPressTempEdd, hydro_pressure=.false., &
                                    maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%var%press_temp_edd_profile%enabled .or. &
        pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%press_temp_edd_profile%mode /= PeriodicPressTempEdd .or. &
        pc%var%press_temp_edd_profile%hydro_pressure) then
      print *, 'persistent initializer did not honor maintenance disablement'
      stop 1
    endif
    target_pressure = 0.25_dp
    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, persistent=.true., &
                                    maintain_toa_pressure=.true., &
                                    target_pressure=target_pressure, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%var%toa_pressure_maintenance%enabled .or. &
        pc%var%toa_pressure_maintenance%target_pressure /= target_pressure) then
      print *, 'persistent initializer did not retain custom TOA target'
      stop 1
    endif
    pc%var%toa_pressure_maintenance%enabled = .false.

    ! A failed pressure reinitialization must retain atmospheric, profile, and
    ! CVODE state. Equal adjacent pressure points violate strict ordering.
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    top_before = pc%var%top_atmos
    temperature_before = pc%var%temperature
    pressure_bad = pressure
    pressure_bad(2) = pressure_bad(1)
    call pc%initialize_atmosphere_p(pressure_bad, temperature, edd, mix, &
                                    particle_radius, err=err)
    if (.not. allocated(err)) then
      print *, 'invalid pressure initialization did not return an error'
      stop 1
    endif
    if (pc%var%top_atmos /= top_before .or. &
        any(pc%var%temperature /= temperature_before)) then
      print *, 'failed pressure initialization changed atmospheric state'
      stop 1
    endif
    if (.not. c_associated(pc%wrk%sun%cvode_mem) .or. &
        .not. pc%var%press_temp_edd_profile%enabled) then
      print *, 'failed pressure initialization changed integrator or profile state'
      stop 1
    endif

    ! Persistence is opt-in. A successful default initialization replaces the
    ! profile and invalidates CVODE state associated with the old atmosphere.
    deallocate(err)
    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%press_temp_edd_profile%enabled .or. &
        pc%var%toa_pressure_maintenance%enabled .or. &
        c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'default pressure initialization retained profile or integrator state'
      stop 1
    endif

    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, target_pressure=target_pressure, err=err)
    if (allocated(err)) then
      print *, 'nonpersistent pressure initialization did not ignore a TOA target: '//err
      stop 1
    endif

    call test_initialize_atmosphere_p_particles(pressure, temperature, edd)

  end subroutine

  subroutine test_inferred_initialization_errors()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), parameter :: pressure(3) = [1.0e6_dp, 1.0e4_dp, 1.0e2_dp]
    real(dp), parameter :: temperature(3) = [300.0_dp, 240.0_dp, 180.0_dp]
    real(dp), parameter :: edd(3) = [1.0e5_dp, 1.0e6_dp, 1.0e7_dp]
    real(dp), allocatable :: particle_radius(:,:)

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    allocate(particle_radius(pc%dat%npq,size(pressure)))

    call pc%initialize_atmosphere_p(pressure, temperature, edd, &
                                    particle_radius=particle_radius, err=err)
    if (.not. allocated(err)) then
      print *, 'inferred initialization without fixed-pressure gases was accepted'
      stop 1
    endif
    if (pc%atmosphere_initialized) then
      print *, 'failed inferred initialization changed lifecycle state'
      stop 1
    endif

  end subroutine

  subroutine test_condensable_background_initialization()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    character(len=3), parameter :: dry_species(6) = &
      [character(len=3) :: 'N2', 'O2', 'H2', 'CO2', 'CO', 'N2O']
    real(dp), parameter :: pressure(3) = [1.0e6_dp, 1.0e5_dp, 1.0e4_dp]
    real(dp), parameter :: z(3) = [0.0_dp, 1.0e6_dp, 2.0e6_dp]
    real(dp), parameter :: warm_temperature(3) = [400.0_dp, 400.0_dp, 400.0_dp]
    real(dp), parameter :: warm_temperature_z(3) = [400.0_dp, 380.0_dp, 380.0_dp]
    real(dp), parameter :: cold_upper_temperature(3) = [400.0_dp, 300.0_dp, 280.0_dp]
    real(dp), parameter :: cold_temperature(3) = [300.0_dp, 280.0_dp, 260.0_dp]
    real(dp), parameter :: edd(3) = [1.0e5_dp, 1.0e6_dp, 1.0e7_dp]
    real(dp), allocatable :: particle_radius(:,:)
    real(dp) :: gas_density
    integer :: i, ind_H2O

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('settings.yaml'), test_file('sun.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    do i = 1,size(dry_species)
      call pc%set_lower_bc(trim(dry_species(i)), 'vdep', vdep=0.0_dp, err=err)
      if (allocated(err)) then
        print *, trim(err)
        stop 1
      endif
    enddo
    call pc%set_lower_bc('H2O', 'press', press=1.0e6_dp, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    allocate(particle_radius(pc%dat%npq,size(pressure)))
    call fill_particle_radii(pc, particle_radius)

    ! H2O has a condensed phase in the mechanism, but at 400 K its configured
    ! RH limit permits it to provide the entire gas atmosphere.
    call pc%initialize_atmosphere_p(pressure, warm_temperature, edd, &
                                    particle_radius=particle_radius, err=err)
    if (allocated(err)) then
      print *, 'undersaturated condensable pressure initialization failed: '//trim(err)
      stop 1
    endif
    ind_H2O = findloc(pc%dat%species_names(1:pc%dat%nq), 'H2O', 1)
    gas_density = sum(pc%wrk%usol(pc%dat%ng_1:pc%dat%nq,pc%var%nz))
    if (pc%wrk%usol(ind_H2O,pc%var%nz)/gas_density < 1.0_dp-1.0e-10_dp) then
      print *, 'undersaturated condensable did not form the background atmosphere'
      stop 1
    endif

    call pc%initialize_atmosphere_z(z, warm_temperature_z, edd, 1.0e6_dp, &
                                    particle_radius=particle_radius, err=err)
    if (allocated(err)) then
      print *, 'undersaturated condensable altitude initialization failed: '//trim(err)
      stop 1
    endif

    ! A cold upper level can require a vapor pressure below the hydrostatic
    ! solution. The altitude solve must reject that incompatible profile.
    call pc%initialize_atmosphere_z(z, cold_upper_temperature, edd, 1.0e6_dp, &
                                    particle_radius=particle_radius, err=err)
    if (.not. allocated(err)) then
      print *, 'hydrostatically incompatible condensable atmosphere was accepted'
      stop 1
    endif

    ! The same pure-H2O boundary conditions cannot fill a cold, one-bar
    ! atmosphere once the RH/saturation cap is imposed.
    call pc%initialize_atmosphere_p(pressure, cold_temperature, edd, &
                                    particle_radius=particle_radius, err=err)
    if (.not. allocated(err)) then
      print *, 'condensation-limited incomplete atmosphere was accepted'
      stop 1
    endif
    if (.not. pc%atmosphere_initialized) then
      print *, 'failed condensable initialization changed lifecycle state'
      stop 1
    endif

  end subroutine

  subroutine test_initialization_paths_step()
    type(EvoAtmosphere) :: pc_file, pc_z, pc_p
    character(:), allocatable :: err
    real(dp), parameter :: z_profile(3) = [0.0_dp, 5.0e6_dp, 1.0e7_dp]
    real(dp), parameter :: z_wet_profile(3) = [0.0_dp, 5.0e5_dp, 2.0e6_dp]
    real(dp), parameter :: p_profile(4) = [1.0e6_dp, 1.0e5_dp, 1.0e4_dp, 1.0e2_dp]
    real(dp), parameter :: temperature_z(3) = [300.0_dp, 200.0_dp, 240.0_dp]
    real(dp), parameter :: temperature_z_wet(3) = [360.0_dp, 330.0_dp, 340.0_dp]
    real(dp), parameter :: temperature_p(4) = [300.0_dp, 250.0_dp, 200.0_dp, 240.0_dp]
    real(dp), parameter :: edd_z(3) = [1.0e5_dp, 1.0e6_dp, 1.0e7_dp]
    real(dp), parameter :: edd_p(4) = [1.0e5_dp, 3.0e5_dp, 1.0e6_dp, 1.0e7_dp]
    real(dp), allocatable :: particle_radius_z(:,:), particle_radius_p(:,:)
    real(dp) :: tn

    ! The legacy file path remains part of this smoke test, while the new z and
    ! P paths deliberately begin from static-only models.
    pc_file = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                            test_file('test_settings_minimal.yaml'), &
                            test_file('sun.txt'), &
                            test_file('atmosphere.txt'), &
                            data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call check_initialized_step(pc_file, 'legacy file', tn)

    pc_z = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                         test_file('settings.yaml'), &
                         test_file('sun.txt'), &
                         data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    allocate(particle_radius_z(pc_z%dat%npq,size(z_profile)))
    call fill_particle_radii(pc_z, particle_radius_z)
    call pc_z%initialize_atmosphere_z(z_profile, temperature_z, edd_z, 1.0e6_dp, &
                                      particle_radius=particle_radius_z, err=err)
    if (allocated(err)) then
      print *, 'static-only altitude initialization failed: '//trim(err)
      stop 1
    endif
    call check_inferred_water_cold_trap(pc_z, 'altitude')
    call check_initialized_step(pc_z, 'altitude', tn)

    ! Exercise the nonlinear altitude solve with a warm surface where water is
    ! a substantial part of the initial atmosphere and changes molecular weight.
    call pc_z%initialize_atmosphere_z(z_wet_profile, temperature_z_wet, edd_z, &
                                      1.0e6_dp, particle_radius=particle_radius_z, &
                                      err=err)
    if (allocated(err)) then
      print *, 'water-rich altitude initialization failed: '//trim(err)
      stop 1
    endif
    call check_inferred_water_cold_trap(pc_z, 'water-rich altitude')

    pc_p = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                         test_file('settings.yaml'), &
                         test_file('sun.txt'), &
                         data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    allocate(particle_radius_p(pc_p%dat%npq,size(p_profile)))
    call fill_particle_radii(pc_p, particle_radius_p)
    call pc_p%initialize_atmosphere_p(p_profile, temperature_p, edd_p, &
                                      particle_radius=particle_radius_p, &
                                      persistent=.true., &
                                      trop_p=1.0e5_dp, &
                                      maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, 'static-only pressure initialization failed: '//trim(err)
      stop 1
    endif
    call check_inferred_water_cold_trap(pc_p, 'pressure')
    call check_initialized_step(pc_p, 'pressure', tn)

  end subroutine

  subroutine check_inferred_water_cold_trap(pc, label)
    type(EvoAtmosphere), intent(in) :: pc
    character(len=*), intent(in) :: label

    real(dp), allocatable :: water_mix(:)
    real(dp) :: gas_density
    integer :: i, ind_H2O

    ind_H2O = findloc(pc%dat%species_names(1:pc%dat%nq), 'H2O', 1)
    if (ind_H2O == 0) then
      print *, trim(label)//' inferred initialization test could not find H2O'
      stop 1
    endif
    allocate(water_mix(pc%var%nz))
    do i = 1,pc%var%nz
      gas_density = sum(pc%wrk%usol(pc%dat%ng_1:pc%dat%nq,i))
      water_mix(i) = pc%wrk%usol(ind_H2O,i)/gas_density
    enddo
    ! The bottom model cell is subsequently replaced by its lower boundary
    ! condition, so test monotonic cold trapping above that overridden cell.
    if (any(water_mix(3:) > water_mix(2:pc%var%nz-1)*(1.0_dp+1.0e-10_dp))) then
      print *, trim(label)//' inferred condensable profile was not cold trapped'
      stop 1
    endif

  end subroutine

  subroutine test_pressure_tropopause_handoff()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), parameter :: pressure(4) = [1.0e6_dp, 1.0e5_dp, 1.0e4_dp, 1.0e2_dp]
    real(dp), parameter :: temperature(4) = [300.0_dp, 290.0_dp, 280.0_dp, 270.0_dp]
    real(dp), parameter :: edd(4) = [1.0e5_dp, 2.0e5_dp, 3.0e5_dp, 4.0e5_dp]
    real(dp), parameter :: trop_p = 1.0e5_dp
    real(dp), allocatable :: mix(:,:), particle_radius(:,:)

    ! The supplied tropopause pressure must be used before the first common
    ! finalization. The settings-file tropopause (1.0e9 cm) is deliberately
    ! above this shallow pressure-defined domain.
    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('test_settings_tropopause_outside.yaml'), &
                       test_file('sun.txt'), &
                       data_dir, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    allocate(mix(pc%dat%nq,size(pressure)))
    allocate(particle_radius(pc%dat%npq,size(pressure)))
    call fill_static_profiles(pc, mix, particle_radius)

    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, trop_p=trop_p, err=err)
    if (allocated(err)) then
      print *, 'nonpersistent pressure initialization rejected trop_p: '//trim(err)
      stop 1
    endif
    if (pc%var%press_temp_edd_profile%enabled .or. &
        pc%var%trop_alt <= pc%var%bottom_atmos .or. &
        pc%var%trop_alt >= pc%var%top_atmos) then
      print *, 'nonpersistent pressure initialization mishandled trop_p'
      stop 1
    endif

    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, persistent=.true., &
                                    trop_p=trop_p, err=err)
    if (allocated(err)) then
      print *, 'pressure initialization rejected a valid supplied tropopause: '//trim(err)
      stop 1
    endif
    if (.not. pc%var%press_temp_edd_profile%enabled .or. &
        pc%var%press_temp_edd_profile%trop_p /= trop_p .or. &
        pc%var%trop_alt <= pc%var%bottom_atmos .or. &
        pc%var%trop_alt >= pc%var%top_atmos) then
      print *, 'pressure initialization did not apply the supplied tropopause pressure'
      stop 1
    endif
  end subroutine

  subroutine fill_static_profiles(pc, mix, particle_radius)
    type(EvoAtmosphere), intent(in) :: pc
    real(dp), intent(out) :: mix(:,:), particle_radius(:,:)

    integer :: ind_N2

    mix = 0.0_dp
    ind_N2 = findloc(pc%dat%species_names(1:pc%dat%nq), 'N2', 1)
    if (ind_N2 == 0) ind_N2 = pc%dat%ng_1
    mix(ind_N2,:) = 1.0_dp

    if (pc%dat%npq > 0) then
      mix(:pc%dat%npq,:) = 1.0e-12_dp
    endif
    call fill_particle_radii(pc, particle_radius)
  end subroutine

  subroutine fill_particle_radii(pc, particle_radius)
    type(EvoAtmosphere), intent(in) :: pc
    real(dp), intent(out) :: particle_radius(:,:)

    integer :: i, nrad

    particle_radius = 0.0_dp
    do i = 1,pc%dat%npq
      if (pc%dat%part_xs_file(i)%ThereIsData) then
        nrad = size(pc%dat%part_xs_file(i)%radii)
        particle_radius(i,:) = 0.5_dp*(pc%dat%part_xs_file(i)%radii(1) + &
                                       pc%dat%part_xs_file(i)%radii(nrad))
      else
        particle_radius(i,:) = 1.0e-5_dp
      endif
    enddo
  end subroutine

  subroutine check_initialized_step(pc, label, tn)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    type(EvoAtmosphere), intent(inout) :: pc
    character(len=*), intent(in) :: label
    real(dp), intent(out) :: tn
    character(:), allocatable :: err
    integer :: i

    if (.not.pc%atmosphere_initialized .or. &
        .not.all(ieee_is_finite(pc%var%temperature)) .or. &
        .not.all(ieee_is_finite(pc%var%edd)) .or. &
        .not.all(ieee_is_finite(pc%var%xs_x_qy)) .or. &
        .not.all(pc%var%xs_x_qy > 0.0_dp) .or. &
        .not.all(ieee_is_finite(pc%wrk%usol))) then
      print *, trim(label)//' initialization left invalid derived state'
      stop 1
    endif
    if (pc%dat%reverse .and. &
        (.not.all(ieee_is_finite(pc%var%gibbs_energy)))) then
      print *, trim(label)//' initialization left invalid Gibbs data'
      stop 1
    endif
    if (pc%dat%there_are_particles) then
      do i = 1,pc%dat%np
        if (pc%var%particle_xs(i)%ThereIsData) then
          if (.not.all(ieee_is_finite(pc%var%particle_xs(i)%w0)) .or. &
              .not.all(ieee_is_finite(pc%var%particle_xs(i)%qext)) .or. &
              .not.all(ieee_is_finite(pc%var%particle_xs(i)%gt))) then
            print *, trim(label)//' initialization left invalid particle optical data'
            stop 1
          endif
        endif
      enddo
    endif

    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(label)//' stepper initialization failed: '//trim(err)
      stop 1
    endif
    tn = pc%step(err)
    if (allocated(err) .or. .not.ieee_is_finite(tn) .or. tn <= 0.0_dp) then
      if (allocated(err)) print *, trim(err)
      print *, trim(label)//' initialization did not support one CVODE step'
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print *, trim(label)//' stepper cleanup failed: '//trim(err)
      stop 1
    endif
  end subroutine

  subroutine test_initialize_atmosphere_p_particles(pressure, temperature, edd)
    real(dp), intent(in) :: pressure(:), temperature(:), edd(:)
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: mix(:,:), particle_radius(:,:)
    integer :: i, nprofile

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('settings.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    nprofile = size(pressure)
    allocate(mix(pc%dat%nq,nprofile))
    allocate(particle_radius(pc%dat%npq,nprofile))
    do i = 1,nprofile
      mix(:,i) = pc%wrk%mix(1:pc%dat%nq,1)
      particle_radius(:,i) = pc%var%particle_radius(:,1)
    enddo

    call pc%initialize_atmosphere_p(pressure, temperature, edd, mix, &
                                    particle_radius, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%var%press_temp_edd_profile%enabled .or. &
        any(pc%var%particle_radius <= 0.0_dp) .or. &
        any(pc%wrk%usol(1:pc%dat%npq,:) <= 0.0_dp)) then
      print *, 'particle-bearing pressure initialization produced invalid state'
      stop 1
    endif

  end subroutine

  subroutine test_initialize_atmosphere_z_particles(z, temperature, edd, surface_pressure)
    real(dp), intent(in) :: z(:), temperature(:), edd(:), surface_pressure
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: mix(:,:), particle_radius(:,:)
    integer :: i, nprofile

    pc = EvoAtmosphere(data_file('reaction_mechanisms/zahnle_earth.yaml'), &
                       test_file('settings.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    nprofile = size(z)
    allocate(mix(pc%dat%nq,nprofile))
    allocate(particle_radius(pc%dat%npq,nprofile))
    do i = 1,nprofile
      mix(:,i) = pc%wrk%mix(1:pc%dat%nq,1)
      particle_radius(:,i) = pc%var%particle_radius(:,1)
    enddo

    call pc%initialize_atmosphere_z(z, temperature, edd, surface_pressure, &
                                    mix, particle_radius, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (any(pc%var%particle_radius <= 0.0_dp) .or. &
        any(pc%wrk%usol(1:pc%dat%npq,:) <= 0.0_dp)) then
      print *, 'particle-bearing altitude initialization produced invalid particle state'
      stop 1
    endif
  end subroutine

  subroutine test_initialization_state()
    use iso_c_binding, only: c_associated
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), allocatable :: temperature_before(:)
    real(dp) :: profile_pressure(2), profile_temperature(2), profile_edd(2)

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%atmosphere_initialized) then
      print *, 'successful initialization did not set atmosphere_initialized'
      stop 1
    endif

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('does_not_exist.txt'), &
                       data_dir, &
                       err)
    if (.not. allocated(err)) then
      print *, 'missing atmosphere file did not produce an initialization error'
      stop 1
    endif
    if (pc%atmosphere_initialized) then
      print *, 'failed initialization left atmosphere_initialized set'
      stop 1
    endif

    ! The static-only constructor succeeds without reading an atmosphere and
    ! leaves mechanism-sized state available for inspection and configuration.
    deallocate(err)
    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (pc%atmosphere_initialized) then
      print *, 'static-only construction initialized an atmosphere'
      stop 1
    endif
    if (.not. allocated(pc%dat) .or. .not. allocated(pc%var) .or. &
        .not. allocated(pc%wrk)) then
      print *, 'static-only construction did not complete static setup'
      stop 1
    endif
    if (pc%dat%nq <= 0 .or. pc%var%nz <= 0) then
      print *, 'static-only construction did not complete static setup'
      stop 1
    endif

    ! Static configuration methods remain available before atmosphere
    ! initialization.
    call pc%set_lower_bc('H2', 'flux', flux=1.0e8_dp, err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Atmosphere-dependent methods consistently reject the same object before
    ! touching uninitialized atmospheric arrays.
    call pc%prep_atmosphere(pc%wrk%usol, err)
    call check_not_initialized_error(err, 'prep_atmosphere')
    deallocate(err)

    call pc%set_temperature(pc%var%temperature, err=err)
    call check_not_initialized_error(err, 'set_temperature')
    deallocate(err)

    call pc%initialize_stepper(pc%wrk%usol, err)
    call check_not_initialized_error(err, 'initialize_stepper')

    ! A statically configured object can be initialized later.
    deallocate(err)
    call pc%initialize_from_atmosphere_file(test_file('atmosphere.txt'), err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%atmosphere_initialized) then
      print *, 'explicit atmosphere initialization did not set lifecycle state'
      stop 1
    endif
    ! Failed reinitialization is atomic: the initialized atmosphere and active
    ! CVODE state are retained.
    profile_pressure = [2.0_dp*maxval(pc%wrk%pressure_hydro), &
                        0.5_dp*minval(pc%wrk%pressure_hydro)]
    profile_temperature = [290.0_dp, 180.0_dp]
    profile_edd = [1.0e5_dp, 1.0e7_dp]
    call pc%set_press_temp_edd_profile(profile_pressure, profile_temperature, &
                                       profile_edd, maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    temperature_before = pc%var%temperature

    call pc%initialize_from_atmosphere_file(test_file('does_not_exist.txt'), err)
    if (.not. allocated(err)) then
      print *, 'failed reinitialization did not return an error'
      stop 1
    endif
    if (.not. pc%atmosphere_initialized) then
      print *, 'failed reinitialization cleared atmosphere_initialized'
      stop 1
    endif
    if (any(pc%var%temperature /= temperature_before)) then
      print *, 'failed reinitialization changed atmospheric state'
      stop 1
    endif
    if (.not. c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'failed reinitialization destroyed the active stepper'
      stop 1
    endif
    if (.not. pc%var%press_temp_edd_profile%enabled) then
      print *, 'failed reinitialization changed the persistent profile'
      stop 1
    endif

    ! Successful reinitialization commits the replacement atmosphere and
    ! invalidates CVODE state associated with the old atmosphere.
    deallocate(err)
    call pc%initialize_from_atmosphere_file(test_file('atmosphere.txt'), err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif
    if (.not. pc%atmosphere_initialized) then
      print *, 'successful reinitialization did not set atmosphere_initialized'
      stop 1
    endif
    if (c_associated(pc%wrk%sun%cvode_mem)) then
      print *, 'successful reinitialization retained stale CVODE state'
      stop 1
    endif
    if (pc%var%press_temp_edd_profile%enabled) then
      print *, 'successful legacy-file initialization retained a pressure-based profile'
      stop 1
    endif
  end subroutine

  subroutine check_not_initialized_error(err, operation)
    character(:), allocatable, intent(in) :: err
    character(len=*), intent(in) :: operation

    if (.not. allocated(err)) then
      print *, trim(operation)//' did not reject an uninitialized atmosphere'
      stop 1
    endif
    if (index(err, 'atmosphere is not initialized') == 0 .or. &
        index(err, '"'//trim(operation)//'"') == 0) then
      print *, trim(operation)//' returned an unexpected lifecycle error: '//err
      stop 1
    endif
  end subroutine

  subroutine test_legacy_file_grid()
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err
    real(dp), parameter :: expected_top = 1.0e7_dp

    pc = EvoAtmosphere(test_file('no_particle_test.yaml'), &
                       test_file('test_settings_minimal.yaml'), &
                       test_file('sun.txt'), &
                       test_file('atmosphere.txt'), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    if (.not. pc%atmosphere_initialized) then
      print *, 'legacy file initialization did not set lifecycle state'
      stop 1
    endif

    if (abs(pc%var%top_atmos - expected_top) > 1.0e-6_dp) then
      print *, 'legacy file initialization did not use the atmosphere-file edge'
      stop 1
    endif
  end subroutine

  subroutine test_methods(filename)
    character(*), intent(in) :: filename
    type(EvoAtmosphere) :: pc
    character(:), allocatable :: err

    pc = EvoAtmosphere(filename, &
                       test_file("test_settings_minimal.yaml"), &
                       test_file("sun.txt"), &
                       test_file("atmosphere.txt"), &
                       data_dir, &
                       err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    ! Exercise repeated legacy-file loading for both particle-bearing and
    ! particle-free mechanisms.
    call pc%initialize_from_atmosphere_file(test_file('atmosphere.txt'), err)
    if (allocated(err)) then
      print *, trim(err)
      stop 1
    endif

    call test_set_press_temp_edd(pc)
    call test_press_temp_edd_profile(pc)
  end subroutine

  subroutine test_set_press_temp_edd(pc)
    type(EvoAtmosphere), intent(inout) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp) :: T_expected(pc%var%nz), log10edd_expected(pc%var%nz)
    real(dp) :: fraction
    integer :: i

    ! Two input points are sufficient because interpolation is linear in log10(P).
    ! First test the default hydrostatic-pressure mode with profiles that differ
    ! substantially from the current atmosphere.
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [310.0_dp, 160.0_dp]
    edd = [1.0e7_dp, 2.0e5_dp]

    call pc%set_press_temp_edd(P, T, edd, hydro_pressure=.true., err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif

    do i = 1,pc%var%nz
      fraction = (log10(pc%wrk%pressure_hydro(i))-log10(P(2)))/ &
                 (log10(P(1))-log10(P(2)))
      fraction = min(max(fraction,0.0_dp),1.0_dp)
      T_expected(i) = T(2) + fraction*(T(1)-T(2))
      log10edd_expected(i) = log10(edd(2)) + fraction*(log10(edd(1))-log10(edd(2)))
    enddo
    if (maxval(abs(pc%var%temperature-T_expected)) > 1.0e-6_dp) then
      print*,'set_press_temp_edd did not reproduce the hydrostatic P-T profile'
      stop 1
    endif
    if (maxval(abs(log10(pc%var%edd)-log10edd_expected)) > 1.0e-8_dp) then
      print*,'set_press_temp_edd did not reproduce the hydrostatic P-Kzz profile'
      stop 1
    endif

    ! Then test actual-pressure mode. This pressure is density*k*T and each
    ! layer can therefore be solved independently.
    P = [2.0_dp*maxval(pc%wrk%pressure), 0.5_dp*minval(pc%wrk%pressure)]
    T = [280.0_dp, 140.0_dp]
    edd = [2.0e8_dp, 8.0e4_dp]

    call pc%set_press_temp_edd(P, T, edd, hydro_pressure=.false., err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif

    do i = 1,pc%var%nz
      fraction = (log10(pc%wrk%pressure(i))-log10(P(2)))/ &
                 (log10(P(1))-log10(P(2)))
      fraction = min(max(fraction,0.0_dp),1.0_dp)
      T_expected(i) = T(2) + fraction*(T(1)-T(2))
      log10edd_expected(i) = log10(edd(2)) + fraction*(log10(edd(1))-log10(edd(2)))
    enddo
    if (maxval(abs(pc%var%temperature-T_expected)) > 1.0e-6_dp) then
      print*,'set_press_temp_edd did not reproduce the actual P-T profile'
      stop 1
    endif
    if (maxval(abs(log10(pc%var%edd)-log10edd_expected)) > 1.0e-8_dp) then
      print*,'set_press_temp_edd did not reproduce the actual P-Kzz profile'
      stop 1
    endif

    ! Changing temperature or eddy diffusion must be rejected while CVODE
    ! owns an active integration history.
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call pc%set_temperature(pc%var%temperature, err=err)
    if (.not.allocated(err)) then
      print*,'set_temperature was accepted while a stepper was initialized'
      stop 1
    endif
    deallocate(err)
    call pc%set_press_temp_edd(P, T, edd, err=err)
    if (.not.allocated(err)) then
      print*,'set_press_temp_edd was accepted while a stepper was initialized'
      stop 1
    endif
    deallocate(err)
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif

  end subroutine

  subroutine test_press_temp_edd_profile(pc)
    use photochem_const, only: k_boltz
    type(EvoAtmosphere), intent(inout) :: pc
    character(:), allocatable :: err
    real(dp) :: P(2), T(2), edd(2)
    real(dp) :: P_bad(2)
    real(dp) :: usol_original(pc%dat%nq,pc%var%nz)
    real(dp) :: usol_trial(pc%dat%nq,pc%var%nz)
    real(dp), target :: usol_flat(pc%var%neqs)
    real(dp) :: rhs(pc%var%neqs)
    real(dp) :: temperature_before(pc%var%nz)
    real(dp) :: temperature_disabled(pc%var%nz)
    real(dp), allocatable :: gas_mix_top(:)
    real(dp) :: top_atmos_original, z_top, density_top, pressure_top, temperature_top
    real(dp) :: tn

    usol_original = pc%wrk%usol
    P = [2.0_dp*pc%wrk%surface_pressure*1.0e6_dp, &
         0.5_dp*pc%wrk%pressure_hydro(pc%var%nz)]
    T = [300.0_dp, 180.0_dp]
    edd = [3.0e7_dp, 4.0e5_dp]

    ! Invalid input must fail without enabling or otherwise changing the mode.
    P_bad = [P(2), P(1)]
    call pc%set_press_temp_edd_profile(P_bad, T, edd, &
         hydro_pressure=.true., err=err)
    if (.not.allocated(err)) then
      print*,'An increasing persistent pressure profile was accepted'
      stop 1
    endif
    deallocate(err)
    if (pc%var%press_temp_edd_profile%enabled) then
      print*,'An invalid persistent profile left the mode enabled'
      stop 1
    endif

    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., maintain_toa_pressure=.false., err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)

    ! Altitude-based setters must not be silently overridden by persistent
    ! mode. The caller must first make the mode change explicit by clearing it.
    call pc%set_temperature(pc%var%temperature, err=err)
    if (.not.allocated(err)) then
      print*,'set_temperature was accepted while a persistent profile was enabled'
      stop 1
    endif
    deallocate(err)
    call pc%set_press_temp_edd(P, T, edd, hydro_pressure=.true., err=err)
    if (.not.allocated(err)) then
      print*,'set_press_temp_edd was accepted while a persistent profile was enabled'
      stop 1
    endif
    deallocate(err)

    ! Exercise repeated RHS and Jacobian preparation through CVODE while the
    ! persistent mode is enabled.
    call pc%initialize_stepper(usol_original, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif

    ! Changing persistent mode would invalidate CVODE's current history and
    ! must therefore require an explicit stepper destruction/reinitialization.
    call pc%set_press_temp_edd_profile(P, T, edd, &
         hydro_pressure=.true., err=err)
    if (.not.allocated(err)) then
      print*,'Persistent profile was replaced while a stepper was initialized'
      stop 1
    endif
    deallocate(err)
    call pc%clear_press_temp_edd_profile(err)
    if (.not.allocated(err)) then
      print*,'Persistent profile was cleared while a stepper was initialized'
      stop 1
    endif
    deallocate(err)
    if (.not.pc%var%press_temp_edd_profile%enabled) then
      print*,'Rejected profile clear changed persistent mode'
      stop 1
    endif

    tn = pc%step(err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)

    ! Public vertical regridding must preserve the pressure-based inputs and
    ! remap them onto both the changed grid and the restored grid.
    top_atmos_original = pc%var%top_atmos
    call pc%update_vertical_grid(TOA_alt=0.98_dp*top_atmos_original, err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    if (.not.pc%var%press_temp_edd_profile%enabled) then
      print*,'Vertical regridding disabled the persistent profile'
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)
    call pc%update_vertical_grid(TOA_alt=top_atmos_original, err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)

    ! Raising the top while persistence is active must use the mapped
    ! temperature in the hydrostatic continuation, not a stale altitude-based
    ! extrapolation.
    z_top = pc%var%z(pc%var%nz)
    density_top = sum(pc%wrk%usol(pc%dat%ng_1:,pc%var%nz))
    pressure_top = density_top*k_boltz*pc%var%temperature(pc%var%nz)
    temperature_top = pc%var%temperature(pc%var%nz)
    gas_mix_top = pc%wrk%usol(pc%dat%ng_1:,pc%var%nz)/density_top
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call pc%update_vertical_grid(TOA_alt=1.20_dp*top_atmos_original, err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)
    call check_hydrostatic_extension(pc, z_top, pressure_top, temperature_top, gas_mix_top)
    tn = pc%step(err)
    if (.not.allocated(err)) then
      print*,'A successful vertical regrid retained the stale CVODE stepper'
      stop 1
    endif
    deallocate(err)
    ! Match the gas-giant maintenance sequence after the successful regrid has
    ! invalidated the old solver resources.
    call pc%initialize_stepper(pc%wrk%usol, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call pc%destroy_stepper(err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    call pc%update_vertical_grid(TOA_pressure=pressure_top, err=err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    if (abs(log10(pc%wrk%pressure(pc%var%nz)/pressure_top)) > 2.0e-8_dp) then
      print*,'Persistent-profile TOA-pressure solve missed its pressure target'
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)

    ! A different trial composition must produce a different altitude-based
    ! temperature while still reproducing the prescribed pressure profiles.
    temperature_before = pc%var%temperature
    usol_trial = usol_original
    usol_trial(pc%dat%ng_1:,:) = 1.5_dp*usol_trial(pc%dat%ng_1:,:)
    usol_flat = reshape(usol_trial, [pc%var%neqs])
    call pc%right_hand_side(pc%var%neqs, 0.0_dp, usol_flat, rhs, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    if (maxval(abs(pc%var%temperature-temperature_before)) < 1.0e-3_dp) then
      print*,'Persistent P-T-Kzz profile did not respond to a changed trial composition'
      stop 1
    endif
    call check_press_temp_edd_profile(pc, P, T, edd)

    ! Clearing the profile leaves the latest mapped altitude profiles in
    ! place but prevents subsequent RHS calls from remapping them.
    call pc%clear_press_temp_edd_profile(err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    temperature_disabled = pc%var%temperature
    usol_trial(pc%dat%ng_1:,:) = 0.5_dp*usol_trial(pc%dat%ng_1:,:)
    usol_flat = reshape(usol_trial, [pc%var%neqs])
    call pc%right_hand_side(pc%var%neqs, 0.0_dp, usol_flat, rhs, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif
    if (any(pc%var%temperature /= temperature_disabled)) then
      print*,'Cleared P-T-Kzz profile continued to alter temperature'
      stop 1
    endif

    call pc%prep_atmosphere(usol_original, err)
    if (allocated(err)) then
      print*,trim(err)
      stop 1
    endif

  end subroutine

  subroutine check_hydrostatic_extension(pc, z_anchor, pressure_anchor, &
                                         temperature_anchor, gas_mix_anchor)
    use photochem_const, only: k_boltz, N_avo
    type(EvoAtmosphere), intent(in) :: pc
    real(dp), intent(in) :: z_anchor, pressure_anchor, temperature_anchor
    real(dp), intent(in) :: gas_mix_anchor(:)
    real(dp) :: density_layer, pressure_layer, pressure_expected
    real(dp) :: pressure_previous, temperature_previous, delta_z, mubar
    real(dp) :: gas_mix(size(gas_mix_anchor))
    integer :: i, first_extended

    first_extended = findloc(pc%var%z > z_anchor, .true., dim=1)
    if (first_extended == 0) then
      print *, 'Hydrostatic regrid test did not extend beyond the old top center'
      stop 1
    endif

    pressure_previous = pressure_anchor
    temperature_previous = temperature_anchor
    delta_z = pc%var%z(first_extended)-z_anchor
    do i = first_extended,pc%var%nz
      if (i > first_extended) delta_z = pc%var%z(i)-pc%var%z(i-1)
      density_layer = sum(pc%wrk%usol(pc%dat%ng_1:,i))
      gas_mix = pc%wrk%usol(pc%dat%ng_1:,i)/density_layer
      if (abs(sum(gas_mix)-1.0_dp) > 1.0e-14_dp .or. &
          maxval(abs(gas_mix-gas_mix_anchor)) > 1.0e-12_dp) then
        print *, 'Gas mixing ratios were not normalized and constant above the old model top'
        stop 1
      endif
      mubar = sum(pc%dat%species_mass(pc%dat%ng_1:pc%dat%nq)*gas_mix)
      pressure_expected = pressure_previous*exp( &
          -(mubar*pc%var%grav(i)*delta_z)/ &
           (N_avo*k_boltz*0.5_dp*(temperature_previous+pc%var%temperature(i))))
      pressure_layer = density_layer*k_boltz*pc%var%temperature(i)
      if (pressure_layer >= pressure_previous .or. &
          abs(pressure_layer/pressure_expected-1.0_dp) > 2.0e-9_dp) then
        print *, 'Density above the old model top is not a hydrostatic continuation'
        stop 1
      endif
      pressure_previous = pressure_layer
      temperature_previous = pc%var%temperature(i)
    enddo

  end subroutine

  subroutine check_press_temp_edd_profile(pc, P, T, edd)
    type(EvoAtmosphere), intent(in) :: pc
    real(dp), intent(in) :: P(:), T(:), edd(:)
    real(dp) :: T_expected(pc%var%nz), log10edd_expected(pc%var%nz)
    real(dp) :: fraction
    integer :: i

    do i = 1,pc%var%nz
      fraction = (log10(pc%wrk%pressure_hydro(i))-log10(P(2)))/ &
                 (log10(P(1))-log10(P(2)))
      fraction = min(max(fraction,0.0_dp),1.0_dp)
      T_expected(i) = T(2) + fraction*(T(1)-T(2))
      log10edd_expected(i) = log10(edd(2)) + &
          fraction*(log10(edd(1))-log10(edd(2)))
    enddo
    if (maxval(abs(pc%var%temperature-T_expected)) > 1.0e-6_dp) then
      print*,'Persistent profile did not reproduce the prescribed P-T profile'
      stop 1
    endif
    if (maxval(abs(log10(pc%var%edd)-log10edd_expected)) > 1.0e-8_dp) then
      print*,'Persistent profile did not reproduce the prescribed P-Kzz profile'
      stop 1
    endif

  end subroutine

end program
