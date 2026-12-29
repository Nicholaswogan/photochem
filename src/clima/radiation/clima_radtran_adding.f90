submodule(clima_radtran) clima_radtran_adding
  use ieee_arithmetic, only: ieee_is_finite
  use clima_radiation, only: RadiationBoundary, solve_channel, net_flux
  use clima_radiation_opacity, only: RadiationColumn, compute_depths
  implicit none

contains

  module procedure stage_radiation
    type(RadiationColumn) :: column
    type(RadiationBoundary) :: boundary

    if (.not.allocated(self%adding)) then
      err = 'Staged radiation requires the layer-adding backend'
      return
    endif
    call self%check_radiation_inputs(temperature,pressure,density,dz,pdensities,radii,err)
    if (allocated(err)) return
    if (.not.ieee_is_finite(ts) .or. ts <= 0 .or. any(.not.ieee_is_finite(temperature)) .or. any(temperature <= 0)) then
      err = 'Radiation requires positive finite temperatures'
      return
    endif
    if (size(self%surface_emissivity) /= self%ir%nw .or. .not.ieee_is_finite(self%ir_tau_min) .or. self%ir_tau_min < 0) then
      err = 'Expected one emissivity per thermal band and a nonnegative ir_tau_min'
      return
    endif
    if (compute_solar) then
      if (size(self%surface_albedo) /= self%sol%nw .or. size(self%photons_sol) /= self%sol%nw .or. &
          size(self%zenith_u) == 0 .or. size(self%zenith_u) /= size(self%zenith_weights)) then
        err = 'Inconsistent dimensions for solar radiation inputs'
        return
      endif
      if (any(.not.ieee_is_finite(self%zenith_u)) .or. any(self%zenith_u <= 0) .or. any(self%zenith_u > 1)) then
        err = 'Solar zenith cosines must be in (0,1]'
        return
      endif
    endif

    column%temperature => temperature
    column%pressure => pressure
    column%density => density
    column%dz => dz
    if (present(radii)) column%radius => radii
    if (present(pdensities)) column%particles => pdensities
    if (present(height)) column%height => height

    boundary%surface_temperature = ts
    boundary%tau_min = self%ir_tau_min
    boundary%hard_surface = self%has_hard_surface
    boundary%centered = self%adding%centered
    boundary%emissivity => self%surface_emissivity
    boundary%albedo => self%surface_albedo
    boundary%stellar => self%photons_sol
    boundary%photon_scale = self%photon_scale_factor
    boundary%mu => self%zenith_u
    boundary%weights => self%zenith_weights
    boundary%diurnal_factor = self%diurnal_fac

    associate(a => self%adding)
      if (.not.compute_solar .and. .not.a%has_solar) then
        err = 'Compute solar radiation before requesting reuse'
        return
      endif
      if (compute_opacity) then
        a%has_opacity = .false.
        call compute_depths(a%model,column,self%op%custom,a%work%opacity,a%optics,err)
        if (allocated(err)) return
        a%has_opacity = .true.
      else if (.not.a%has_opacity) then
        err = 'Compute the optical depths before requesting reuse'
        return
      endif

      call solve_channel(a%model,self%ir,column,boundary,a%optics,a%work,a%ir)
      if (compute_solar) then
        call solve_channel(a%model,self%sol,column,boundary,a%optics,a%work,a%solar)
        a%enhancement = 1
        a%has_solar = .true.
      endif
      if (any(.not.ieee_is_finite(a%ir%fup_n)) .or. any(.not.ieee_is_finite(a%ir%fdn_n)) .or. &
          any(.not.ieee_is_finite(a%solar%fup_n)) .or. any(.not.ieee_is_finite(a%solar%fdn_n))) then
        a%has_opacity = .false.
        a%has_solar = .false.
        err = 'Nonfinite radiation flux'
      endif
    end associate
  end procedure

  ! Copy into the existing public buffers only after accepting the column.
  ! Dayside rescaling always starts from the original shortwave solution.
  module procedure publish_radiation
    if (.not.allocated(self%adding)) return
    associate(a => self%adding)
      if (.not.a%has_solar .or. .not.a%has_opacity) return
      call copy_channel(a%ir,1._dp,self%wrk_ir)
      call copy_channel(a%solar,a%enhancement,self%wrk_sol)
      call net_flux(a%ir,a%solar,a%enhancement,self%f_total)
    end associate
  end procedure

  subroutine copy_channel(source, factor, dest)
    type(ClimaRadtranWrk), intent(in) :: source
    real(dp), intent(in) :: factor
    type(ClimaRadtranWrk), intent(inout) :: dest
    dest%fup_n(:) = factor*source%fup_n
    dest%fdn_n(:) = factor*source%fdn_n
    dest%fup_a(:,:) = factor*source%fup_a
    dest%fdn_a(:,:) = factor*source%fdn_a
    dest%amean(:,:) = source%amean
    dest%tau_band(:,:) = source%tau_band
  end subroutine
end submodule
