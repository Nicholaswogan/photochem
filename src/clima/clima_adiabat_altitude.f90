submodule(clima_adiabat) clima_adiabat_altitude
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: Rgas
  use clima_eqns, only: gravity
  implicit none

contains

  module subroutine AdiabatClimate_compute_altitude(self, err)
    class(AdiabatClimate), intent(inout) :: self
    character(:), allocatable, intent(out) :: err

    type(linear_interp_1d) :: T_interp, mubar_interp
    integer :: i, j, k, first_above, n, ierr
    real(dp) :: p_ref, z_surf
    real(dp) :: p(2*self%nz+1), z(2*self%nz+1)
    real(dp) :: logp(self%nz+1), temp(self%nz+1), mubar(self%nz+1)
    character(256) :: msg

    n = self%nz
    if (n < 2) then
      err = 'compute_altitude requires nz >= 2'
      return
    endif
    ! Interleave edges and centers so no integration interval crosses
    ! a knot of either piecewise linear profile.
    p(1) = self%P_surf
    p(2::2) = self%P
    p(2*n+1) = self%P_top
    if (.not.all(ieee_is_finite([self%P_surf,self%P,self%P_top,self%reference_pressure]))) then
      err = 'compute_altitude requires finite pressures'
      return
    endif
    if (min(self%P_surf,minval(self%P),self%P_top)<=0) then
      err = 'compute_altitude requires positive pressures'
      return
    endif
    p(3:2*n-1:2) = sqrt(self%P(:n-1)*self%P(2:))
    if (minval(p(:2*n)-p(2:))<=10*spacing(p(1))) then
      err = 'compute_altitude requires positive, strictly decreasing pressures'
      return
    endif

    ! The interpolators take knots in order of increasing pressure.
    logp(:n) = log10(self%P(n:1:-1))
    logp(n+1) = log10(self%P_surf)
    temp(:n) = self%T(n:1:-1)
    temp(n+1) = self%T_surf
    mubar = 0
    do j = 1,self%sp%ng
      mubar(:n) = mubar(:n) + self%f_i(n:1:-1,j)*self%sp%g(j)%mass
      mubar(n+1) = mubar(n+1) + self%f_i_surf(j)*self%sp%g(j)%mass
    enddo
    call T_interp%initialize(logp,temp,ierr)
    if (ierr /= 0) then
      err = 'compute_altitude: failed to initialize temperature interpolator.'
      return
    endif
    call mubar_interp%initialize(logp,mubar,ierr)
    if (ierr /= 0) then
      err = 'compute_altitude: failed to initialize mubar interpolator.'
      return
    endif

    p_ref = self%reference_pressure
    if (p_ref <= 0) p_ref = self%P_surf
    if (p_ref < self%P_top.or.p_ref > self%P_surf) then
      write(msg,'(a,1pe11.4,a,1pe11.4,a,1pe11.4,a)') &
        'compute_altitude: reference_pressure=', p_ref, &
        ' outside model domain [', self%P_top, ', ', self%P_surf, ']'
      err = trim(msg)
      return
    endif

    ! Radius equals planet_radius at p_ref, which can lie between samples.
    ! Integrate in both directions from that point, skipping an exact hit.
    k = count(p > p_ref)
    first_above = k+1
    if (p(k+1) == p_ref) then
      z(k+1) = 0
      first_above = k+2
    endif
    call integrate(first_above, 2*n, 1)
    if (allocated(err)) return
    call integrate(k, 1, -1)
    if (allocated(err)) return

    ! Report heights above the surface. Preserve the symmetric upper
    ! half of the last cell and use radius-relative heights for gravity.
    z_surf = z(1)
    z(:2*n) = z(:2*n) - z_surf
    z(2*n+1) = z(2*n) + (z(2*n) - z(2*n-1))
    do i = 1,n
      self%z(i) = z(2*i)
      self%dz(i) = z(2*i+1) - z(2*i-1)
      self%gravity(i) = gravity(self%planet_radius, self%planet_mass, self%z(i)+z_surf)
    enddo
    self%P_edges = p(1::2)
    self%gravity_surf = gravity(self%planet_radius, self%planet_mass, z_surf)
    call self%compute_scale_height()

  contains

    subroutine integrate(first,last,stride)
      integer, intent(in) :: first,last,stride
      integer :: idx
      real(dp) :: p0, z0, t0, m0, t1, m1, r, h, grav

      if ((last-first)*stride < 0) return
      p0 = p_ref
      z0 = 0
      call T_interp%evaluate(log10(p0),t0)
      call mubar_interp%evaluate(log10(p0),m0)
      do idx = first,last,stride
        call T_interp%evaluate(log10(p(idx)),t1)
        call mubar_interp%evaluate(log10(p(idx)),m1)
        ! A reference above the last center uses the extrapolated profile.
        if (.not.all(ieee_is_finite([t0,t1,m0,m1]))) then
          err = 'compute_altitude requires finite temperatures and molar masses'
          return
        endif
        if (min(t0,t1,m0,m1) <= 0) then
          err = 'compute_altitude requires positive temperatures and molar masses'
          return
        endif
        ! d(1/r)/d ln P = Rgas*T/(GM*mubar). Integrate in reciprocal
        ! radius, then form dz directly to avoid subtracting two radii.
        r = self%planet_radius + z0
        grav = gravity(self%planet_radius,self%planet_mass,z0)
        h = Rgas*mean_t_over_mu(t0,t1,m0,m1)*log(p0/p(idx))/grav
        if (h >= r) then
          err = 'compute_altitude: hydrostatic column has no finite upper radius'
          return
        endif
        z0 = z0 + h/(1-h/r)
        z(idx) = z0
        p0 = p(idx)
        t0 = t1
        m0 = m1
      enddo
    end subroutine
  end subroutine

  ! Exact average of T/mubar for T and mubar linear in log pressure.
  ! Map the interval to [-1,1]. Then w and v are the averages of
  ! 1/(1+u*x) and x/(1+u*x). Use the series near constant composition
  ! to avoid cancellation in (1-w)/u, including u=0.
  pure real(dp) function mean_t_over_mu(t0,t1,m0,m1) result(avg)
    real(dp), intent(in) :: t0,t1,m0,m1
    real(dp) :: u, w, v

    u = (m1-m0)/(m1+m0)
    if (abs(u)<0.01_dp) then
      v = -u*(1._dp/3+u*u*(1._dp/5+u*u*(1._dp/7+u*u/9)))
      w = 1-u*v
    else
      w = atanh(u)/u
      v = (1-w)/u
    endif
    avg = ((t1+t0)*w+(t1-t0)*v)/(m0+m1)
  end function

end submodule
