! Interfaces start at the top. Use bounded slab response coefficients and
! eliminate the lower boundary of each slab in a bottom-to-top sweep.
module clima_radiation_transfer
  use clima_const, only: dp, pi
  implicit none
  private
  public :: SlabWork, init_slabs, solar_transfer, thermal_transfer, thermal_response_band

  ! One workspace per worker. The adding sweep overwrites reflectance
  ! and transmittance with the coefficients needed to recover the fluxes.
  type :: SlabWork
    real(dp), allocatable :: r(:), t(:), absorption(:), up(:), down(:)
  end type

  real(dp), parameter :: sq3 = sqrt(3._dp)
contains

  subroutine init_slabs(work, nz)
    type(SlabWork), intent(out) :: work
    integer, intent(in) :: nz
    allocate(work%r(nz), work%t(nz), work%absorption(nz), work%up(nz), work%down(nz))
  end subroutine

  pure real(dp) function phi_small(x)
    real(dp), intent(in) :: x
    phi_small = 1-x*(0.5_dp-x*(1._dp/6-x*(1._dp/24-x*(1._dp/120-x*(1._dp/720-x*(1._dp/5040))))))
  end function

  pure real(dp) function phi(x, e)
    ! (1-exp(-x))/x, including its value at x=0. e is exp(-x).
    real(dp), intent(in) :: x, e
    if (abs(x) < 0.01_dp) then
      phi = phi_small(x)
    else
      phi = (1-e)/x
    endif
  end function

  ! Each slab sends diffuse flux U out of the top and D out of the bottom.
  !   U(i)   = r(i) D(i) + t(i) U(i+1) + su(i)
  !   D(i+1) = t(i) D(i) + r(i) U(i+1) + sd(i)
  ! At the bottom, U(n+1) = alb D(n+1) + source. For solar transfer the
  ! direct beam contributes to the sources and is added back to D later.
  pure subroutine add_slabs(n, r, t, absorb, su, sd, alb, source, up, dn)
    integer, intent(in) :: n
    real(dp), intent(in) :: absorb(n), su(n), sd(n), alb, source
    real(dp), intent(inout) :: r(n), t(n)
    real(dp), intent(out) :: up(n+1), dn(n+1)
    real(dp) :: reflect, loss, z, fac, den, q, newden, newq, invden
    integer :: i

    ! Retain both loss=den-reflect and reflect for high albedos. This
    ! homogeneous form takes the division off the recursive path. The
    ! rescaling protects long runs of nearly perfectly reflecting slabs.
    ! Looking down at interface i, U(i)=reflect/den*D(i)+q/den.
    reflect = alb
    q = source
    den = 1
    invden = 1
    loss = 1-alb
    do i = n, 1, -1
      z = reflect
      newden = loss+z*(t(i)+absorb(i))
      fac = 1/newden
      newq = su(i)*newden+t(i)*(q+z*sd(i))
      reflect = r(i)*newden+t(i)*t(i)*z
      loss = absorb(i)*newden+t(i)*(loss+z*absorb(i))
      dn(i+1) = (sd(i)*den+r(i)*q)*fac
      up(i+1) = q*invden
      r(i) = z*invden
      t(i) = t(i)*den*fac
      q = newq
      den = newden
      invden = fac
      if (den < sqrt(tiny(1._dp))) then
        loss = loss*fac
        reflect = reflect*fac
        q = q*fac
        den = 1
        invden = 1
      endif
    enddo
    up(1) = q*invden

    ! No downward diffuse flux at the top. Recover all diffuse fields.
    dn(1) = 0
    do i = 1, n
      dn(i+1) = dn(i+1)+t(i)*dn(i)
      up(i+1) = up(i+1)+r(i)*dn(i+1)
    enddo
  end subroutine

  ! Optical properties of a full slab and weights for the two linear
  ! Planck sources. Both the forward and derivative sweeps use this closure.
  pure subroutine thermal_layer(tau, w0, gt, tau_min, r, t, absorb, near, far, half_r, gain)
    real(dp), intent(in) :: tau, w0, gt, tau_min
    real(dp), intent(out) :: r, t, absorb, near, far, half_r, gain
    real(dp) :: d, b, depth, x, e, p, s, z, u, fac, q
    ! Hemispheric closure. d=a-b, b=gamma_2, q=exp(-x)*(sinh(x)/x-1).
    d = 2*(1-w0)
    b = w0*(1-gt)
    depth = 0.5_dp*tau
    x = depth*sqrt(d*(d+2*b))
    e = exp(-x)
    p = phi(x, e)
    s = 0.5_dp*p*(1+e)
    z = x*p
    u = depth*s
    fac = 1/(0.5_dp*(1+e*e)+(d+b)*u)
    t = e*fac
    r = b*u*fac
    absorb = (0.5_dp*z*z+d*u)*fac
    ! The emitted flux at each face weights the Planck radiance at
    ! that face by near and the opposite face by far. For an isothermal
    ! layer their sum must be the slab absorptance, 1 - r - t.
    if (depth <= tau_min) then
      far = 0.5_dp*absorb
    else
      q = s-e
      if (x < 0.01_dp) q = e*x*x*(1._dp/6+x*x*(1._dp/120+x*x*(1._dp/5040)))
      far = (q+0.5_dp*d*depth*p*p)*fac
    endif
    near = absorb-far
    ! Eliminate the interface between identical halves. Evaluate
    ! 1 - r as t + absorb to avoid cancellation at high reflectance.
    half_r = r
    gain = t/((t+absorb)*(1+r))
    t = t*gain
    absorb = absorb*(1+gain*(1+r))
    r = r*(1+t)
  end subroutine

  pure subroutine thermal_transfer(work, nz, tau, w0, gt, emissivity, has_hard_surface, tau_min, bplanck, fup, fdn)
    integer, intent(in) :: nz
    real(dp), intent(in) :: tau(nz), w0(nz), gt(nz), emissivity, tau_min, bplanck(nz+1)
    logical, intent(in) :: has_hard_surface
    real(dp), intent(out) :: fup(nz+1), fdn(nz+1)
    type(SlabWork), intent(inout) :: work
    real(dp) :: half_r, gain, far, near, up1, down1, up2, down2, albedo, source, depth, top, bottom
    integer :: i
    associate(r => work%r, t => work%t, absorb => work%absorption, su => work%up, sd => work%down)
      do i = 1,nz
        call thermal_layer(tau(i), w0(i), gt(i), tau_min, r(i), t(i), absorb(i), near, far, half_r, gain)
        ! Interior faces share radiances. At the top use the highest cell,
        ! and at the bottom use the existing lower boundary radiance.
        top = bplanck(i)
        bottom = bplanck(i+1)
        if (i > 1) top = 0.5_dp*(bplanck(i-1)+bplanck(i))
        if (i < nz) bottom = 0.5_dp*(bplanck(i)+bplanck(i+1))
        up1 = pi*(near*top + far*bplanck(i))
        down1 = pi*(near*bplanck(i) + far*top)
        up2 = pi*(near*bplanck(i) + far*bottom)
        down2 = pi*(near*bottom + far*bplanck(i))
        su(i) = up1 + gain*(up2+half_r*down1)
        sd(i) = down2 + gain*(down1+half_r*up2)
      enddo
      if (has_hard_surface) then
        albedo = 1-emissivity
        source = pi*emissivity*bplanck(nz+1)
      else
        albedo = 0
        source = bplanck(nz+1)
        depth = 0.5_dp*tau(nz)
        if (depth > tau_min) source = source+0.5_dp*(bplanck(nz+1)-bplanck(nz))/depth
        source = pi*source
      endif
      call add_slabs(nz, r, t, absorb, su, sd, albedo, source, fup, fdn)
    end associate
  end subroutine

  ! Differentiate net downward flux at all interfaces with optics fixed.
  ! db includes pi, quadrature weight and band width. The first dimension
  ! spans all temperature perturbations, ordered from TOA to surface.
  pure subroutine thermal_response_band(n, tau, w0, gt, emissivity, hard_surface, tau_min, db, response, src)
    integer, intent(in) :: n
    real(dp), intent(in) :: tau(n), w0(n), gt(n), emissivity, tau_min, db(n+1)
    logical, intent(in) :: hard_surface
    real(dp), intent(inout) :: response(n+1,n+1)
    real(dp), intent(out) :: src(n+1,n+1)
    real(dp) :: r(n), t, absorb, near, far, half_r, gain, depth, a, b, c, left, right
    real(dp) :: reflect, loss(n+1), down(n+1), trans(n), inv(n), sd(-1:1,n), fac
    integer :: i, m

    m = n+1
    src(:,m) = 0
    if (hard_surface) then
      reflect = 1-emissivity
      loss(m) = emissivity
      src(m,m) = emissivity*db(m)
    else
      reflect = 0
      loss(m) = 1
      src(m,m) = db(m)
      depth = 0.5_dp*tau(n)
      if (depth > tau_min) then
        src(m,m) = src(m,m)+0.5_dp*db(m)/depth
        src(n,m) = -0.5_dp*db(n)/depth
      endif
    endif
    ! As in add_slabs, U = reflect*D + source, with loss = 1-reflect.
    ! Only the source changes with temperature. Store its gradient in src.
    do i = n, 1, -1
      call thermal_layer(tau(i), w0(i), gt(i), tau_min, r(i), t, absorb, near, far, half_r, gain)
      inv(i) = 1/(loss(i+1)+reflect*(t+absorb))
      trans(i) = t*inv(i)
      fac = trans(i)*reflect
      loss(i) = absorb+trans(i)*(loss(i+1)+reflect*absorb)
      reflect = r(i)+t*fac
      src(:,i) = trans(i)*src(:,i+1)

      ! The upward source weights top, center, bottom by a,b,c. The
      ! downward source reverses these weights. Split shared faces.
      a = near+gain*half_r*far
      b = far+gain*near*(1+half_r)
      c = gain*far
      left = merge(0.5_dp,0._dp,i>1)
      right = merge(0.5_dp,1._dp,i<n)
      if (i > 1) then
        sd(-1,i) = left*c*db(i-1)
        src(i-1,i) = src(i-1,i)+left*a*db(i-1)+fac*sd(-1,i)
      endif
      sd(0,i) = (b+(1-left)*c+(1-right)*a)*db(i)
      sd(1,i) = right*a*db(i+1)
      src(i,i) = src(i,i)+(b+(1-left)*a+(1-right)*c)*db(i)+fac*sd(0,i)
      src(i+1,i) = src(i+1,i)+right*c*db(i+1)+fac*sd(1,i)
    enddo

    ! No incident thermal radiation. Recover d(D-U) = loss*dD - d(source).
    response(:,1) = response(:,1)-src(:,1)
    down = 0
    do i = 1,n
      down = trans(i)*down+(r(i)*inv(i))*src(:,i+1)
      if (i > 1) down(i-1) = down(i-1)+inv(i)*sd(-1,i)
      down(i:i+1) = down(i:i+1)+inv(i)*sd(0:1,i)
      response(:,i+1) = response(:,i+1)+loss(i+1)*down-src(:,i+1)
    enddo
  end subroutine

  pure subroutine solar_transfer(work, nz, tau_in, w0_in, gt_in, u0, Rsfc, amean, fup, fdn)
    integer, intent(in) :: nz
    real(dp), intent(in) :: tau_in(nz), w0_in(nz), gt_in(nz), u0, Rsfc
    real(dp), intent(out) :: amean(nz+1), fup(nz+1), fdn(nz+1)
    type(SlabWork), intent(inout) :: work
    real(dp) :: g, w, h, k, kap, x, y, e, v, p, s, z, u, fac, d, b, a, scat
    real(dp) :: direct_up, direct_dn, j, link, den, xu, xd, su_beam, sd_beam, mu_inv
    integer :: i
    mu_inv = 1/u0
    amean(1) = 1
    associate(r => work%r, t => work%t, absorb => work%absorption, su => work%up, sd => work%down)
      do i = 1,nz
        ! Delta scaling and quadrature in the *original* optical depth h.
        ! This avoids dividing by 1-w*g**2 in a conservative forward layer.
        g = gt_in(i)
        w = w0_in(i)
        h = tau_in(i)
        scat = w*(1-g)
        d = sq3*(1-w)
        b = (0.5_dp*sq3)*scat
        a = d+b
        k = sqrt(d*(d+2*b))
        kap = ((1-w)+scat*(1+g))*mu_inv
        x = h*k
        y = h*kap
        e = exp(-x)
        v = exp(-y)
        p = phi(x, e)
        s = 0.5_dp*p*(1+e)
        z = x*p
        u = h*s
        fac = 1/(0.5_dp*(1+e*e)+a*u)
        t(i) = e*fac
        r(i) = b*u*fac
        absorb(i) = (0.5_dp*z*z+d*u)*fac

        ! amean stores direct beam amplitude until the diffuse solve ends.
        amean(i+1) = amean(i)*v
        if (amean(i) == 0 .or. scat == 0 .or. h == 0) then
          su_beam = 0
          sd_beam = 0
        else
          ! Green-function integrals for a distributed beam source. The only
          ! near-resonance term is (exp(-x)-exp(-y))/(y-x), with limit exp(-x).
          j = phi(x+y, e*v)
          if (abs(y-x) < 0.01_dp) then
            link = e*phi_small(y-x)
          else
            link = (e-v)/(y-x)
          endif
          direct_up = 0.5_dp*scat*((1+g)-sq3*g*u0)
          direct_dn = 0.5_dp*scat*((1+g)+sq3*g*u0)
          den = 1/(k+kap)
          xu = ((a-k)*direct_up+b*direct_dn)*den
          xd = ((a-k)*direct_dn+b*direct_up)*den
          su_beam = (h*fac)*(direct_up*j+xu*(s-e*link))
          sd_beam = (h*fac)*(direct_dn*link+xd*(link-v*s))
        endif
        su(i) = amean(i)*su_beam
        sd(i) = amean(i)*sd_beam
      enddo
      call add_slabs(nz, r, t, absorb, su, sd, Rsfc, Rsfc*u0*amean(nz+1), fup, fdn)
      do i = 1, nz+1
        v = amean(i)
        amean(i) = v+sq3*(fup(i)+fdn(i))
        fdn(i) = fdn(i)+u0*v
      enddo
    end associate
  end subroutine
end module
