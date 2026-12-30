module clima_rce_thermo
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp, Rgas
  use clima_types, only: Species
  use clima_eqns, only: heat_capacity_eval
  use clima_rce_dry, only: RCEDryMix
  implicit none
  private
  public :: lift_parcel, rain_cap, mixture_heat_capacity

contains

  ! Only gases present at this level need thermodynamic data here.
  ! Check trial profiles before radiation so that invalid proposals can
  ! be retried with a smaller step or a different derivative perturbation.
  subroutine mixture_heat_capacity(gases,t,x,cp,good)
    type(Species), intent(in) :: gases
    real(dp), intent(in) :: t,x(:)
    real(dp), intent(out) :: cp
    logical, intent(out) :: good
    integer :: j
    real(dp) :: raw
    logical :: found

    good=.false.
    cp=0
    do j=1,size(x)
      if (x(j)==0) cycle
      call heat_capacity_eval(gases%g(j)%thermo,t,found,raw)
      if (.not.found) return
      if (.not.ieee_is_finite(raw)) return
      cp=cp+x(j)*raw
    enddo
    if (.not.ieee_is_finite(cp)) return
    good=cp>0
  end subroutine

  ! Ascend in log pressure, with immediate rainout. path stores neutral
  ! temperatures at substep endpoints for the stable-layer reconstruction.
  subroutine lift_parcel(gases,rh,p0,t0,x0,p1,path,x1,good,mix)
    type(RCEDryMix), optional, intent(in) :: mix
    type(Species), intent(inout) :: gases
    real(dp), intent(in) :: rh(:),p0,t0,x0(:),p1
    real(dp), intent(out) :: path(:),x1(:)
    logical, intent(out) :: good
    real(dp) :: x(size(x0)),t,h
    integer :: i

    good=.false.
    if (size(path)<1.or.p1<=0.or.p1>=p0) return
    h=log(p0/p1)/size(path)
    t=t0
    x=x0
    do i=1,size(path)
      ! Use the prescribed dry heat capacity at the midpoint of this lift.
      if (present(mix)) call mix%apply(p0*exp(-(i-0.5_dp)*h),x)
      call rain_step(gases,rh,t,x,p0*exp(-i*h),h,path(i),x1,good,mix)
      if (.not.good) return
      x=x1
      t=path(i)
    enddo
    if (present(mix)) call mix%apply(p1,x1)
  end subroutine

  ! Finite log-pressure parcel step. One mole enters. Unknowns are
  ! z = ln(T_in/T_out) and s = total condensed moles. No dry denominator.
  subroutine rain_step(gases,rh,tin,f,pr,h,tout,g,good,mix)
    type(RCEDryMix), optional, intent(in) :: mix
    type(Species), intent(inout) :: gases
    real(dp), intent(in) :: rh(:)
    real(dp),intent(in) :: tin,f(:),pr,h
    real(dp),intent(out) :: tout,g(:)
    logical,intent(out) :: good
    real(dp) :: z,s,cm,beta(size(f)),a(size(f)),der(size(f)),loss(size(f)),b(size(f))
    real(dp) :: e1,e2,r11,r12,r21,r22,det,ds,dz,tm,xm(size(f)),raw,fac,crossing
    integer :: j,it
    logical :: found
    good=.false.
    z=0
    s=0
    g=f
    do it=1,40
      if (.not.ieee_is_finite(z).or.abs(z)>1.or..not.ieee_is_finite(s)) return
      tm=tin*exp(-z/2)
      tout=tin*exp(-z)
      xm=(f+g)/2
      cm=0
      a=0
      der=0
      beta=0
      loss=0
      if (.not.ieee_is_finite(tout).or..not.ieee_is_finite(tm)) return
      if (tout<=0.or.tm<=0.or.abs(s)>.5_dp) return
      do j=1,size(f)
        if(f(j)<=0) cycle
        call heat_capacity_eval(gases%g(j)%thermo,tm,found,raw)
        if(.not.found) return
        if(.not.ieee_is_finite(raw)) return
        cm=cm+xm(j)*raw/(Rgas*1e-7_dp)
        if (present(mix)) then
          if (mix%forced(j)) cycle
        endif
        if(.not.allocated(gases%g(j)%sat)) cycle
        associate(sp=>gases%g(j)%sat)
          raw=rh(j)*sp%sat_pressure(tout)/pr
          if(raw*(1-s)>=f(j)) cycle
          beta(j)=sp%latent_heat(tm)*sp%mu/(Rgas*tm)
          ! Integrate beta over temperature if the step crosses the triple point.
          if(tout<sp%T_triple.and.tin>sp%T_triple.and.z>1e-12_dp) then
            beta(j)=log(sp%sat_pressure(tin)/sp%sat_pressure(tout))/z
          endif
          a(j)=raw
          der(j)=f(j)*sp%latent_heat(tout)*sp%mu/(Rgas*tout)
          loss(j)=f(j)-(1-s)*raw
        end associate
      enddo
      if (.not.ieee_is_finite(cm)) return
      if (cm<=0) return
      fac=1/(1-s/2)
      b=beta*fac
      e1=s-sum(loss)
      e2=cm*z+dot_product(b,loss)-h
      ! Avoid subtractive cancellation when a vapor becomes very dilute.
      g=merge(a,f/(1-s),loss>0)
      ! Scale the energy residual by its temperature derivative near criticality.
      if(abs(e1)<2e-12_dp.and.abs(e2)<2e-12_dp+8*epsilon(z)*dot_product(b,der)) then
        g=g/sum(g)
        good=.true.
        return
      endif
      ! Semismooth Newton, lag midpoint coefficients in the 2 by 2 derivative.
      r11=1-sum(a)
      r12=-sum(der)
      r21=dot_product(b,a)+dot_product(b,loss)*fac/2
      r22=cm+dot_product(b,der)
      det=r11*r22-r12*r21
      if(det<=0) return
      ds=(-r22*e1+r12*e2)/det
      dz=(r21*e1-r11*e2)/det
      ! The supercritical saturation fit has a very steep derivative.
      ! Stop a cooling Newton update at its kink before changing branches.
      if (dz>0) then
        do j=1,size(f)
          if (present(mix)) then
            if (mix%forced(j)) cycle
          endif
          if (f(j)<=0.or..not.allocated(gases%g(j)%sat)) cycle
          ! Stay on the incoming side even after exp and log roundoff.
          crossing=log(tin/gases%g(j)%sat%T_critical)-4*epsilon(z)
          if (crossing>z.and.crossing<z+dz) then
            ds=ds*(crossing-z)/dz
            dz=crossing-z
          endif
        enddo
      endif
      z=z+dz
      s=s+ds
    enddo
  end subroutine

  ! Normalize after removing only enough vapor to obey the endpoint caps.
  subroutine rain_cap(gases,rh,t,pr,f,good,mix)
    type(RCEDryMix), optional, intent(in) :: mix
    type(Species), intent(inout) :: gases
    real(dp), intent(in) :: rh(:)
    real(dp), intent(in) :: t,pr
    real(dp), intent(inout) :: f(:)
    real(dp) :: a(size(f)),scale0,dry,room
    logical :: good,wet(size(f)),next(size(f))
    integer :: j
    good=.true.
    a=2
    do j=1,size(f)
      if(f(j)<=0) cycle
      if (present(mix)) then
        if (mix%forced(j)) cycle
      endif
      if(allocated(gases%g(j)%sat)) a(j)=min(2._dp,rh(j)*gases%g(j)%sat%sat_pressure(t)/pr)
    enddo
    wet=.false.
    scale0=1
    do
      next=wet.or.scale0*f>a
      if(all(next.eqv.wet)) exit
      wet=next
      room=1-sum(a,mask=wet)
      dry=sum(f,mask=.not.wet)
      if(dry<=0.or.room<=0) then
        good=.false.
        return
      endif
      scale0=room/dry
    enddo
    f=merge(a,scale0*f,wet)
  end subroutine
end module
