! Packed, read-only spectral data. Per-column scratch lives in RadiationWork.
module clima_radiation_tables
  use ieee_arithmetic, only: ieee_is_finite
  use clima_const, only: dp
  use clima_radiation_mixing, only: MixingPlan
  implicit none
  private
  public :: TAU_MODE_DZ, TAU_MODE_DLOG10P, SolarChannel, IRChannel, max_w0, max_gt, tau_min
  public :: CustomOptics, ClimaRadtranWrk, RTChannel, LineTable, ParticleTable, RadiationModel
  public :: Interval, locate, valid_axis, add_knots

  enum, bind(c)
    enumerator :: TAU_MODE_DZ = 1, TAU_MODE_DLOG10P = 2
  end enum

  real(dp), parameter :: max_w0 = 0.99999_dp
  real(dp), parameter :: max_gt = 0.999999_dp
  real(dp), parameter :: tau_min = 1.0e-20_dp

  type :: CustomOptics
    integer :: mode = TAU_MODE_DZ
    real(dp), allocatable :: logp(:), extinction(:,:), albedo(:,:), asymmetry(:,:)
  end type

  enum, bind(c)
    enumerator :: SolarChannel, IRChannel
  end enum

  !> Radiative-transfer results for one spectral channel.
  !!
  !! Vertical index 1 is the lower boundary and index `nz+1` is the
  !! top-of-atmosphere boundary. Spectral indices follow the corresponding
  !! `RTChannel` bins.
  type :: ClimaRadtranWrk

    !> Upward and downward spectral flux densities at layer boundaries, shape
    !! `(nz+1,nw)` (mW/m^2/Hz).
    real(dp), allocatable :: fup_a(:,:), fdn_a(:,:)
    !> Upward and downward spectrally integrated fluxes at layer boundaries,
    !! shape `(nz+1)` (mW/m^2).
    real(dp), allocatable :: fup_n(:), fdn_n(:)
    !> Mean photon intensity, shape `(nz+1,nw)` (photons/cm^2/s). Only populated
    !! for solar radiative transfer.
    real(dp), allocatable :: amean(:,:)
    !> Band optical thickness, shape `(nz,nw)` (dimensionless).
    real(dp), allocatable :: tau_band(:,:)

  end type

  !> Spectral-grid metadata for one radiative-transfer channel.
  type :: RTChannel
    integer :: channel_type !! `SolarChannel` or `IRChannel`.
    integer :: ind_start, ind_end !! Inclusive indices into the full opacity grid.
    integer :: nw !! Number of spectral bins.
    real(dp), allocatable :: wavl(:) !! Spectral-bin edges, shape `(nw+1)` (nm).
    real(dp), allocatable :: freq(:) !! Spectral-bin edges, shape `(nw+1)` (Hz).
  end type


  type :: Interval
    integer :: lo
    real(dp) :: fraction
  end type

  type :: LineTable
    integer :: gas, grid
    real(dp), allocatable :: logp(:), temperature(:)
    real(dp), allocatable :: logk(:,:,:,:) ! k point varies fastest
  end type

  type :: ParticleTable
    integer :: particle
    real(dp), allocatable :: radius(:)
    real(dp), allocatable :: values(:,:,:) ! extinction efficiency, albedo, asymmetry
  end type

  type :: RadiationModel
    integer :: nbands, ngas
    real(dp), allocatable :: wavl(:) ! all bin edges (nm)
    character(:), allocatable :: description
    real(dp), allocatable :: weights(:)
    type(MixingPlan) :: mixing
    type(LineTable), allocatable :: line(:)
    ! A union of the native temperature knots preserves every linear
    ! segment of log cross section, including constant extrapolation.
    real(dp), allocatable :: temperature(:), absorption(:,:,:)
    integer, allocatable :: pair(:,:), ray_gas(:), photo_gas(:)
    real(dp), allocatable :: rayleigh(:,:), photo(:,:)
    integer :: water = 0
    type(ParticleTable), allocatable :: particles(:)
  end type

contains

  pure function locate(axis, value) result(pos)
    real(dp), intent(in) :: axis(:), value
    type(Interval) :: pos
    integer :: lo, hi, mid
    lo = 1
    hi = size(axis)
    do while (hi-lo > 1)
      mid = (lo+hi)/2
      if (value < axis(mid)) then
        hi = mid
      else
        lo = mid
      endif
    enddo
    pos%lo = lo
    pos%fraction = (min(axis(hi),max(axis(lo),value))-axis(lo))/(axis(hi)-axis(lo))
  end function

  pure logical function valid_axis(x)
    real(dp), intent(in) :: x(:)
    valid_axis = size(x) >= 2 .and. all(ieee_is_finite(x)) .and. all(x(2:) > x(:size(x)-1))
  end function

  subroutine add_knots(values, knots, count)
    real(dp), intent(in) :: values(:)
    real(dp), intent(inout) :: knots(:)
    integer, intent(inout) :: count
    integer :: i, j
    do i = 1,size(values)
      do j = 1,count
        if (knots(j) >= values(i)) exit
      enddo
      if (j <= count) then
        if (knots(j) == values(i)) cycle
      endif
      knots(j+1:count+1) = knots(j:count)
      knots(j) = values(i)
      count = count+1
    enddo
  end subroutine

end module
