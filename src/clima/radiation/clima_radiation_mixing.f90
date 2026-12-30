! Random overlap with resort and rebin. The quadrature weights and the
! accumulation order are part of the approximation used by Photochem.
module clima_radiation_mixing
  use clima_const, only: dp
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: MixingPlan, MixingWork, init_mixing, init_mixing_work, mix_pair

  ! For coincident rows or columns the rank is known in advance. These
  ! coefficients retain the effect of rounded (slightly non-unit) weights.
  type :: BinOverlap
    integer, allocatable :: last(:), index(:)
    real(dp), allocatable :: coefficient(:)
  end type

  type :: MixingPlan
    private
    integer :: n
    real(dp), allocatable :: product(:), edge(:), inverse(:)
    type(BinOverlap) :: repeated
  end type

  type :: MixingWork
    private
    integer, allocatable :: rank(:), left(:)
    real(dp), allocatable :: depth(:)
  end type

contains

  subroutine init_mixing(plan, weights, err)
    type(MixingPlan), intent(out) :: plan
    real(dp), intent(in) :: weights(:)
    character(:), allocatable, intent(out) :: err
    integer :: i, n

    n = size(weights)
    if (n < 1 .or. any(.not.ieee_is_finite(weights)) .or. any(weights <= 0) &
        .or. abs(sum(weights)-1) > 1.e-5_dp) then
      err = 'Expected positive k weights summing to one'
      return
    endif
    plan%n = n
    allocate(plan%product(n*n), plan%edge(0:n), plan%inverse(n))
    plan%edge(0) = 0
    do i = 1,n
      plan%product((i-1)*n+1:i*n) = weights(i)*weights
      plan%edge(i) = plan%edge(i-1) + weights(i)
      if (plan%edge(i) <= plan%edge(i-1)) then
        err = 'Unresolved k distribution weight'
        return
      endif
      plan%inverse(i) = 1/(plan%edge(i)-plan%edge(i-1))
    enddo
    ! Transposing the traversal gives identical products w(i)*w(j).
    call build_overlap(n, plan%product, plan%edge, plan%inverse, plan%repeated)
  end subroutine

  subroutine init_mixing_work(plan, work)
    type(MixingPlan), intent(in) :: plan
    type(MixingWork), intent(out) :: work
    integer :: m
    m = plan%n**2
    allocate(work%rank(m), work%left(m), work%depth(m))
  end subroutine

  subroutine build_overlap(n, weights, edge, inverse, overlap)
    integer, intent(in) :: n
    real(dp), intent(in) :: weights(:), edge(0:), inverse(:)
    type(BinOverlap), intent(out) :: overlap
    integer :: j, k, r
    real(dp) :: left, right

    allocate(overlap%last(n), overlap%index(n*n+n), overlap%coefficient(n*n+n))
    left = 0
    r = 0
    k = 1
    do j = 1,n*n
      right = left + weights(j)
      do while (left < right)
        r = r+1
        overlap%index(r) = (j-1)/n+1
        overlap%coefficient(r) = (min(right,edge(k))-max(left,edge(k-1)))*inverse(k)
        if (left < edge(k-1) .and. right > edge(k)) overlap%coefficient(r) = 1
        overlap%last(k) = r
        if (right < edge(k)) exit
        k = k+1
        if (k > n) return
        if (right == edge(k-1)) exit
      enddo
      left = right
    enddo
    overlap%last(k:n) = r
  end subroutine

  pure subroutine apply_overlap(overlap, x, offset, result)
    type(BinOverlap), intent(in) :: overlap
    real(dp), intent(in) :: x(:), offset
    real(dp), intent(out) :: result(:)
    real(dp) :: total
    integer :: j, k, first
    first = 1
    do k = 1,size(result)
      total = 0
      do j = first,overlap%last(k)
        total = total + overlap%coefficient(j)*(x(overlap%index(j))+offset)
      enddo
      result(k) = total
      first = overlap%last(k)+1
    enddo
  end subroutine

  ! Adding one constant to a sorted row preserves its order. Merge rows
  ! stably to keep equal depths in the original gas and quadrature order.
  pure subroutine rank_rows(n, x, ordered, rank, left)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(:)
    logical, intent(in) :: ordered
    integer, intent(out) :: rank(:), left(:)
    integer :: i, j, first, width, mid, last, l, r, p
    do i = 1,n*n
      rank(i) = i
    enddo
    if (.not.ordered) then
      do first = 0,n*n-1,n
        do i = first+2,first+n
          j = i
          do while (j > first+1)
            if (x(rank(j-1)) <= x(i)) exit
            rank(j) = rank(j-1)
            j = j-1
          enddo
          rank(j) = i
        enddo
      enddo
    endif
    width = n
    do while (width < n*n)
      do first = 1,n*n-width,2*width
        mid = first+width-1
        if (x(rank(mid)) <= x(rank(mid+1))) cycle
        last = min(n*n,mid+width)
        left(:width) = rank(first:mid)
        l = 1
        r = mid+1
        p = first
        do while (l <= width .and. r <= last)
          if (x(left(l)) <= x(rank(r))) then
            rank(p) = left(l)
            l = l+1
          else
            rank(p) = rank(r)
            r = r+1
          endif
          p = p+1
        enddo
        if (l <= width) rank(p:last) = left(l:width)
      enddo
      width = width*2
    enddo
  end subroutine

  pure subroutine mix_pair(plan, work, a, b, result)
    type(MixingPlan), intent(in) :: plan
    type(MixingWork), intent(inout) :: work
    real(dp), intent(in) :: a(:), b(:)
    real(dp), intent(out) :: result(:)
    integer :: i, n, j, k, p
    real(dp) :: left, right, v, total

    n = plan%n
    if (all(b == b(1))) then
      if (all(a(2:) >= a(:n-1))) then
        call apply_overlap(plan%repeated, a, b(1), result)
        return
      endif
    else if (all(a == a(1))) then
      ! Rounded ties here would change the order of the product weights.
      if (all(a(1)+b(2:) > a(1)+b(:n-1))) then
        call apply_overlap(plan%repeated, b, a(1), result)
        return
      endif
    endif
    do i = 1,n
      work%depth((i-1)*n+1:i*n) = a(i)+b
    enddo
    call rank_rows(n, work%depth, all(b(2:) >= b(:n-1)), work%rank, work%left)

    ! Accumulate the arithmetic mean in each output probability interval.
    k = 1
    left = 0
    total = 0
    result = 0
    do j = 1,n*n
      p = work%rank(j)
      v = work%depth(p)
      right = left+plan%product(p)
      if (right < plan%edge(k)) then
        total = total + ((right-left)*plan%inverse(k))*v
      else
        result(k) = total + ((plan%edge(k)-left)*plan%inverse(k))*v
        k = k+1
        if (k > n) return
        do while (right > plan%edge(k))
          result(k) = v
          k = k+1
          if (k > n) return
        enddo
        total = ((right-plan%edge(k-1))*plan%inverse(k))*v
      endif
      left = right
    enddo
    result(k) = total
  end subroutine
end module
