!> Search spaces of sambo (sambo._space): real, integer and categorical dimensions.
!> Integer dimensions take bounds [lo, hi) as in sambo; categorical dimensions are
!> searched as the indices 0 .. n-1 of their labels. Optimizers work on real
!> vectors; inverse_transform rounds integer and categorical coordinates and clips
!> all to the bounds, giving the points passed to the objective.
module sambo_space
use sambo_util, only: dp, sambo_error
implicit none
private
public :: dimension_t, space_t, real_dim, int_dim, cat_dim, kind_real, kind_int, kind_cat, &
   make_space

integer, parameter :: kind_real = 1, kind_int = 2, kind_cat = 3

!> one dimension of a search space
type :: dimension_t
   integer :: kind = kind_real
   real(kind=dp) :: lo = 0, hi = 0                  !< as given (hi exclusive for integers)
   character(len=64), allocatable :: labels(:)       !< categorical values
end type dimension_t

!> a search space
type :: space_t
   type(dimension_t), allocatable :: dims(:)
   real(kind=dp), allocatable :: bounds(:, :)        !< (dim, [lower, upper]) as searched
contains
   procedure :: n => space_n
   procedure :: all_real => space_all_real
   procedure :: inverse_transform => space_inverse_transform
   procedure :: inverse_transform_rows => space_inverse_transform_rows
   procedure :: label => space_label
   procedure :: index_of => space_index_of
end type space_t

contains

!> a real dimension in [lo, hi]
function real_dim(lo, hi) result(d)
real(kind=dp), intent(in) :: lo, hi
type(dimension_t) :: d
d = dimension_t()
d%kind = kind_real
d%lo = lo
d%hi = hi
end function real_dim

!> an integer dimension with values lo, lo+1, ..., hi-1
function int_dim(lo, hi) result(d)
integer, intent(in) :: lo, hi
type(dimension_t) :: d
d = dimension_t()
d%kind = kind_int
d%lo = lo
d%hi = hi
end function int_dim

!> a categorical dimension with the given (distinct) labels
function cat_dim(labels) result(d)
character(len=*), intent(in) :: labels(:)
type(dimension_t) :: d
integer :: i, j
d = dimension_t()
d%kind = kind_cat
allocate (d%labels(size(labels)))
d%labels = labels
do i = 1, size(labels)
   do j = 1, i - 1
      if (labels(i) == labels(j)) call sambo_error('Non-unique object values: '//trim(labels(i)))
   end do
end do
d%lo = 0
d%hi = size(labels) - 1
end function cat_dim

!> a space of the dimensions
function make_space(dims) result(s)
type(dimension_t), intent(in) :: dims(:)
type(space_t) :: s
integer :: i
s%dims = dims
allocate (s%bounds(size(dims), 2))
do i = 1, size(dims)
   select case (dims(i)%kind)
   case (kind_int)
      s%bounds(i, :) = [dims(i)%lo, dims(i)%hi - 1]
   case (kind_cat)
      s%bounds(i, :) = [0.0_dp, real(size(dims(i)%labels) - 1, dp)]
   case default
      s%bounds(i, :) = [dims(i)%lo, dims(i)%hi]
   end select
   if (s%bounds(i, 1) > s%bounds(i, 2)) call sambo_error('Numeric bounds require lb <= ul')
end do
end function make_space

pure integer function space_n(self)
class(space_t), intent(in) :: self
space_n = size(self%dims)
end function space_n

logical function space_all_real(self)
class(space_t), intent(in) :: self
integer :: i
space_all_real = all([(self%dims(i)%kind == kind_real, i=1, size(self%dims))])
end function space_all_real

!> a searched point as passed to the objective: integer and categorical
!> coordinates rounded (half to even, as numpy), all clipped to the bounds
function space_inverse_transform(self, x) result(y)
class(space_t), intent(in) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: y(size(x))
integer :: i
do i = 1, size(x)
   y(i) = min(max(x(i), self%bounds(i, 1)), self%bounds(i, 2))
   if (self%dims(i)%kind /= kind_real) then
      if (self%dims(i)%kind == kind_cat) y(i) = x(i)
      y(i) = round_half_even(y(i))
      y(i) = min(max(y(i), self%bounds(i, 1)), self%bounds(i, 2))
   end if
end do
end function space_inverse_transform

function space_inverse_transform_rows(self, x) result(y)
class(space_t), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1), size(x, 2))
integer :: k
do k = 1, size(x, 1)
   y(k, :) = self%inverse_transform(x(k, :))
end do
end function space_inverse_transform_rows

!> the label of categorical coordinate value v of dimension i
function space_label(self, i, v) result(s)
class(space_t), intent(in) :: self
integer, intent(in) :: i
real(kind=dp), intent(in) :: v
character(len=:), allocatable :: s
character(len=32) :: buf
if (self%dims(i)%kind == kind_cat) then
   s = trim(self%dims(i)%labels(nint(v) + 1))
else if (self%dims(i)%kind == kind_int) then
   write (buf, '(i0)') nint(v)
   s = trim(buf)
else
   write (buf, '(g0)') v
   s = trim(buf)
end if
end function space_label

!> the index (0-based, as searched) of a categorical label of dimension i
integer function space_index_of(self, i, label) result(k)
class(space_t), intent(in) :: self
integer, intent(in) :: i
character(len=*), intent(in) :: label
integer :: j
do j = 1, size(self%dims(i)%labels)
   if (self%dims(i)%labels(j) == label) then
      k = j - 1
      return
   end if
end do
k = -1
call sambo_error('unknown categorical value '//trim(label))
end function space_index_of

elemental real(kind=dp) function round_half_even(x) result(r)
real(kind=dp), intent(in) :: x
real(kind=dp) :: f
f = floor(x)
if (x - f > 0.5_dp) then
   r = f + 1
else if (x - f < 0.5_dp) then
   r = f
else if (mod(f, 2.0_dp) == 0) then
   r = f
else
   r = f + 1
end if
end function round_half_even

end module sambo_space
