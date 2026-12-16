!> Utilities of fsambo, a translation of sambo (Copyright (c) Kernc, AGPL-3.0;
!> https://github.com/sambo-optimization/sambo): objectives, constraints and
!> callbacks as abstract types, random numbers, the recording objective wrapper,
!> results, initial populations and KDE-weighted sampling.
module sambo_util
use, intrinsic :: iso_fortran_env, only: int64
use scifort_kinds, only: dp
use scifort_random, only: rng_state, rng_seed
use scifort_qmc, only: qmc_latin_hypercube, qmc_latin_hypercube_init, qmc_status_success
use scifort_gaussian_kde, only: gaussian_kde, gaussian_kde_init, gaussian_kde_status_success
use sklearn_legacy_rng, only: legacy_random_state
implicit none
private
public :: dp, objective_t, constraint_t, callback_t, sambo_rng, optimize_result, eval_wrapper, &
   sambo_error, float32_precision, int32_max, initialize_population, sample_population, &
   filter_valid_points, recompute_kde, weighted_uniform_sampling, argsort, is_valid, &
   stop_none, stop_callback, stop_max_nfev, stop_tolerance, nan_value, inf_value, ptp

real(kind=dp), parameter :: float32_precision = 1.0e-6_dp  !< 10**-(float32 decimal precision)
integer, parameter :: int32_max = huge(1)
integer, parameter :: stop_none = 0, stop_callback = 1, stop_max_nfev = 2, stop_tolerance = 3

!> an objective function to minimize: f(x) for a point x (in the user's space)
type, abstract :: objective_t
contains
   procedure(objective_f), deferred :: f
end type objective_t

!> a constraint: ok(x) is true for admissible points
type, abstract :: constraint_t
contains
   procedure(constraint_ok), deferred :: ok
end type constraint_t

!> a callback after each evaluation: return true to stop the optimization
type, abstract :: callback_t
contains
   procedure(callback_call), deferred :: call
end type callback_t

!> the result of an optimization (sambo's OptimizeResult): xv and funv are all
!> points evaluated (rows of xv) and their values
type :: optimize_result
   logical :: success = .false.
   character(len=:), allocatable :: message
   real(kind=dp), allocatable :: x(:), xv(:, :), funv(:)
   real(kind=dp) :: fun = 0
   integer :: nit = 0, nfev = 0
end type optimize_result

abstract interface
   real(kind=dp) function objective_f(self, x)
      import :: objective_t, dp
      class(objective_t), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:)
   end function objective_f
   logical function constraint_ok(self, x)
      import :: constraint_t, dp
      class(constraint_t), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:)
   end function constraint_ok
   logical function callback_call(self, res)
      import :: callback_t, optimize_result
      class(callback_t), intent(inout) :: self
      type(optimize_result), intent(in) :: res
   end function callback_call
end interface

!> random numbers: numpy's legacy RandomState for sambo's own draws, and
!> scifort's generator for its samplers and the KDE
type :: sambo_rng
   type(legacy_random_state) :: np
   type(rng_state) :: sf
contains
   procedure :: seed => rng_seed_both
   procedure :: uniform => rng_uniform_ab
   procedure :: randint => rng_randint
end type sambo_rng

!> records every evaluation of an objective (sambo's _ObjectiveFunctionWrapper);
!> instead of raising exceptions it sets stop (stop_*) and the optimizers return
type :: eval_wrapper
   class(objective_t), pointer :: fun => null()
   class(callback_t), pointer :: callback => null()
   integer :: max_nfev = 0, n_iter_no_change = 0, stop = stop_none, n = 0
   real(kind=dp) :: tol = -1
   real(kind=dp), allocatable :: xv(:, :), funv(:)
contains
   procedure :: call => wrapper_call
   procedure :: nfev => wrapper_nfev
   procedure :: result => wrapper_result
end type eval_wrapper

contains

subroutine sambo_error(msg)
character(len=*), intent(in) :: msg
write (*, '(a)') 'fsambo error: '//trim(msg)
error stop 1
end subroutine sambo_error

real(kind=dp) function nan_value()
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
nan_value = ieee_value(1.0_dp, ieee_quiet_nan)
end function nan_value

real(kind=dp) function inf_value()
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
inf_value = ieee_value(1.0_dp, ieee_positive_inf)
end function inf_value

!> the range (max - min) of each column of x
function ptp(x) result(r)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: r(size(x, 2))
r = maxval(x, dim=1) - minval(x, dim=1)
end function ptp

subroutine rng_seed_both(self, seed)
class(sambo_rng), intent(inout) :: self
integer, intent(in) :: seed
call self%np%seed(seed)
call rng_seed(self%sf, seed)
end subroutine rng_seed_both

!> uniform in [a, b) (numpy's RandomState.uniform)
real(kind=dp) function rng_uniform_ab(self, a, b) result(u)
class(sambo_rng), intent(inout) :: self
real(kind=dp), intent(in) :: a, b
u = a + (b - a)*self%np%uniform()
end function rng_uniform_ab

!> a random integer in [0, n)
integer function rng_randint(self, n) result(k)
class(sambo_rng), intent(inout) :: self
integer, intent(in) :: n
k = min(int(self%np%uniform()*n), n - 1)
end function rng_randint

logical function is_valid(constraints, x)
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), intent(in) :: x(:)
is_valid = .true.
if (present(constraints)) is_valid = constraints%ok(x)
end function is_valid

integer function wrapper_nfev(self)
class(eval_wrapper), intent(in) :: self
wrapper_nfev = self%n
end function wrapper_nfev

!> evaluate and record f(x); sets self%stop when the callback asks to stop, the
!> evaluation budget is spent or the n_iter_no_change best values are within tol
real(kind=dp) function wrapper_call(self, x) result(y)
class(eval_wrapper), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: tx(:, :), tf(:), best(:)
type(optimize_result) :: r
integer :: cap
y = self%fun%f(x)
if (.not. allocated(self%funv)) allocate (self%xv(16, size(x)), self%funv(16))
if (self%n == size(self%funv)) then
   cap = 2*size(self%funv)
   allocate (tx(cap, size(x)), tf(cap))
   tx(1:self%n, :) = self%xv(1:self%n, :)
   tf(1:self%n) = self%funv(1:self%n)
   call move_alloc(tx, self%xv)
   call move_alloc(tf, self%funv)
end if
self%n = self%n + 1
self%xv(self%n, :) = x
self%funv(self%n) = y
if (associated(self%callback)) then
   r%success = .false.
   r%message = 'Intermediate result'
   r%x = x
   r%fun = y
   r%nfev = self%n
   r%xv = self%xv(1:self%n, :)
   r%funv = self%funv(1:self%n)
   if (self%callback%call(r)) then
      self%stop = stop_callback
      return
   end if
end if
if (self%n == self%max_nfev) then
   self%stop = stop_max_nfev
   return
end if
if (self%tol >= 0 .and. self%n_iter_no_change > 0 .and. self%n >= self%n_iter_no_change) then
   best = smallest(self%funv(1:self%n), self%n_iter_no_change)
   if (best(1) <= best(size(best)) .and. best(size(best)) - best(1) < self%tol) &
      self%stop = stop_tolerance
end if
end function wrapper_call

!> the k smallest values, ascending
function smallest(v, k) result(s)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: k
real(kind=dp), allocatable :: s(:)
integer, allocatable :: idx(:)
idx = argsort(v)
s = v(idx(1:min(k, size(v))))
end function smallest

!> the result with the best point recorded
function wrapper_result(self, success, message, nit) result(r)
class(eval_wrapper), intent(in) :: self
logical, intent(in) :: success
character(len=*), intent(in) :: message
integer, intent(in) :: nit
type(optimize_result) :: r
integer :: i
r%success = success
r%message = message
r%nit = nit
r%nfev = self%n
r%xv = self%xv(1:self%n, :)
r%funv = self%funv(1:self%n)
i = minloc(r%funv, dim=1)
r%x = r%xv(i, :)
r%fun = r%funv(i)
end function wrapper_result

!> the permutation sorting v ascending (stable merge sort; NaN last)
function argsort(v) result(idx)
real(kind=dp), intent(in) :: v(:)
integer :: idx(size(v))
integer :: tmp(size(v)), w, lo, mid, hi, i, j, k
idx = [(i, i=1, size(v))]
w = 1
do while (w < size(v))
   lo = 1
   do while (lo <= size(v))
      mid = min(lo + w - 1, size(v))
      hi = min(lo + 2*w - 1, size(v))
      i = lo; j = mid + 1; k = lo
      do while (i <= mid .and. j <= hi)
         if (less(v(idx(j)), v(idx(i)))) then
            tmp(k) = idx(j); j = j + 1
         else
            tmp(k) = idx(i); i = i + 1
         end if
         k = k + 1
      end do
      do while (i <= mid)
         tmp(k) = idx(i); i = i + 1; k = k + 1
      end do
      do while (j <= hi)
         tmp(k) = idx(j); j = j + 1; k = k + 1
      end do
      lo = lo + 2*w
   end do
   idx = tmp
   w = 2*w
end do
contains
logical function less(a, b)
real(kind=dp), intent(in) :: a, b
if (b /= b) then
   less = a == a
else
   less = a < b
end if
end function less
end function argsort

!> the rows of x that satisfy the constraints
function filter_valid_points(constraints, x) result(y)
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: y(:, :)
logical :: m(size(x, 1))
integer :: i
if (.not. present(constraints)) then
   y = x
   return
end if
do i = 1, size(x, 1)
   m(i) = constraints%ok(x(i, :))
end do
y = x(pack([(i, i=1, size(x, 1))], m), :)
end function filter_valid_points

!> an initial population of n points: the valid rows of x0, then Latin hypercube
!> samples within bounds (rows lower, upper) that satisfy the constraints
function initialize_population(bounds, n, rng, constraints, x0) result(pop)
real(kind=dp), intent(in) :: bounds(:, :)
integer, intent(in) :: n
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), intent(in), optional :: x0(:, :)
real(kind=dp), allocatable :: pop(:, :)
type(qmc_latin_hypercube) :: lhs
real(kind=dp), allocatable :: s(:, :), v(:, :)
integer :: d, need, it, status, j, have
if (n < 1) call sambo_error('initialize_population: n must be at least 1')
d = size(bounds, 1)
allocate (pop(0, d))
if (present(x0)) then
   if (size(x0) > 0) pop = filter_valid_points(constraints, x0)
end if
need = n - size(pop, 1)
call qmc_latin_hypercube_init(lhs, d, status, scramble=.true.)
if (status /= qmc_status_success) call sambo_error('Latin hypercube initialization failed')
do it = 1, 100000
   if (need <= 0) exit
   allocate (s(need, d))
   call lhs%random(rng%sf, need, s, status)
   if (status /= qmc_status_success) call sambo_error('Latin hypercube sampling failed')
   do j = 1, d
      s(:, j) = bounds(j, 1) + s(:, j)*(bounds(j, 2) - bounds(j, 1))
   end do
   v = filter_valid_points(constraints, s)
   deallocate (s)
   if (size(v, 1) == 0) cycle
   pop = vstack(pop, v)
   have = size(pop, 1)
   if (have >= n) exit
end do
if (size(pop, 1) < n) call sambo_error('Constraints seemingly cannot be satisfied')
pop = pop(1:n, :)
end function initialize_population

!> n points uniform within bounds that satisfy the constraints
function sample_population(bounds, n, rng, constraints) result(x)
real(kind=dp), intent(in) :: bounds(:, :)
integer, intent(in) :: n
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), allocatable :: x(:, :)
real(kind=dp), allocatable :: s(:, :), v(:, :), acc(:, :)
integer :: d, it, i, j
d = size(bounds, 1)
allocate (acc(0, d), s(n, d))
do it = 1, 100000
   do i = 1, n
      do j = 1, d
         s(i, j) = rng%uniform(bounds(j, 1), bounds(j, 2))
      end do
   end do
   v = filter_valid_points(constraints, s)
   if (size(v, 1) == n .and. size(acc, 1) == 0) then
      x = v
      return
   end if
   if (size(v, 1) == 0) cycle
   acc = vstack(acc, v)
   if (size(acc, 1) >= n) exit
end do
if (size(acc, 1) < n) call sambo_error('Constraints seemingly cannot be satisfied')
x = acc(1:n, :)
end function sample_population

function vstack(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp) :: c(size(a, 1) + size(b, 1), size(a, 2))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack

!> a Gaussian KDE of the points x (rows) weighted toward low values y (Silverman
!> bandwidth, weights (max y - y)**3 normalized)
subroutine recompute_kde(x, y, kde)
real(kind=dp), intent(in) :: x(:, :), y(:)
type(gaussian_kde), intent(out) :: kde
real(kind=dp) :: w(size(y))
integer :: status
w = maxval(y) - y
w = w/sum(w)
w = w**3
if (any(w /= w)) call sambo_error('recompute_kde: NaN weights (all values equal?)')
call gaussian_kde_init(kde, transpose(x), status, weights=w, bw_method='silverman')
if (status /= gaussian_kde_status_success) call sambo_error('recompute_kde: KDE initialization failed')
end subroutine recompute_kde

!> size points drawn from the KDE that lie within bounds and satisfy the constraints
function weighted_uniform_sampling(kde, bounds, size_, rng, constraints) result(points)
type(gaussian_kde), intent(in) :: kde
real(kind=dp), intent(in) :: bounds(:, :)
integer, intent(in) :: size_
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), allocatable :: points(:, :)
real(kind=dp), allocatable :: s(:, :)
integer :: d, it, k, n, status
d = size(bounds, 1)
allocate (points(size_, d), s(d, size_))
n = 0
do it = 1, 1000
   call kde%resample(rng%sf, s, status)
   do k = 1, size_
      if (any(s(:, k) < bounds(:, 1)) .or. any(s(:, k) > bounds(:, 2))) cycle
      if (.not. is_valid(constraints, s(:, k))) cycle
      n = n + 1
      points(n, :) = s(:, k)
      if (n == size_) return
   end do
end do
call sambo_error('Constraints seemingly cannot be satisfied.')
end function weighted_uniform_sampling

end module sambo_util
