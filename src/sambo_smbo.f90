!> Sequential model-based optimization of sambo (sambo._smbo): a surrogate model is
!> fitted to the points evaluated so far; each step samples candidate points
!> (uniformly, or from a KDE weighted toward good points), predicts their values and
!> picks those minimizing the lower confidence bound mean - kappa*std.
!>
!> Use run (with an objective), or the ask/tell interface without one.
module sambo_smbo
use sambo_util
use sambo_estimators, only: surrogate_t, make_estimator
use scifort_gaussian_kde, only: gaussian_kde
implicit none
private
public :: optimizer_t, new_optimizer, smbo, points_per_dim, max_points_per_iter

integer, parameter :: points_per_dim = 20000, max_points_per_iter = 80000

type :: model_box
   class(surrogate_t), pointer :: m => null()
end type model_box

!> sambo's Optimizer
type :: optimizer_t
   class(objective_t), pointer :: fun => null()
   type(eval_wrapper) :: w
   class(constraint_t), pointer :: constraints => null()
   real(kind=dp), allocatable :: bounds(:, :), x0(:, :), y0(:)
   integer :: max_iter = int32_max, n_init = 0, n_candidates = 1, n_iter_no_change = 5, n_models = 1
   real(kind=dp) :: tol = float32_precision
   logical :: disp = .false., initialized = .false., has_kde = .false.
   class(surrogate_t), pointer :: estimator => null()
   type(model_box), allocatable :: estimators(:)
   type(sambo_rng) :: rng
   real(kind=dp), allocatable :: xs(:, :), ys(:), x_ask(:, :)
   integer :: n = 0, n_ask = 0
   type(gaussian_kde) :: kde
   real(kind=dp) :: prev_y_min = huge(1.0_dp)
contains
   procedure :: ask => opt_ask
   procedure :: tell => opt_tell
   procedure :: run => opt_run
   procedure :: top_k => opt_top_k
   procedure, private :: init_once, fit_models, predict_all, add_point, eval_rows
end type optimizer_t

contains

!> set up o as sambo's Optimizer: fun may be absent for the ask/tell interface;
!> estimator is 'gp' (default), 'et' or 'gb', or model is a user model
subroutine new_optimizer(o, bounds, fun, seed, constraints, x0, y0, max_iter, n_init, n_candidates, &
   n_iter_no_change, n_models, tol, estimator, model, callback, disp)
type(optimizer_t), intent(out) :: o
real(kind=dp), intent(in) :: bounds(:, :)
class(objective_t), intent(inout), optional, target :: fun
integer, intent(in), optional :: seed
class(constraint_t), intent(inout), optional, target :: constraints
real(kind=dp), intent(in), optional :: x0(:, :), y0(:), tol
integer, intent(in), optional :: max_iter, n_init, n_candidates, n_iter_no_change, n_models
character(len=*), intent(in), optional :: estimator
class(surrogate_t), intent(inout), optional, target :: model
class(callback_t), intent(inout), optional, target :: callback
logical, intent(in), optional :: disp
integer :: d, s
real(kind=dp) :: dd
d = size(bounds, 1)
dd = d
o%bounds = bounds
s = 0
if (present(seed)) s = seed
call o%rng%seed(s)
if (present(fun)) o%fun => fun
if (present(constraints)) o%constraints => constraints
if (present(max_iter)) o%max_iter = max_iter
if (present(n_init)) then
   o%n_init = n_init
else if (present(fun)) then
   o%n_init = min(max(1, o%max_iter - 20), int(40*dd*max(1.0_dp, log(dd)/log(2.0_dp))))
end if
if (o%max_iter < o%n_init) call sambo_error('max_iter must be >= n_init')
if (present(n_candidates)) then
   o%n_candidates = n_candidates
else
   o%n_candidates = max(1, int(log10(dd)))
end if
if (present(n_iter_no_change)) o%n_iter_no_change = n_iter_no_change
if (present(n_models)) o%n_models = n_models
if (present(tol)) o%tol = tol
if (present(disp)) o%disp = disp
if (present(model)) then
   o%estimator => model
else if (present(estimator)) then
   call make_estimator(estimator, d, s, o%estimator)
else
   call make_estimator('gp', d, s, o%estimator)
end if
allocate (o%estimators(0), o%xs(16, d), o%ys(16), o%x_ask(0, d))
if (present(fun)) then
   o%w%fun => fun
   o%w%max_nfev = o%max_iter
   if (present(callback)) o%w%callback => callback
end if
if (present(x0)) o%x0 = x0
if (present(y0)) then
   if (.not. present(x0)) call sambo_error('y0 requires x0')
   if (size(x0, 1) /= size(y0)) call sambo_error('x0 and y0 must have as many points')
   o%y0 = y0
   do s = 1, size(y0)
      call o%add_point(x0(s, :), y0(s))
   end do
end if
end subroutine new_optimizer

subroutine add_point(self, x, y)
class(optimizer_t), intent(inout) :: self
real(kind=dp), intent(in) :: x(:), y
real(kind=dp), allocatable :: tx(:, :), ty(:)
if (self%n == size(self%ys)) then
   allocate (tx(2*self%n, size(x)), ty(2*self%n))
   tx(1:self%n, :) = self%xs(1:self%n, :)
   ty(1:self%n) = self%ys(1:self%n)
   call move_alloc(tx, self%xs)
   call move_alloc(ty, self%ys)
end if
self%n = self%n + 1
self%xs(self%n, :) = x
self%ys(self%n) = y
end subroutine add_point

!> evaluate the rows of x; stops early (self%w%stop) like sambo's exceptions
function eval_rows(self, x) result(y)
class(optimizer_t), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp) :: y(size(x, 1))
integer :: k
y = nan_value()
do k = 1, size(x, 1)
   y(k) = self%w%call(x(k, :))
   if (self%w%stop /= stop_none) return
end do
end function eval_rows

subroutine init_once(self)
class(optimizer_t), intent(inout) :: self
real(kind=dp), allocatable :: x(:, :), y(:)
integer :: k, n_init
if (self%initialized) return
self%initialized = .true.
if (self%n_init == 0) return
if (.not. associated(self%fun)) call sambo_error('n_init requires an objective')
n_init = self%n_init
if (allocated(self%y0)) n_init = max(0, self%n_init - size(self%x0, 1))
if (n_init > 0) then
   if (associated(self%constraints)) then
      if (allocated(self%x0) .and. .not. allocated(self%y0)) then
         x = initialize_population(self%bounds, n_init, self%rng, self%constraints, self%x0)
      else
         x = initialize_population(self%bounds, n_init, self%rng, self%constraints)
      end if
   else
      if (allocated(self%x0) .and. .not. allocated(self%y0)) then
         x = initialize_population(self%bounds, n_init, self%rng, x0=self%x0)
      else
         x = initialize_population(self%bounds, n_init, self%rng)
      end if
   end if
   y = self%eval_rows(x)
   if (self%w%stop /= stop_none) return
   do k = 1, size(y)
      call self%add_point(x(k, :), y(k))
   end do
end if
call self%fit_models()
end subroutine init_once

!> fit a model to the points so far; keep the last n_models
subroutine fit_models(self)
class(optimizer_t), intent(inout) :: self
class(surrogate_t), pointer :: e
type(model_box), allocatable :: tmp(:)
integer :: k
if (self%n_models > 1) then
   call self%estimator%clone(self%rng%randint(10000000), e)
else
   e => self%estimator
end if
call e%fit(self%xs(1:self%n, :), self%ys(1:self%n))
allocate (tmp(size(self%estimators) + 1))
do k = 1, size(self%estimators)
   tmp(k)%m => self%estimators(k)%m
end do
tmp(size(tmp))%m => e
if (size(tmp) > self%n_models) then
   if (self%n_models > 1) deallocate (tmp(1)%m)
   tmp = tmp(2:)
end if
call move_alloc(tmp, self%estimators)
end subroutine fit_models

!> the mean and standard deviation over the models; points where every model has
!> zero spread are dropped unless all are
subroutine predict_all(self, x, xo, mean, std)
class(optimizer_t), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable, intent(out) :: xo(:, :), mean(:), std(:)
real(kind=dp), allocatable :: m(:), s(:)
logical, allocatable :: mask(:)
integer :: k, nm, i
allocate (mean(size(x, 1)), std(size(x, 1)), m(size(x, 1)), s(size(x, 1)), mask(size(x, 1)))
mean = 0
std = 0
mask = .false.
nm = size(self%estimators)
do k = 1, nm
   call self%estimators(k)%m%predict(x, m, s)
   if (.not. self%estimators(k)%m%has_std) then
      s = 0
      mask = .true.
   else
      mask = mask .or. s /= 0
   end if
   mean = mean + m
   std = std + s
end do
mean = mean/nm
std = std/nm
if (any(mask) .and. .not. all(mask)) then
   xo = x(pack([(i, i=1, size(x, 1))], mask), :)
   mean = pack(mean, mask)
   std = pack(std, mask)
else
   xo = x
end if
end subroutine predict_all

!> n_candidates points to evaluate next: for each kappa, the points minimizing the
!> lower confidence bound mean - kappa*std (the best for every kappa first)
function opt_ask(self, n_candidates, kappa) result(x)
class(optimizer_t), intent(inout) :: self
integer, intent(in), optional :: n_candidates
real(kind=dp), intent(in), optional :: kappa(:)
real(kind=dp), allocatable :: x(:, :)
real(kind=dp), allocatable :: cand(:, :), xo(:, :), mean(:), std(:), kap(:), crit(:)
integer, allocatable :: order(:), best(:, :)
integer :: nc, d, n_points, nfev, k, j, nk, m
real(kind=dp) :: y_min
logical :: c
nc = self%n_candidates
if (present(n_candidates)) nc = n_candidates
if (nc < 1) call sambo_error('n_candidates must be positive')
if (present(kappa)) then
   kap = kappa
else
   kap = [0.0_dp]
end if
call self%init_once()
d = size(self%bounds, 1)
allocate (x(0, d))
if (self%w%stop /= stop_none) return
if (size(self%estimators) == 0) call sambo_error('ask: no points to fit a model (tell some first)')
n_points = min(max_points_per_iter, points_per_dim*d**2)
nfev = self%n
c = associated(self%constraints)
if (nfev < 10*d**2) then
   if (c) then
      cand = sample_population(self%bounds, n_points, self%rng, self%constraints)
   else
      cand = sample_population(self%bounds, n_points, self%rng)
   end if
else
   y_min = minval(self%ys(1:self%n))
   if (.not. self%has_kde .or. (nfev < 200 .or. mod(nfev, 5) == 0 .or. y_min < self%prev_y_min)) then
      self%prev_y_min = y_min
      call recompute_kde(self%xs(1:self%n, :), self%ys(1:self%n), self%kde)
      self%has_kde = .true.
   end if
   if (c) then
      cand = weighted_uniform_sampling(self%kde, self%bounds, n_points, self%rng, self%constraints)
   else
      cand = weighted_uniform_sampling(self%kde, self%bounds, n_points, self%rng)
   end if
end if
call self%predict_all(cand, xo, mean, std)
nk = size(kap)
m = min(nc, size(mean))
allocate (best(nk, m))
do k = 1, nk
   crit = mean - kap(k)*std
   order = argsort(crit)
   best(k, :) = order(1:m)
end do
! the j-th best of every kappa before the (j+1)-th (column-major order)
x = xo(reshape(best, [nk*m]), :)
x = x(1:min(m, size(x, 1)), :)
do j = 1, size(x, 1)
   self%x_ask = append_row(self%x_ask, x(j, :))
end do
end function opt_ask

function append_row(a, r) result(b)
real(kind=dp), intent(in) :: a(:, :), r(:)
real(kind=dp) :: b(size(a, 1) + 1, size(a, 2))
b(1:size(a, 1), :) = a
b(size(b, 1), :) = r
end function append_row

!> report values: of the points asked (in order) or of the points x (rows)
subroutine opt_tell(self, y, x)
class(optimizer_t), intent(inout) :: self
real(kind=dp), intent(in) :: y(:)
real(kind=dp), intent(in), optional :: x(:, :)
integer :: k, j
logical, allocatable :: keep(:)
if (.not. present(x)) then
   if (size(self%x_ask, 1) == 0) call sambo_error('tell(y) without x only after ask()')
   do k = 1, min(size(y), size(self%x_ask, 1))
      call self%add_point(self%x_ask(1, :), y(k))
      self%x_ask = self%x_ask(2:, :)
   end do
else
   if (size(x, 1) /= size(y)) call sambo_error('y= and x= must contain the same number of items')
   do k = 1, size(y)
      allocate (keep(size(self%x_ask, 1)))
      keep = .true.
      do j = 1, size(self%x_ask, 1)
         if (all(self%x_ask(j, :) == x(k, :))) then
            keep(j) = .false.
            exit
         end if
      end do
      self%x_ask = self%x_ask(pack([(j, j=1, size(keep))], keep), :)
      deallocate (keep)
      call self%add_point(x(k, :), y(k))
   end do
end if
call self%fit_models()
end subroutine opt_tell

!> the best of the points evaluated
subroutine opt_top_k(self, x, y)
class(optimizer_t), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: x(:)
real(kind=dp), intent(out) :: y
integer :: i
i = minloc(self%ys(1:self%n), dim=1)
x = self%xs(i, :)
y = self%ys(i)
end subroutine opt_top_k

!> optimize: each iteration asks n_candidates points (kappa uniform in [-2, 2]),
!> evaluates and tells them; stops after max_iter evaluations or when the best
!> value improves by less than tol over n_iter_no_change iterations
function opt_run(self, max_iter, n_candidates) result(res)
class(optimizer_t), intent(inout) :: self
integer, intent(in), optional :: max_iter, n_candidates
type(optimize_result) :: res
real(kind=dp), allocatable :: x(:, :), y(:), coefs(:), bx(:)
real(kind=dp) :: prev_best, best, by
integer :: mi, nc, iteration, no_change, k, nfev0
character(len=:), allocatable :: message
logical :: success
mi = 0
if (associated(self%fun)) mi = self%max_iter
if (present(max_iter)) mi = max_iter
if (.not. associated(self%fun) .and. mi > 0) &
   call sambo_error("Can't run optimizer when fun is absent. Can only use ask-tell API.")
nc = self%n_candidates
if (present(n_candidates)) nc = n_candidates
success = .true.
message = "Optimization hadn't been started"
iteration = 0
prev_best = inf_value()
no_change = 0
do iteration = 1, mi
   allocate (coefs(nc))
   do k = 1, nc
      coefs(k) = self%rng%uniform(-2.0_dp, 2.0_dp)
   end do
   x = self%ask(nc, coefs)
   deallocate (coefs)
   if (self%w%stop /= stop_none) exit
   y = self%eval_rows(x)
   if (self%w%stop /= stop_none) exit
   call self%tell(y)
   best = minval(self%ys(1:self%n))
   if ((self%tol > 0 .and. prev_best - best < self%tol) .or. prev_best == best) then
      no_change = no_change + 1
      if (no_change == self%n_iter_no_change) then
         message = 'Optimization converged (y_prev[n_iter_no_change] - y_best < tol)'
         exit
      end if
   else
      no_change = 0
      prev_best = best
   end if
   if (self%disp) write (*, '(a,i0,a,i0,a,es12.5)') 'fsambo: SMBO nit:', iteration, ', nfev:', &
      self%w%nfev(), ', fun:', minval(self%ys(1:self%n))
end do
iteration = min(iteration, mi)
select case (self%w%stop)
case (stop_callback)
   message = 'Optimization callback returned True'
case (stop_max_nfev)
   message = 'Maximum function evaluations reached'
   success = .false.
end select
if (self%n == 0 .and. associated(self%fun)) then
   do k = 1, self%w%n
      call self%add_point(self%w%xv(k, :), self%w%funv(k))
   end do
end if
call self%top_k(bx, by)
nfev0 = 0
if (allocated(self%y0)) nfev0 = size(self%y0)
res%success = success
res%message = message
res%x = bx
res%fun = by
res%nit = iteration
res%nfev = self%n - nfev0
res%xv = self%xs(1:self%n, :)
res%funv = self%ys(1:self%n)
end function opt_run

!> minimize fun by SMBO (sambo's smbo)
function smbo(fun, bounds, seed, constraints, x0, y0, max_iter, n_init, n_candidates, &
   n_iter_no_change, n_models, tol, estimator, model, callback, disp) result(res)
class(objective_t), intent(inout), target :: fun
real(kind=dp), intent(in) :: bounds(:, :)
integer, intent(in), optional :: seed
class(constraint_t), intent(inout), optional, target :: constraints
real(kind=dp), intent(in), optional :: x0(:, :), y0(:), tol
integer, intent(in), optional :: max_iter, n_init, n_candidates, n_iter_no_change, n_models
character(len=*), intent(in), optional :: estimator
class(surrogate_t), intent(inout), optional, target :: model
class(callback_t), intent(inout), optional, target :: callback
logical, intent(in), optional :: disp
type(optimize_result) :: res
type(optimizer_t) :: o
call new_optimizer(o, bounds, fun, seed, constraints, x0, y0, max_iter, n_init, n_candidates, &
   n_iter_no_change, n_models, tol, estimator, model, callback, disp)
res = o%run()
end function smbo

end module sambo_smbo
