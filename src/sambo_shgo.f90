!> sambo's SHGO method (sambo._shgo), on scifort's simplicial homology global
!> optimizer. sambo calls SciPy's shgo with one iteration of a simplicial (or, above
!> ten dimensions, Halton) sample and SLSQP local searches; scifort's shgo is an
!> independent implementation (1 to 8 dimensions, Nelder-Mead local searches by
!> default), so results differ from sambo's in detail.
module sambo_shgo
use sambo_util
use scifort_optimize_shgo, only: shgo_result
use scifort_optimize_shgo_minimize, only: scifort_shgo => shgo
implicit none
private
public :: shgo

!> the objective and constraints of the running optimization (scifort's shgo takes
!> plain procedures)
type(eval_wrapper), pointer :: active => null()
class(constraint_t), pointer :: active_constraints => null()

contains

real(kind=dp) function shgo_fun(x) result(f)
real(kind=dp), intent(in) :: x(:)
if (active%stop /= stop_none) then
   f = nan_value()        ! stopped: points are treated as infeasible, without evaluation
   return
end if
f = active%call(x)
end function shgo_fun

subroutine shgo_constraint(x, c)
real(kind=dp), intent(in) :: x(:)
real(kind=dp), intent(out) :: c(:)
c = merge(1.0_dp, 0.0_dp, active_constraints%ok(x))
end subroutine shgo_constraint

!> minimize fun within bounds (rows lower, upper) by SHGO: n_init sample points
!> (default min(max_iter/2, max(80, 2**d + 1))), stopping after max_iter
!> evaluations or when the n_iter_no_change best values are within tol
function shgo(fun, bounds, constraints, max_iter, n_init, n_iter_no_change, tol, callback) result(res)
class(objective_t), intent(inout), target :: fun
real(kind=dp), intent(in) :: bounds(:, :)
class(constraint_t), intent(inout), optional, target :: constraints
integer, intent(in), optional :: max_iter, n_init, n_iter_no_change
real(kind=dp), intent(in), optional :: tol
class(callback_t), intent(inout), optional, target :: callback
type(optimize_result) :: res
type(eval_wrapper), target :: w
type(shgo_result) :: r
integer :: mi, ni, d
real(kind=dp) :: tl
character(len=:), allocatable :: message
logical :: success
d = size(bounds, 1)
mi = int32_max
if (present(max_iter)) mi = max_iter
tl = float32_precision
if (present(tol)) tl = tol
if (present(n_init)) then
   ni = n_init
else if (d <= 10) then
   ni = min(mi/2, max(80, 2**d + 1))
else
   ni = d + 3
end if
w%fun => fun
if (present(callback)) w%callback => callback
w%max_nfev = mi
w%tol = tl
w%n_iter_no_change = 30
if (present(n_iter_no_change)) w%n_iter_no_change = n_iter_no_change
active => w
if (present(constraints)) then
   active_constraints => constraints
   r = scifort_shgo(shgo_fun, bounds, n=ni, iters=1, maxfun=mi, local_iter=4, &
      minimize_every_iter=.true., f_tol=tl, nonlinear=shgo_constraint, nonlinear_lb=[0.5_dp], &
      nonlinear_ub=[huge(1.0_dp)])
else
   r = scifort_shgo(shgo_fun, bounds, n=ni, iters=1, maxfun=mi, local_iter=4, &
      minimize_every_iter=.true., f_tol=tl)
end if
nullify (active, active_constraints)
success = .true.
select case (w%stop)
case (stop_max_nfev)
   message = 'Maximum function evaluations reached'
   success = .false.
case (stop_callback)
   message = 'Callback returned True / raised StopIteration'
case (stop_tolerance)
   message = 'Tolerance reached (dy < tol)'
case default
   message = 'Optimization terminated successfully.'
end select
if (w%n == 0) call sambo_error('shgo evaluated no points')
res = w%result(success, message, r%nit)
end function shgo

end module sambo_shgo
