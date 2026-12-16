!> Shuffled complex evolution (SCE-UA, Duan, Sorooshian and Gupta 1992) with sambo's
!> improvements (sambo._sceua): the population is split into complexes that each
!> reflect or contract their worst point toward their centroid and best point.
module sambo_sceua
use sambo_util
implicit none
private
public :: sceua

contains

!> x clipped to the bounds, then moved toward the centroid (or resampled) until
!> it satisfies the constraints
function apply_constraints(x_in, bounds, centroid, rng, constraints) result(x)
real(kind=dp), intent(in) :: x_in(:), bounds(:, :), centroid(:)
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp) :: x(size(x_in)), x2(size(x_in))
integer :: i, j
integer, parameter :: t = 10
x = min(max(x_in, bounds(:, 1)), bounds(:, 2))
if (.not. present(constraints)) return
do while (.not. constraints%ok(x))
   do i = 1, t
      x2 = x + real(i, dp)/t*(centroid - x)
      if (constraints%ok(x2)) then
         x = x2
         return
      end if
   end do
   do j = 1, size(x)
      x(j) = rng%uniform(bounds(j, 1), bounds(j, 2))
   end do
end do
end function apply_constraints

!> evolve one complex (rows idx of the population, sorted best first)
subroutine evolve_complex(w, population, values, idx, bounds, rng, constraints)
type(eval_wrapper), intent(inout) :: w
real(kind=dp), intent(inout) :: population(:, :), values(:)
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: bounds(:, :)
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), parameter :: alpha = 1, beta = 0.5_dp
real(kind=dp) :: theta, centroid(size(population, 2)), reflection(size(population, 2)), &
   contraction(size(population, 2)), rv, cv, lw
real(kind=dp), allocatable :: cp(:, :), cvals(:), x(:, :)
integer, allocatable :: order(:)
integer :: m, k
m = size(idx)
lw = log10(maxval(bounds(:, 2) - bounds(:, 1)))
theta = 0.2_dp + (min(max(lw, 2.0_dp), 5.0_dp) - 2)/3*0.3_dp
cp = population(idx, :)
cvals = values(idx)
centroid = sum(cp(1:m - 1, :), dim=1)/(m - 1)
reflection = centroid + alpha*(centroid - cp(m, :))
reflection = (1 - theta)*reflection + theta*cp(1, :)
reflection = apply_constraints(reflection, bounds, centroid, rng, constraints)
rv = w%call(reflection)
if (w%stop /= stop_none) return
if (rv < cvals(m)) then
   cp(m, :) = reflection
   cvals(m) = rv
else
   ! sambo contracts toward beta*(centroid + worst), as written there
   contraction = beta*(centroid + cp(m, :))
   contraction = (1 - theta)*contraction + theta*cp(1, :)
   contraction = apply_constraints(contraction, bounds, centroid, rng, constraints)
   cv = w%call(contraction)
   if (w%stop /= stop_none) return
   if (cv < cvals(1)) then
      cp(m, :) = contraction
      cvals(m) = cv
   else
      x = sample_population(bounds, 1, rng, constraints)
      cp(m, :) = x(1, :)
      cvals(m) = w%call(x(1, :))
      if (w%stop /= stop_none) return
   end if
end if
order = argsort(cvals)
cp = cp(order, :)
cvals = cvals(order)
do k = 1, m
   population(idx(k), :) = cp(k, :)
   values(idx(k)) = cvals(k)
end do
end subroutine evolve_complex

!> minimize fun within bounds (rows lower, upper) by SCE-UA (sambo's sceua):
!> n_complexes complexes of complex_size points; stops after max_iter evaluations,
!> when the best value improves by less than tol over n_iter_no_change
!> iterations, or when the population spans less than x_tol
function sceua(fun, bounds, rng, constraints, x0, y0, n_complexes, complex_size, max_iter, &
   n_iter_no_change, tol, x_tol, callback, disp) result(res)
class(objective_t), intent(inout), target :: fun
real(kind=dp), intent(in) :: bounds(:, :)
type(sambo_rng), intent(inout) :: rng
class(constraint_t), intent(inout), optional :: constraints
real(kind=dp), intent(in), optional :: x0(:, :), y0(:), tol, x_tol
integer, intent(in), optional :: n_complexes, complex_size, max_iter, n_iter_no_change
class(callback_t), intent(inout), optional, target :: callback
logical, intent(in), optional :: disp
type(optimize_result) :: res
type(eval_wrapper) :: w
real(kind=dp), allocatable :: population(:, :), values(:)
integer, allocatable :: order(:), idx(:)
integer :: nc, cs, mi, nnc, pop_size, ny0, iteration, k, j, no_change, nit
real(kind=dp) :: tl, xtl, prev_best, cur_best
logical :: success, show
character(len=:), allocatable :: message
cs = 2
if (present(complex_size)) cs = complex_size
mi = int32_max
if (present(max_iter)) mi = max_iter
nnc = 30
if (present(n_iter_no_change)) nnc = n_iter_no_change
tl = float32_precision
if (present(tol)) tl = tol
xtl = float32_precision
if (present(x_tol)) xtl = x_tol
show = .false.
if (present(disp)) show = disp
if (present(n_complexes)) then
   nc = n_complexes
else
   nc = min(max(2, mi/cs - 1), max(5, int(3*log(real(size(bounds, 1), dp))/log(2.0_dp))))
end if
if (cs < 2) call sambo_error('complex_size must be at least 2')
if (mi <= nc*cs) call sambo_error('Require max_iter > (initial_population := n_complexes * complex_size)')
pop_size = nc*cs
w%fun => fun
if (present(callback)) w%callback => callback
w%max_nfev = mi
success = .true.
message = ''
iteration = -1
population = initialize_population(bounds, pop_size, rng, constraints, x0)
allocate (values(pop_size))
ny0 = 0
if (present(y0)) then
   ny0 = size(y0)
   values(1:ny0) = y0
end if
do j = ny0 + 1, pop_size
   values(j) = w%call(population(j, :))
   if (w%stop /= stop_none) exit
end do
prev_best = inf_value()
no_change = 0
if (w%stop == stop_none) then
   do iteration = 0, mi - 1
      order = argsort(values)
      population = population(order, :)
      values = values(order)
      cur_best = values(1)
      if ((tl > 0 .and. prev_best - cur_best < tl) .or. prev_best == cur_best) then
         no_change = no_change + 1
         if (no_change == nnc) then
            message = 'Optimization converged (y_prev[n_iter_no_change] - y_best <= tol)'
            exit
         end if
      else
         no_change = 0
         prev_best = cur_best
      end if
      if (sum(ptp(population)) < xtl) then
         message = 'Optimization converged (sum |x_max - x_min| <= x_tol)'
         exit
      end if
      if (show) write (*, '(a,i0,a,i0,a,es12.5)') 'fsambo: SCE nit:', iteration, ', nfev:', &
         w%nfev(), ', fun:', minval(values)
      do k = 0, nc - 1
         ! complex k: the best point and every nc-th point from k (sambo's indices)
         idx = [1, [(j + 1, j=k, pop_size - 1, nc)]]
         call evolve_complex(w, population, values, idx, bounds, rng, constraints)
         if (w%stop /= stop_none) exit
      end do
      if (w%stop /= stop_none) exit
   end do
end if
select case (w%stop)
case (stop_callback)
   message = 'Optimization callback returned True'
case (stop_max_nfev)
   write (message, '(a)') 'Maximum function evaluations reached'
   success = .false.
end select
nit = iteration + 1
res = w%result(success, message, nit)
end function sceua

end module sambo_sceua
