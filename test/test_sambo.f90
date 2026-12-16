!> fsambo compared with sambo (test/reference.txt, written by tools/make_reference.py)
module bench_mod
use sambo
implicit none
private
public :: bench_fun, bench_con, branin

real(kind=dp), parameter :: pi = acos(-1.0_dp)

!> sambo's benchmark functions (benchmark/funcs.py)
type, extends(objective_t) :: bench_fun
   character(len=32) :: name = ''
contains
   procedure :: f => bench_f
end type bench_fun

type, extends(constraint_t) :: bench_con
   character(len=32) :: name = ''
contains
   procedure :: ok => bench_ok
end type bench_con

contains

real(kind=dp) function branin(x)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: b, c, t
b = 5.1_dp/(4*pi**2)
c = 5/pi
t = 1/(8*pi)
branin = (x(2) - b*x(1)**2 + c*x(1) - 6)**2 + 10*(1 - t)*cos(x(1)) + 10
end function branin

real(kind=dp) function bench_f(self, x) result(y)
class(bench_fun), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
real(kind=dp), parameter :: alpha(4) = [1.0_dp, 1.2_dp, 3.0_dp, 3.2_dp]
real(kind=dp), parameter :: a(4, 6) = reshape([10.0_dp, 0.05_dp, 3.0_dp, 17.0_dp, &
   3.0_dp, 10.0_dp, 3.5_dp, 8.0_dp, 17.0_dp, 17.0_dp, 1.7_dp, 0.05_dp, &
   3.5_dp, 0.1_dp, 10.0_dp, 10.0_dp, 1.7_dp, 8.0_dp, 17.0_dp, 0.1_dp, &
   8.0_dp, 14.0_dp, 8.0_dp, 14.0_dp], [4, 6])
real(kind=dp), parameter :: p(4, 6) = 1.0e-4_dp*reshape([1312.0_dp, 2329.0_dp, 2348.0_dp, 4047.0_dp, &
   1696.0_dp, 4135.0_dp, 1451.0_dp, 8828.0_dp, 5569.0_dp, 8307.0_dp, 3522.0_dp, 8732.0_dp, &
   124.0_dp, 3736.0_dp, 2883.0_dp, 5743.0_dp, 8283.0_dp, 1004.0_dp, 3047.0_dp, 1091.0_dp, &
   5886.0_dp, 9991.0_dp, 6650.0_dp, 381.0_dp], [4, 6])
integer :: i
select case (trim(self%name))
case ('gomez-levy')
   y = 4*x(1)**2 - 2.1_dp*x(1)**4 + x(1)**6/3 + x(1)*x(2) - 4*x(2)**2 + 4*x(2)**4
case ('simionescu')
   y = 0.1_dp*x(1)*x(2)
case ('eggholder')
   y = -(x(2) + 47)*sin(sqrt(abs(x(1)/2 + (x(2) + 47)))) - x(1)*sin(sqrt(abs(x(1) - (x(2) + 47))))
case ('6-hump-camelback')
   y = (4 - 2.1_dp*x(1)**2 + x(1)**4/3)*x(1)**2 + x(1)*x(2) + (-4 + 4*x(2)**2)*x(2)**2
case ('griewank')
   y = 1 + sum(x**2)/4000 - product(cos(x/sqrt(1.0_dp + [(real(i, dp), i=0, size(x) - 1)])))
case ('hartman')
   y = 0
   do i = 1, 4
      y = y - alpha(i)*exp(-sum(a(i, :)*(x - p(i, :))**2))
   end do
case ('schwefel')
   y = 418.9828872724338_dp*size(x) - sum(x*sin(sqrt(abs(x))))
case ('branin-hoo')
   y = branin(x)
case default
   error stop 'unknown benchmark function'
end select
end function bench_f

logical function bench_ok(self, x)
class(bench_con), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
select case (trim(self%name))
case ('gomez-levy')
   bench_ok = -sin(4*pi*x(1)) + 2*sin(2*pi*x(2))**2 <= 1.5_dp
case ('simionescu')
   bench_ok = x(1)**2 + x(2)**2 <= (1 + 0.2_dp*cos(8*atan2(x(1), x(2))))**2
case default
   bench_ok = .true.
end select
end function bench_ok

end module bench_mod

program test_sambo
use sambo
use bench_mod
use sambo_test_utils
implicit none
real(kind=dp) :: x(40, 2), q(25, 2), y(40), lo(2), hi(2), mean(25), std(25)
real(kind=dp), allocatable :: inv(:, :), p(:, :)
class(surrogate_t), pointer :: est
type(space_t) :: sp
integer :: i, k

call load_reference()

! surrogate models on deterministic points of the Branin function
lo = [-5.0_dp, 0.0_dp]
hi = [10.0_dp, 15.0_dp]
do i = 1, 40
   x(i, :) = lo + (hi - lo)*modulo(i*[0.6180339887498949_dp, 0.7548776662466927_dp], 1.0_dp)
   y(i) = branin(x(i, :))
end do
do i = 1, 25
   q(i, :) = lo + (hi - lo)*modulo(i*[0.5698402909980532_dp, 0.8191725133961645_dp], 1.0_dp)
end do
call make_estimator('gp', 2, 0, est)
call est%fit(x, y)
call est%predict(q, mean, std)
call check('est.gp.mean', mean, atol=1.0e-5_dp, rtol=1.0e-5_dp)
call check('est.gp.std', std, atol=1.0e-5_dp, rtol=1.0e-4_dp)
deallocate (est)
call make_estimator('gb', 2, 0, est)
call est%fit(x, y)
call est%predict(q, mean, std)
call check('est.gb.mean', mean, atol=1.0e-9_dp, rtol=1.0e-9_dp)
call check('est.gb.std', std, atol=1.0e-9_dp, rtol=1.0e-9_dp)

! a mixed space
sp = make_space([real_dim(-1.0_dp, 2.0_dp), int_dim(3, 8), cat_dim([character(len=1) :: 'a', 'b', 'c'])])
p = reshape([-2.0_dp, 0.3_dp, 2.5_dp, 1.0_dp, 2.6_dp, 7.7_dp, 4.5_dp, 5.5_dp, 0.4_dp, 1.6_dp, &
   1.5_dp, 0.5_dp], [4, 3])
inv = sp%inverse_transform_rows(p)
call check('space.inverse', reshape(inv, [size(inv)]))
call check('space.bounds', reshape(sp%bounds, [size(sp%bounds)]))

! benchmark functions
call bench('gomez-levy', [-1.0_dp, 0.75_dp], [-1.0_dp, 1.0_dp], .true.)
call bench('simionescu', [-1.25_dp, 1.25_dp], [-1.25_dp, 1.25_dp], .true.)
call bench('eggholder', [-512.0_dp, 512.0_dp], [-512.0_dp, 512.0_dp], .false.)
call bench('6-hump-camelback', [-2.0_dp, 2.0_dp], [-1.0_dp, 1.0_dp], .false.)
call bench('griewank', [-600.0_dp, 590.0_dp], [-590.0_dp, 600.0_dp], .false.)
call bench('hartman', [(0.0_dp, k=1, 6)], [(1.0_dp, k=1, 6)], .false.)
call bench('schwefel', [-490.0_dp, 500.0_dp], [-500.0_dp, 480.0_dp], .false.)
call bench('branin-hoo', [-5.0_dp, 10.0_dp], [0.0_dp, 15.0_dp], .false.)
call report_bench()
call finish_tests()

contains

!> run each method on a benchmark function; lo and hi give the bounds of the
!> dimensions (two dimensions: lo = bounds of x1, hi = bounds of x2)
subroutine bench(name, b1, b2, constrained)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: b1(:), b2(:)
logical, intent(in) :: constrained
type(bench_fun) :: f
type(bench_con) :: c
type(dimension_t), allocatable :: dims(:)
type(space_t) :: s
type(optimize_result) :: r
character(len=5) :: methods(3) = ['sceua', 'smbo ', 'shgo ']
integer :: max_iters(3) = [2000, 100, 2000]
integer :: m, d
f%name = name
c%name = name
if (size(b1) == 2 .and. name /= 'hartman') then
   d = 2
   dims = [real_dim(b1(1), b1(2)), real_dim(b2(1), b2(2))]
else
   d = size(b1)
   allocate (dims(d))
   do m = 1, d
      dims(m) = real_dim(b1(m), b2(m))
   end do
end if
s = make_space(dims)
do m = 1, 3
   if (constrained) then
      r = minimize(f, s, method=trim(methods(m)), seed=0, max_iter=max_iters(m), constraints=c)
   else
      r = minimize(f, s, method=trim(methods(m)), seed=0, max_iter=max_iters(m))
   end if
   call record_bench(name, d, trim(methods(m)), r%fun, r%nfev)
end do
end subroutine bench

end program test_sambo
