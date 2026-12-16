!> Helpers for the tests: the reference results of sambo written by
!> tools/make_reference.py, comparisons against them, and the benchmark table.
module sambo_test_utils
use sambo, only: dp
implicit none
private
public :: load_reference, ref, check, finish_tests, record_bench, report_bench

type :: ref_entry
   character(len=:), allocatable :: name
   real(kind=dp), allocatable :: values(:)
end type ref_entry

type :: bench_row
   character(len=48) :: tag = ''
   real(kind=dp) :: fun = 0, sambo_fun = 0, solution = 0, tol = 0
   integer :: nfev = 0, sambo_nfev = 0
end type bench_row

type(ref_entry), allocatable, save :: entries(:)
type(bench_row), allocatable, save :: rows(:)
integer, save :: nfail = 0, npass = 0

contains

subroutine load_reference()
character(len=100000) :: line
character(len=200) :: name
integer :: unit, ios, n, nlines, k
open (newunit=unit, file='test/reference.txt', status='old', action='read')
nlines = 0
do
   read (unit, '(a)', iostat=ios) line
   if (ios /= 0) exit
   nlines = nlines + 1
end do
rewind (unit)
allocate (entries(nlines), rows(0))
do k = 1, nlines
   read (unit, '(a)') line
   read (line, *) name, n
   entries(k)%name = trim(name)
   allocate (entries(k)%values(n))
   read (line, *) name, n, entries(k)%values
end do
close (unit)
end subroutine load_reference

function ref(name) result(v)
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:)
integer :: k
do k = 1, size(entries)
   if (entries(k)%name == name) then
      v = entries(k)%values
      return
   end if
end do
write (*, '(a)') 'reference value not found: '//name
error stop 2
end function ref

subroutine check(name, actual, atol, rtol)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: actual(:)
real(kind=dp), intent(in), optional :: atol, rtol
real(kind=dp), allocatable :: e(:)
real(kind=dp) :: at, rt, err
integer :: i
logical :: ok
at = 1.0e-12_dp
if (present(atol)) at = atol
rt = 1.0e-12_dp
if (present(rtol)) rt = rtol
e = ref(name)
if (size(e) /= size(actual)) then
   write (*, '(a,i0,a,i0)') 'FAIL '//name//': size ', size(actual), ', expected ', size(e)
   nfail = nfail + 1
   return
end if
ok = .true.
err = 0
do i = 1, size(e)
   if (abs(actual(i) - e(i)) > max(at, rt*abs(e(i)))) then
      if (ok) write (*, '(a,i0,a,g0.12,a,g0.12)') 'FAIL '//name//': element ', i, ': ', actual(i), &
         ', expected ', e(i)
      ok = .false.
   end if
   err = max(err, abs(actual(i) - e(i)))
end do
if (ok) then
   npass = npass + 1
   write (*, '(a,es9.2)') 'pass '//name//'  max abs diff ', err
else
   nfail = nfail + 1
end if
end subroutine check

!> a benchmark result: passes if within the function's tolerance of its solution,
!> or no worse than sambo's (when sambo also misses it)
subroutine record_bench(name, d, method, fun, nfev)
character(len=*), intent(in) :: name, method
integer, intent(in) :: d, nfev
real(kind=dp), intent(in) :: fun
type(bench_row) :: r
real(kind=dp), allocatable :: v(:)
character(len=48) :: tag
write (tag, '(a,".",i0,".",a)') 'bench.'//name, d, method
v = ref(trim(tag))
r%tag = tag
r%fun = fun
r%nfev = nfev
r%sambo_fun = v(1)
r%sambo_nfev = nint(v(2))
r%solution = v(3)
r%tol = v(4)
rows = [rows, r]
if (abs(fun - r%solution) <= r%tol .or. fun <= r%sambo_fun + r%tol) then
   npass = npass + 1
   write (*, '(a,a,g0.8,a,i0,a,g0.8)') 'pass ', trim(tag)//'  fun ', fun, '  nfev ', nfev, &
      '  sambo ', r%sambo_fun
else
   nfail = nfail + 1
   write (*, '(a,a,g0.8,a,i0,a,g0.8,a,g0.6)') 'FAIL ', trim(tag)//'  fun ', fun, '  nfev ', nfev, &
      '  sambo ', r%sambo_fun, '  solution ', r%solution
end if
end subroutine record_bench

subroutine report_bench()
integer :: k
write (*, '(/,a)') 'benchmark                         fsambo fun   nfev      sambo fun   nfev   solution'
do k = 1, size(rows)
   write (*, '(a32,f13.5,i7,f15.5,i7,f11.4)') rows(k)%tag(7:), rows(k)%fun, rows(k)%nfev, &
      rows(k)%sambo_fun, rows(k)%sambo_nfev, rows(k)%solution
end do
end subroutine report_bench

subroutine finish_tests()
write (*, '(/,i0,a,i0,a)') npass, ' passed, ', nfail, ' failed'
if (nfail > 0) error stop 1
end subroutine finish_tests

end module sambo_test_utils
