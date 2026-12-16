!> sambo's minimize (sambo._minimize): minimize an objective over a space of real,
!> integer and categorical dimensions with SHGO, SCE-UA or SMBO, and the search of
!> SamboSearchCV over a grid of parameter values.
module sambo_minimize
use sambo_util
use sambo_space
use sambo_sceua, only: sceua
use sambo_smbo, only: smbo
use sambo_shgo, only: shgo
use sambo_estimators, only: surrogate_t
implicit none
private
public :: minimize, search_grid, grid_values

!> the objective on the searched (transformed) space
type, extends(objective_t) :: transformed_objective
   class(objective_t), pointer :: user => null()
   type(space_t), pointer :: space => null()
contains
   procedure :: f => transformed_f
end type transformed_objective

type, extends(constraint_t) :: transformed_constraint
   class(constraint_t), pointer :: user => null()
   type(space_t), pointer :: space => null()
contains
   procedure :: ok => transformed_ok
end type transformed_constraint

!> the values of one parameter of a grid search (SamboSearchCV's param_grid entry)
type :: grid_values
   real(kind=dp), allocatable :: values(:)       !< numeric values
   character(len=64), allocatable :: labels(:)   !< or labels (categorical)
   logical :: integers = .false.
end type grid_values

contains

real(kind=dp) function transformed_f(self, x) result(y)
class(transformed_objective), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
y = self%user%f(self%space%inverse_transform(x))
end function transformed_f

logical function transformed_ok(self, x)
class(transformed_constraint), intent(inout) :: self
real(kind=dp), intent(in) :: x(:)
transformed_ok = self%user%ok(self%space%inverse_transform(x))
end function transformed_ok

!> minimize fun over space with method 'shgo' (default), 'sceua' or 'smbo';
!> x and xv of the result are in the user's space (integers and categorical
!> indices rounded); categorical values are passed to fun as indices 0, 1, ...
function minimize(fun, space, method, seed, constraints, x0, y0, max_iter, tol, &
   n_iter_no_change, callback, disp, estimator, model, n_init, n_candidates, n_models, &
   n_complexes, complex_size, x_tol) result(res)
class(objective_t), intent(inout), target :: fun
type(space_t), intent(in), target :: space
character(len=*), intent(in), optional :: method, estimator
integer, intent(in), optional :: seed, max_iter, n_iter_no_change, n_init, n_candidates, &
   n_models, n_complexes, complex_size
class(constraint_t), intent(inout), optional, target :: constraints
real(kind=dp), intent(in), optional :: x0(:, :), y0(:), tol, x_tol
class(callback_t), intent(inout), optional, target :: callback
logical, intent(in), optional :: disp
class(surrogate_t), intent(inout), optional, target :: model
type(optimize_result) :: res
type(transformed_objective), target :: tf
type(transformed_constraint), target :: tc
type(sambo_rng) :: rng
character(len=:), allocatable :: m
integer :: s
m = 'shgo'
if (present(method)) m = method
s = 0
if (present(seed)) s = seed
call rng%seed(s)
tf%user => fun
tf%space => space
if (present(constraints)) then
   tc%user => constraints
   tc%space => space
end if
select case (m)
case ('shgo')
   if (present(constraints)) then
      res = shgo(tf, space%bounds, tc, max_iter, n_init, n_iter_no_change, tol, callback)
   else
      res = shgo(tf, space%bounds, max_iter=max_iter, n_init=n_init, &
         n_iter_no_change=n_iter_no_change, tol=tol, callback=callback)
   end if
case ('sceua')
   if (present(constraints)) then
      res = sceua(tf, space%bounds, rng, tc, x0, y0, n_complexes, complex_size, max_iter, &
         n_iter_no_change, tol, x_tol, callback, disp)
   else
      res = sceua(tf, space%bounds, rng, x0=x0, y0=y0, n_complexes=n_complexes, &
         complex_size=complex_size, max_iter=max_iter, n_iter_no_change=n_iter_no_change, &
         tol=tol, x_tol=x_tol, callback=callback, disp=disp)
   end if
case ('smbo')
   if (present(constraints)) then
      res = smbo(tf, space%bounds, s, tc, x0, y0, max_iter, n_init, n_candidates, &
         n_iter_no_change, n_models, tol, estimator, model, callback, disp)
   else
      res = smbo(tf, space%bounds, s, x0=x0, y0=y0, max_iter=max_iter, n_init=n_init, &
         n_candidates=n_candidates, n_iter_no_change=n_iter_no_change, n_models=n_models, &
         tol=tol, estimator=estimator, model=model, callback=callback, disp=disp)
   end if
case default
   call sambo_error('Invalid method= parameter: '//m)
end select
res%x = space%inverse_transform(res%x)
res%xv = space%inverse_transform_rows(res%xv)
end function minimize

!> the space of a parameter grid (SamboSearchCV): integer values give an integer
!> dimension [min, max+1), real values a real one [min, max], labels a categorical one
function search_grid(grid) result(sp)
type(grid_values), intent(in) :: grid(:)
type(space_t) :: sp
type(dimension_t) :: dims(size(grid))
integer :: k
do k = 1, size(grid)
   if (allocated(grid(k)%labels)) then
      dims(k) = cat_dim(grid(k)%labels)
   else if (grid(k)%integers) then
      dims(k) = int_dim(nint(minval(grid(k)%values)), nint(maxval(grid(k)%values)) + 1)
   else
      dims(k) = real_dim(minval(grid(k)%values), maxval(grid(k)%values))
   end if
end do
sp = make_space(dims)
end function search_grid

end module sambo_minimize
