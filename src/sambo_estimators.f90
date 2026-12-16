!> Surrogate models of sambo (sambo._estimators), built on fscikit-learn: a Gaussian
!> process (constant times anisotropic RBF kernel) and extra-trees and gradient-boosting
!> regressors whose standard deviation is the spread of their individual trees.
!> Users can supply their own model by extending surrogate_t.
module sambo_estimators
use sambo_util, only: dp, sambo_error
use sklearn, only: gaussian_process_regressor, extra_trees_regressor, gradient_boosting_regressor, &
   rbf_covariance, gp_kernel, operator(*)
implicit none
private
public :: surrogate_t, gp_surrogate, et_surrogate, gb_surrogate, make_estimator, tree_mean_std, setup_estimator

!> a regression model: fit(x, y) with points as rows of x, then predict the mean
!> and, if has_std, the standard deviation at new points
type, abstract :: surrogate_t
   logical :: has_std = .true.
   integer :: random_state = 0
contains
   procedure(fit_iface), deferred :: fit
   procedure(predict_iface), deferred :: predict
   procedure(clone_iface), deferred :: clone
end type surrogate_t

abstract interface
   subroutine fit_iface(self, x, y)
      import :: surrogate_t, dp
      class(surrogate_t), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :), y(:)
   end subroutine fit_iface
   subroutine predict_iface(self, x, mean, std)
      import :: surrogate_t, dp
      class(surrogate_t), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
      real(kind=dp), intent(out) :: mean(:), std(:)
   end subroutine predict_iface
   !> c: a new model with the settings of self (unfitted) and another random state
   subroutine clone_iface(self, random_state, c)
      import :: surrogate_t
      class(surrogate_t), intent(in) :: self
      integer, intent(in) :: random_state
      class(surrogate_t), pointer, intent(out) :: c
   end subroutine clone_iface
end interface

!> sambo's 'gp': ConstantKernel(1, (0.1, 10)) * RBF(ones(d), (0.01, 100)),
!> alpha 1e-14, normalized targets
type, extends(surrogate_t) :: gp_surrogate
   integer :: d = 0
   type(gaussian_process_regressor) :: model
contains
   procedure :: fit => gp_fit
   procedure :: predict => gp_predict
   procedure :: clone => gp_clone
end type gp_surrogate

!> sambo's 'et': max(20, 10 d) extremely randomized trees, ccp_alpha 0.005
type, extends(surrogate_t) :: et_surrogate
   integer :: d = 0
   type(extra_trees_regressor) :: model
contains
   procedure :: fit => et_fit
   procedure :: predict => et_predict
   procedure :: clone => et_clone
end type et_surrogate

!> sambo's 'gb': 20 boosting stages of depth-20 trees, ccp_alpha 0.01
type, extends(surrogate_t) :: gb_surrogate
   integer :: d = 0
   type(gradient_boosting_regressor) :: model
contains
   procedure :: fit => gb_fit
   procedure :: predict => gb_predict
   procedure :: clone => gb_clone
end type gb_surrogate

contains

!> e: the built-in model named 'gp', 'et' or 'gb' for d dimensions, built in place
!> (a subroutine: gfortran 15 does not default-initialize these models when they
!> are function results or polymorphic copies)
subroutine make_estimator(name, d, random_state, e)
character(len=*), intent(in) :: name
integer, intent(in) :: d, random_state
class(surrogate_t), pointer, intent(out) :: e
type(gp_surrogate), pointer :: g
type(et_surrogate), pointer :: t
type(gb_surrogate), pointer :: b
select case (name)
case ('gp')
   allocate (g)
   call setup_gp(g, d, random_state)
   e => g
case ('et')
   allocate (t)
   call setup_et(t, d, random_state)
   e => t
case ('gb')
   allocate (b)
   call setup_gb(b, d, random_state)
   e => b
case default
   call sambo_error('Invalid estimator string: '//name)
end select
end subroutine make_estimator

subroutine setup_estimator(e, d, random_state)
class(surrogate_t), intent(inout) :: e
integer, intent(in) :: d, random_state
select type (e)
type is (gp_surrogate)
   call setup_gp(e, d, random_state)
type is (et_surrogate)
   call setup_et(e, d, random_state)
type is (gb_surrogate)
   call setup_gb(e, d, random_state)
end select
end subroutine setup_estimator

subroutine setup_gp(s, d, random_state)
type(gp_surrogate), intent(inout) :: s
integer, intent(in) :: d, random_state
type(gp_kernel) :: k
real(kind=dp) :: lengths(d), bounds(d + 1, 2)
s%d = d
s%random_state = random_state
lengths = 1
k = 1.0_dp*rbf_covariance(lengths)
bounds(1, :) = log([0.1_dp, 10.0_dp])
bounds(2:, 1) = log(0.01_dp)
bounds(2:, 2) = log(100.0_dp)
s%model%kernel = k%with_bounds(bounds)
s%model%alpha = 1.0e-14_dp
s%model%normalize_y = .true.
s%model%random_state = random_state
end subroutine setup_gp

subroutine setup_et(s, d, random_state)
type(et_surrogate), intent(inout) :: s
integer, intent(in) :: d, random_state
s%d = d
s%random_state = random_state
s%model%n_estimators = max(20, 10*d)
s%model%ccp_alpha = 0.005_dp
s%model%random_state = random_state
end subroutine setup_et

subroutine setup_gb(s, d, random_state)
type(gb_surrogate), intent(inout) :: s
integer, intent(in) :: d, random_state
s%d = d
s%random_state = random_state
s%model%n_estimators = 20
s%model%max_depth = 20
s%model%ccp_alpha = 0.01_dp
s%model%random_state = random_state
end subroutine setup_gb

subroutine gp_fit(self, x, y)
class(gp_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:)
call self%model%fit(x, y)
end subroutine gp_fit

subroutine gp_predict(self, x, mean, std)
class(gp_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(out) :: mean(:), std(:)
mean = self%model%predict(x)
std = self%model%predict_std(x)
end subroutine gp_predict

subroutine gp_clone(self, random_state, c)
class(gp_surrogate), intent(in) :: self
integer, intent(in) :: random_state
class(surrogate_t), pointer, intent(out) :: c
call make_estimator('gp', self%d, random_state, c)
end subroutine gp_clone

!> the mean and standard deviation (ddof 1) of the predictions of the trees
!> (sambo's _RegressorWithStdMixin)
subroutine tree_mean_std(preds, mean, std)
real(kind=dp), intent(in) :: preds(:, :)   !< (trees, points)
real(kind=dp), intent(out) :: mean(:), std(:)
integer :: n
n = size(preds, 1)
mean = sum(preds, dim=1)/n
if (n > 1) then
   std = sqrt(sum((preds - spread(mean, 1, n))**2, dim=1)/(n - 1))
else
   std = 0
end if
end subroutine tree_mean_std

subroutine et_fit(self, x, y)
class(et_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:)
call self%model%fit(x, y)
end subroutine et_fit

subroutine et_predict(self, x, mean, std)
class(et_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(out) :: mean(:), std(:)
real(kind=dp), allocatable :: preds(:, :)
integer :: k
allocate (preds(size(self%model%estimators_), size(x, 1)))
do k = 1, size(self%model%estimators_)
   preds(k, :) = self%model%estimators_(k)%predict(x)
end do
call tree_mean_std(preds, mean, std)
end subroutine et_predict

subroutine et_clone(self, random_state, c)
class(et_surrogate), intent(in) :: self
integer, intent(in) :: random_state
class(surrogate_t), pointer, intent(out) :: c
call make_estimator('et', self%d, random_state, c)
end subroutine et_clone

subroutine gb_fit(self, x, y)
class(gb_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:)
call self%model%fit(x, y)
end subroutine gb_fit

!> as sambo: the mean and spread of the stage trees (which fit residuals)
subroutine gb_predict(self, x, mean, std)
class(gb_surrogate), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(out) :: mean(:), std(:)
real(kind=dp), allocatable :: preds(:, :)
integer :: k
allocate (preds(size(self%model%estimators_), size(x, 1)))
do k = 1, size(self%model%estimators_)
   preds(k, :) = self%model%estimators_(k)%predict(x)
end do
call tree_mean_std(preds, mean, std)
end subroutine gb_predict

subroutine gb_clone(self, random_state, c)
class(gb_surrogate), intent(in) :: self
integer, intent(in) :: random_state
class(surrogate_t), pointer, intent(out) :: c
call make_estimator('gb', self%d, random_state, c)
end subroutine gb_clone

end module sambo_estimators
