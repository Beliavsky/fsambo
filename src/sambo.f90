!> fsambo: sequential and model-based optimization, a translation of sambo
!> (https://github.com/sambo-optimization/sambo, AGPL-3.0). `use sambo` gives access
!> to everything.
module sambo
use sambo_util
use sambo_space
use sambo_sceua
use sambo_estimators
use sambo_smbo
use sambo_shgo
use sambo_minimize
implicit none
public
end module sambo
