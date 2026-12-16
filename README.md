# fsambo

**Sequential and model-based global optimization in modern Fortran.** This is a translation
of [sambo](https://github.com/sambo-optimization/sambo) by Kernc (AGPL-3.0), packaged for
the [Fortran Package Manager](https://fpm.fortran-lang.org). Like sambo, it minimizes
expensive objective functions in few evaluations.

The three methods are:

- **SCE-UA**, shuffled complex evolution, with sambo's changes.
- **SMBO**, sequential model-based (Bayesian) optimization. Surrogate models are fitted
  to the points evaluated so far; candidates are sampled uniformly or from a KDE weighted
  toward good points, and those minimizing a lower confidence bound are evaluated next.
- **SHGO**, simplicial homology global optimization.

Search spaces may mix real, integer and categorical dimensions, and may have constraints.

**Status: work in progress.** The code is complete, but some tests still fail (see
[Tests](#tests)).

## License

AGPL-3.0, as sambo (see [LICENSE](LICENSE)). The dependencies scifort and fscikit-learn
are MIT.

## Building

fsambo uses scifort (SciPy in Fortran) and fscikit-learn (scikit-learn in Fortran). They
are found by path in `fpm.toml`:

| Library | Path | Provides |
|---|---|---|
| scifort | `../public_domain/github/scifort` | Latin hypercube and Halton samplers, Gaussian KDE, SHGO |
| fscikit-learn | `../public_domain/github/fscikit-learn` | Gaussian process, extra-trees and gradient-boosting regressors, numpy's legacy random generator |

Edit those paths, or replace them with git URLs, to build elsewhere.

Requirements:

- **fpm 0.14 or later.** fpm 0.9 cannot read scifort's manifest: it treats its `minpack`
  dependency as one of fpm's built-in metapackages.
- **A release build of gfortran (tested with 16.2.0).** An experimental gfortran 15.0.0
  snapshot (July 2024) corrupts the heap when assigning fscikit-learn's Gaussian-process
  kernels; gfortran 15.2.0 and 16.2.0 are fine.
- **One shared `lbfgsb`.** scifort and fscikit-learn both depend on a package named
  `lbfgsb`. fsambo's `fpm.toml` points both at fscikit-learn's vendored copy, which
  extends the GitHub version.
- **Time for the first build.** It compiles all of scifort and fscikit-learn, which takes
  hours compiling one file at a time. Set `OMP_NUM_THREADS` to limit fpm's parallel
  compiles if memory is short.

```
fpm build
fpm test
```

## Example

```fortran
use sambo
type, extends(objective_t) :: my_fun
contains
   procedure :: f => my_f
end type
...
type(my_fun) :: f
type(space_t) :: s
type(optimize_result) :: r
s = make_space([real_dim(-5.0_dp, 10.0_dp), int_dim(0, 16), cat_dim([character(len=3) :: 'lin', 'rbf'])])
r = minimize(f, s, method='smbo', max_iter=100, seed=0)
print *, r%x, r%fun, r%nfev
```

Categorical values reach the objective as indices 0, 1, ... of their labels;
`s%label(i, v)` gives the label.

## Contents

| Module | sambo | Contents |
|---|---|---|
| `sambo_util` | `_util.py` | Objectives, constraints and callbacks as abstract types; random numbers; the recording objective wrapper; `optimize_result`; initial populations; KDE-weighted sampling. |
| `sambo_space` | `_space.py` | Real, integer and categorical dimensions. |
| `sambo_sceua` | `_sceua.py` | SCE-UA. |
| `sambo_estimators` | `_estimators.py` | Surrogates `gp`, `et` and `gb` on fscikit-learn, and the abstract `surrogate_t` for user models. |
| `sambo_smbo` | `_smbo.py` | `optimizer_t` with `ask`, `tell`, `run` and `top_k`, and `smbo`. |
| `sambo_shgo` | `_shgo.py` | SHGO on scifort. |
| `sambo_minimize` | `_minimize.py`, `SamboSearchCV` | `minimize` over a space, and `search_grid`, which makes a space from a grid of parameter values. |
| `sambo` | | Everything above. |

The surrogates are built as in sambo:

- **`gp`:** a constant times anisotropic RBF kernel with sambo's bounds, normalized
  targets, and `alpha` 1e-14.
- **`et`, `gb`:** their standard deviation is the spread of their trees. For `gb` these
  are the stage trees, as sambo computes it.

Not translated: `plot.py` (graphics), and parallel evaluation (joblib).

## Differences from sambo

- **Random numbers.**
  - sambo's own draws use numpy's legacy `RandomState` (fscikit-learn's
    `legacy_random_state`).
  - The Latin hypercube, the KDE resampling and the extra trees use scifort's and
    fscikit-learn's generators, so runs do not reproduce sambo's draw for draw.
- **SHGO.** sambo wraps SciPy's `shgo` with SLSQP local searches. fsambo uses scifort's
  independent SHGO, which supports 1 to 8 dimensions and searches locally with
  Nelder–Mead, so results differ.
- **Stopping.** Exceptions that stop sambo (callback, evaluation budget, tolerance) set a
  flag that the methods check after each evaluation.

## Tests

`tools/make_reference.py` runs sambo and writes `test/reference.txt`:

```
python tools/make_reference.py PATH_TO_sambo
```

`fpm test` (with gfortran 16.2) currently gives **24 passed, 6 failed**:

| Check | Result |
|---|---|
| GP surrogate predictions (mean and std) | pass, within 5e-7 of sambo's |
| Space transforms | pass, exact |
| Gradient-boosting surrogate | **fail**: 1 of 25 predictions differs, probably a tie between equal splits broken differently, or the pruning |
| Benchmarks (8 sambo functions × 3 methods, one seed each) | 18 of 24 within tolerance of the solution or no worse than sambo |

The failing benchmarks are Schwefel (all three methods) and Hartman-6 with SMBO.
- **One seed compares luck:** since the random draws differ from sambo's, a single seed
  per case mostly compares luck. The planned fix is to run each case with several seeds
  on both sides and compare success rates.
- **SHGO on Schwefel** reflects the different SHGO implementation.
