"""Generate the reference results of sambo for the tests of fsambo.

Usage:  python tools/make_reference.py PATH_TO_sambo

Writes test/reference.txt ("name n v1 ... vn" lines):

* predictions of sambo's built-in surrogate models ('gp' and 'gb') fitted on
  deterministic points of the Branin function, which fsambo must reproduce;
* sambo's Space.inverse_transform of points of a mixed space;
* the best values sambo's minimize finds on its benchmark functions with each
  method (seed 0), reported alongside fsambo's in the README.
"""
import os
import sys
import warnings

import numpy as np

src = sys.argv[1] if len(sys.argv) > 1 else "../sambo"
sys.path.insert(0, os.path.abspath(src))
sys.path.insert(0, os.path.abspath(os.path.join(src, "benchmark")))
warnings.filterwarnings("ignore")
import sambo  # noqa: E402
from sambo._estimators import _estimator_factory  # noqa: E402
from sambo._space import Space  # noqa: E402
from funcs import TEST_FUNCTIONS  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, "..")
lines = []


def put(name, x):
    a = np.asarray(x, dtype=float).ravel(order="F")
    lines.append(f"{name} {a.size} " + " ".join(repr(float(v)) for v in a))


def branin(x):
    a, b, c, r, s, t = 1, 5.1 / (4 * np.pi**2), 5 / np.pi, 6, 10, 1 / (8 * np.pi)
    return a * (x[1] - b * x[0]**2 + c * x[0] - r)**2 + s * (1 - t) * np.cos(x[0]) + s


def points(n, lo, hi, phi):
    """deterministic low-discrepancy points: lo + (hi - lo) * frac(i * phi)"""
    i = np.arange(1, n + 1)[:, None]
    return lo + (hi - lo) * np.mod(i * np.asarray(phi)[None, :], 1.0)


lo, hi = np.array([-5.0, 0.0]), np.array([10.0, 15.0])
phi = [0.6180339887498949, 0.7548776662466927]
X = points(40, lo, hi, phi)
y = np.array([branin(x) for x in X])
Q = points(25, lo, hi, [0.5698402909980532, 0.8191725133961645])
bounds = np.array([lo, hi]).T
for name in ("gp", "gb"):
    est = _estimator_factory(name, bounds, np.random.RandomState(0))
    est.fit(X, y)
    mean, std = est.predict(Q, return_std=True)
    put(f"est.{name}.mean", mean)
    put(f"est.{name}.std", std)

# a mixed space: real [-1, 2], integer [3, 8), categorical (a, b, c)
sp = Space([(-1.0, 2.0), (3, 8), ("a", "b", "c")])
P = np.array([[-2.0, 2.6, 0.4], [0.3, 7.7, 1.6], [2.5, 4.5, 1.5], [1.0, 5.5, 0.5]])
inv = sp.inverse_transform(P)
put("space.inverse", np.array([[float(v[0]), float(v[1]), "abc".index(v[2])] for v in inv]))
put("space.bounds", np.array(list(sp), dtype=float))

# sambo on its benchmark functions (unconstrained ones, and two constrained)
CASES = [(t["name"], i) for i, t in enumerate(TEST_FUNCTIONS)
         if t["constraints"] is None or t["name"] in ("gomez-levy", "simionescu")]
for name, i in CASES:
    t = TEST_FUNCTIONS[i]
    for method, max_iter in (("sceua", 2000), ("smbo", 100), ("shgo", 2000)):
        if method == "shgo" and len(t["bounds"]) > 8:
            continue
        res = sambo.minimize(t["func"], bounds=t["bounds"], constraints=t["constraints"],
                             method=method, max_iter=max_iter, rng=0)
        tag = f"bench.{name}.{len(t['bounds'])}.{method}"
        put(tag, [res.fun, res.nfev, t["solution"], t["tol"]])
        print(tag, float(res.fun), res.nfev)

with open(os.path.join(root, "test", "reference.txt"), "w", newline="\n") as f:
    f.write("\n".join(lines) + "\n")
print(len(lines), "reference lines")
