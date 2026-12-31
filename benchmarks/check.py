"""Independent price, spline and kernel parity. Run from the repository root."""
import csv
import datetime
import io
import json
import platform
import statistics
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.interpolate import BSpline, PPoly
from scipy.optimize import brentq


def output(*args, data=None):
    return subprocess.check_output(args, text=True, input=data).strip()


def cli(*args, data=None):
    return np.loadtxt(io.StringIO(output("target/release/creditrv", *args, data=data)),
                      delimiter=",", skiprows=1)


def check_fit():
    edges = np.array([0., .4, 2., 4., 8.])
    penalties = [.003, .02, .3, 1.]
    knots = np.pad(edges, 3, mode="edge")
    basis = BSpline(knots, np.eye(len(knots)-4), 3)
    t = np.linspace(0., 8., 41)
    y = .01 * np.cos(t) + .002 * t
    w = 1 + t
    a = basis(t)
    gram = a.T @ (w[:, None] * a)
    for lo, hi, penalty in zip(edges, edges[1:], penalties):
        x = (lo + hi)/2 + np.array([-1., 1.])*(hi-lo)/np.sqrt(12)
        d = basis(x, 2)
        gram += penalty * (hi-lo)/2 * d.T @ d
    c = np.linalg.solve(gram, a.T @ (w*y))
    s = BSpline(knots, c, 3)
    quotes = io.StringIO()
    csv.writer(quotes).writerows(zip(t, y, w))
    for mode in ["zero", "forward"]:
        got = cli("fit", mode, ",".join(map(str, edges)), ",".join(map(str, penalties)),
                  data=quotes.getvalue())
        zero, forward = s(t), s(t)
        if mode == "forward":
            zero[1:] = s.antiderivative()(t[1:])/t[1:]
        else:
            forward += t*s(t, 1)
        np.testing.assert_allclose(got, np.column_stack([t, zero, forward, np.exp(-t*zero)]),
                                   rtol=1e-10, atol=1e-12)


def check_credit():
    t = np.arange(1, 21)/4
    flows = np.full_like(t, .05/4)
    flows[-1] += 1
    discount = np.exp(-.03*t)
    price = .97

    def default(h):
        return quad(lambda u: h*np.exp(-(.03+h)*u), 0, 5)[0]

    def par(h):
        accrual = sum(quad(lambda u: (u-end+.25)*h*np.exp(-(.03+h)*u),
                           end-.25, end)[0] for end in t)
        return .6*default(h)/(.25*sum(discount*np.exp(-h*t))+accrual)

    h = brentq(lambda v: flows @ (discount*np.exp(-v*t))+.4*default(v)-price, 0, 1)
    z = brentq(lambda v: flows @ (discount*np.exp(-v*t))-price, -1, 1)
    asw = (flows @ discount-price)/(.25*sum(discount))
    cds, pecs = par(.02), par(h)
    got = cli("basis", "5", ".05", ".4", ".03", ".02", ".97")
    np.testing.assert_allclose(got, [cds, pecs, z, asw, h-.02, cds-pecs,
                                     cds-z, cds-asw], rtol=0, atol=2e-12)


check_fit()
check_credit()
# Analytic truncated-power spline sum_k max(t-k,0)^3 on a dyadic grid.
points = np.arange(8192)/512
expected = sum((i-512*k)**3 for i in range(8192) for k in range(i//512+1))/512**3
coef = np.array([[sum(j**d for j in range(i+1)) * m for i in range(16)]
                 for d, m in enumerate([1, 3, 3, 1])], dtype=float)
poly = PPoly(coef, np.arange(17))
x = (points % 1).reshape(16, -1)
a, b, c, d = coef[:, :, None]


def numpy_grid():
    return ((a*x + b)*x + c)*x + d


def scipy_grid():
    return poly(points)


samples, checksums = {}, {}
for name, path in [("rust", "target/release/kernel"), ("clang", "target/reference")]:
    runs = [list(map(float, row.split())) for row in output(path).splitlines()]
    if len(runs) != 9 or any(v != expected or not t > 0 for t, v in runs):
        raise ValueError((name, runs))
    samples[name] = [t for t, v in runs]
    checksums[name] = runs[0][1]

for name, func in [("numpy", numpy_grid), ("scipy", scipy_grid)]:
    samples[name] = []
    for run in range(11):
        start = time.perf_counter()
        for _ in range(8192):
            out = func()
        elapsed = time.perf_counter() - start
        checksums[name] = float(out.sum())
        if checksums[name] != expected:
            raise ValueError((name, checksums[name], expected))
        if run >= 2:
            samples[name].append(elapsed)

medians = {name: statistics.median(times) for name, times in samples.items()}
result = dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
              host=platform.platform(), cpu=output("sysctl", "-n", "machdep.cpu.brand_string")
              if platform.system() == "Darwin" else platform.processor() or platform.machine(),
              rust=output("rustc", "-V"), clang=output("clang", "--version").splitlines()[0],
              c_flags="-O3", python=platform.python_version(), numpy=np.__version__,
              scipy=scipy.__version__, kernel="grouped cubic evaluation", points=8192,
              repeats=8192, warmups=2, runs=9, checksums=checksums,
              samples_seconds=samples, median_seconds=medians,
              speedup_over={k: t/medians["rust"] for k, t in medians.items() if k != "rust"})
Path("benchmarks/results.json").write_text(json.dumps(result, indent=2)+"\n")
print("Parity passed", checksums, medians, result["speedup_over"])
