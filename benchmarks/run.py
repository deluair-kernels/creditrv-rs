"""Historical annual bond and rich-cheap benchmarks with full-vector parity."""

import csv
import datetime
import gzip
import hashlib
import json
import math
import os
import platform
import shutil
import statistics
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy
from check import output
from scipy.interpolate import BSpline

path = Path("data/gsw.csv.gz")
digest = hashlib.sha256(path.read_bytes()).hexdigest()
assert digest == "cef455b845479bfc234d89ed2e5cc25f597b2e82bbe0f345a3aaab0755e64357"
with gzip.open(path, "rt") as f:
    rows = [r for r in csv.reader(f) if "NA" not in r][1:]
dates = np.array([r[0] for r in rows])
y = np.array([r[1:] for r in rows], float) / 100
assert y.shape == (10252, 30)
assert np.all(dates[:-1] < dates[1:])

# Check all fitted discount factors and residuals against an independent
# SciPy B-spline design with exact two-node Gaussian integration.
edges = np.array([0, 2, 5, 10, 20, 30])
basis = BSpline(np.pad(edges, 3, mode="edge"), np.eye(8), 3)
t = np.arange(1.0, 31.0)[:, None]
x = basis(t[:, 0])
penalty = []
for lo, hi, lam in zip(edges, edges[1:], [0.01, 0.05, 0.2, 1.0, 2.0]):
    points = (lo + hi) / 2 + np.array([-1.0, 1.0]) * (hi - lo) / np.sqrt(12)
    penalty.extend(basis(points, 2) * np.sqrt(lam * (hi - lo) / 2))
fit = (x @ np.linalg.pinv(np.vstack([x, penalty]))[:, :30]) @ y.T
panel = Path("target/panel.csv")
with panel.open("w") as f:
    subprocess.run(["target/release/creditrv", "history", path], stdout=f, check=True)
with panel.open() as f:
    next(f)
    assert all(
        row.startswith(d + ",") for d, row in zip(dates.repeat(30), f, strict=True)
    )
raw, fitted, discounts, scores = (
    np.loadtxt(panel, delimiter=",", skiprows=1, usecols=(2, 3, 4, 5), unpack=True)
    .reshape(4, -1, 30)
    .transpose(0, 2, 1)
)
np.testing.assert_array_equal(raw, y.T)
fit_error = float(np.max(abs(fitted - fit)))
discount_error = float(np.max(abs(discounts - np.exp(-t * fit))))
assert max(fit_error, discount_error) <= 1e-10
e = raw - fitted
np.testing.assert_allclose(
    scores, (e - e.mean(axis=0)) / e.std(axis=0), atol=1e-10, rtol=0
)
packed = np.ascontiguousarray(
    discounts.T.reshape(4, -1, 30).transpose(0, 2, 1), dtype="<f8"
)
packed.tofile("target/discounts.bin")
d = np.ascontiguousarray(discounts)
out = np.empty((3, *d.shape))
a, b, c, td, ttd = np.empty((5, *d.shape))


def numpy_ladder():
    np.multiply(d, t, out=td)
    np.multiply(td, t, out=ttd)
    np.cumsum(d, axis=0, out=a)
    np.cumsum(td, axis=0, out=b)
    np.cumsum(ttd, axis=0, out=c)
    p, u, v = out
    np.subtract(1, d, out=p)
    np.divide(p, a, out=p)
    np.multiply(p, b, out=u)
    np.add(u, td, out=u)
    np.multiply(p, c, out=v)
    np.add(v, ttd, out=v)


weights = np.ascontiguousarray(discounts * t)
quotes = np.stack([raw.T, fitted.T, weights.T], axis=0).reshape(3, 4, -1, 30)
quotes = np.ascontiguousarray(quotes.transpose(1, 0, 3, 2), dtype="<f8")
quotes.tofile("target/quotes.bin")
observed, model = np.ascontiguousarray([raw, fitted])
z = np.empty_like(observed)
square = np.empty_like(z)


def numpy_scores():
    np.subtract(observed, model, out=z)
    s = weights.sum(axis=0)
    np.multiply(z, weights, out=square)
    z[:] -= square.sum(axis=0) / s
    np.square(z, out=square)
    np.multiply(square, weights, out=square)
    z[:] /= np.sqrt(square.sum(axis=0) / s)


engines = {"rust": ["target/release/kernel"], "clang": ["target/reference"]}
if shutil.which("Rscript"):
    engines["r"] = ["Rscript", "--vanilla", "benchmarks/reference.R"]


def benchmark(mode, planes, func, reference):
    samples, values = {}, {}
    for name, command in engines.items():
        samples[name] = list(map(float, output(*command, mode).split()))
        v = np.fromfile(f"target/{name}.bin", dtype="<f8")
        if name != "r":
            v = v.reshape(4, planes, 30, -1).transpose(1, 2, 0, 3)
        values[name] = v.reshape(reference.shape)
    samples["numpy"] = []
    for run in range(11):
        start = time.perf_counter()
        for _ in range(256):
            func()
        elapsed = time.perf_counter() - start
        if run >= 2:
            samples["numpy"].append(elapsed)
    values["numpy"] = reference
    assert all(len(s) == 9 and min(s) > 0 for s in samples.values())
    medians = {k: statistics.median(s) * 1000 for k, s in samples.items()}
    checks = {k: math.fsum(abs(v.ravel())) for k, v in values.items()}
    diffs = {k: abs(s - checks["rust"]) for k, s in checks.items()}
    errors = {k: float(np.max(abs(v - values["rust"]))) for k, v in values.items()}
    assert all(x <= 1e-10 for x in [*errors.values(), *diffs.values()])
    if mode == "scores":
        centered = e - np.average(e, axis=0, weights=weights)
        expected = centered / np.sqrt(np.average(centered**2, axis=0, weights=weights))
        np.testing.assert_allclose(values["rust"], expected, rtol=0, atol=1e-10)
    print(mode, "ms", medians, "max errors", errors)
    return {
        "outputs": reference.size,
        "checksums": checks,
        "checksum_abs_diff": diffs,
        "max_abs_diff": errors,
        "samples_seconds": samples,
        "median_ms": medians,
        "speedup_over": {k: v / medians["rust"] for k, v in medians.items()},
    }


risk = benchmark("risk", 3, numpy_ladder, out)
screen = benchmark("scores", 1, numpy_scores, z)
stats = {}
for date in [dates[0], "2008-12-31", "2020-03-31", "2023-06-30", dates[-1]]:
    j = dates.tolist().index(date)
    stats[str(date)] = {
        "zero2_pct": 100 * raw[1, j],
        "zero10_pct": 100 * raw[9, j],
        "slope_bp": 1e4 * (raw[9, j] - raw[1, j]),
        "rmse_bp": 1e4 * np.sqrt(np.mean(e[:, j] ** 2)),
        "par10_pct": 100 * out[0, 9, j],
        "duration10": out[1, 9, j],
    }
totals = {k: risk["median_ms"][k] + screen["median_ms"][k] for k in risk["median_ms"]}
result = {
    "sum_medians_ms": totals,
    "combined_speedup": {k: v / totals["rust"] for k, v in totals.items()},
    "utc": datetime.datetime.now(datetime.UTC).isoformat(),
    "host": platform.platform(),
    "cpu": output("sysctl", "-n", "machdep.cpu.brand_string")
    if platform.system() == "Darwin"
    else platform.processor() or platform.machine(),
    "logical_cpus": os.cpu_count(),
    "rust": output("rustc", "-V"),
    "clang": output("clang", "--version").splitlines()[0],
    "rustflags": os.environ.get("RUSTFLAGS"),
    "c_flags": os.environ["BENCH_FLAGS"] + " -Wall -Wextra -Werror -pthread -lm",
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "r": output("Rscript", "--version") if "r" in engines else None,
    "kernels": {"par_risk": risk, "rich_cheap": screen},
    "native_workers": 4,
    "observations": y.size,
    "dates": len(rows),
    "quotes_sha256": hashlib.sha256(quotes.tobytes()).hexdigest(),
    "data_sha256": digest,
    "discounts_sha256": hashlib.sha256(packed.tobytes()).hexdigest(),
    "empirical": stats,
    "inverted_dates": int(sum(raw[9] < raw[1])),
    "fit_max_abs": fit_error,
    "discount_max_abs": discount_error,
    "repeats": 256,
    "warmups": 2,
    "runs": 9,
    "checksum": "math.fsum of absolute outputs",
}
payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
Path("target/results.json").write_text(payload)
