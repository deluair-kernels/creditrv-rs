# Codebase ledger

## 2026-12-30 · America/New_York

| Path | Responsibility and checks |
|---|---|
| `data/gsw.csv.gz`, `data/MANIFEST.md`, `scripts/extract.py` | Board snapshot with 17,093 dates. The loader preserves missing quotes. The benchmark pins the compressed SHA-256, date order and complete-panel shape. |
| `crates/creditrv-core/src/spline.rs` | Clamped cubic basis, exact span integrals, banded direct fit and SVD fallback. Damped Gauss–Newton solves the augmented bond price system without forming normal equations. |
| `crates/creditrv-core/src/diagnostics.rs` | Reusable weighted SVD operator, reconstruction check, minimum-norm solution, leverage, GCV and fixed-penalty sandwich errors. Covariance accumulates in coefficient space. CRV2 and CRV3 require per-cluster eigenproblems. |
| `crates/creditrv-core/src/credit.rs` | Log-linear survival, nested CDS bootstrap, recovery and premium moments, PECS, Z and ASW. Original-notional index and contribution accounting, series rolls and log-scaled peer weights. |
| `crates/creditrv-core/src/ladder.rs` | Caller-owned par risk and weighted rich-cheap output buffers, contiguous dates within tenor, 64-date tiles and partial tail handling. |
| `crates/creditrv-cli/src/main.rs`, `examples/` | CSV/JSON/gzip inputs, diagnostics, historical fit, flat quarterly basis, custom bond and two-series roll. Missing quote rows are counted. Schedules must be complete. |
| `crates/creditrv-core/tests/invariants.rs` | Twelve tests covering transformations, coupon recovery, pricing identities, calibration brackets, survival conversion, cancellation, singular designs, covariance identities, deterministic bootstrap, peer underflow, tile tails and roll attribution. |
| `benchmarks/check.py` | Independent SciPy spline, quadrature and Brent price checks, NumPy reduced-rank inference comparison and analytic roll. |
| `benchmarks/run.py`, `kernel.rs`, `reference.c`, `reference.R` | Complete historical fit checked against SciPy. Two four-engine in-process kernels, nine samples each. Every cell and each checksum must agree within 1e-10 absolute. |
| `benchmarks/results.json`, `benchmarks/tables.py` | Recorded M4 samples, versions, input hashes, parity and empirical results. The table check ties the README to this snapshot. |
| `scripts/verify.sh` | Local workflow and tracked-artifact guards, formatting, Clippy, release tests and build, reference compilation and full comparison. Normal runs keep measurements under target. RECORD=1 promotes a fresh result. |

### Validation boundary

The previous benchmark used a repeated analytic cubic grid and did not exercise observed market data. The replacement uses 307,560 observed Treasury model yields and derived annual bond cash flows. Kernel times exclude calibration and do not estimate terminal latency. The first two engine comparisons use four native workers each. NumPy and R use their ordinary vectorized execution. Numerical comparisons on credit are controlled examples. No corporate or index tape was available for external validation.

The reference date in the manifest is the last observation in the staged snapshot. The UTC measurement timestamp can fall on the following date relative to New York.
