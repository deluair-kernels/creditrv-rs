# Codebase ledger

## 2026-12-30, local verification (America/New_York)

| Path | Responsibility and invariants |
|---|---|
| `crates/creditrv-core/src/spline.rs` | Clamped cubic basis, integrated curvature, banded quote fit and dense coupon fit. Breaks start at zero. Linear curves have zero curvature cost. Grid output is caller-owned. |
| `crates/creditrv-core/src/credit.rs` | Step curves, recovery and premium integrals, price inversion, peer marks, index legs and rolls. Positive schedules, no extrapolation, decimal spreads and unit notional. |
| `crates/creditrv-cli/src/main.rs` | CSV fit and flat quarterly basis interfaces. |
| `benchmarks/{kernel.rs,reference.c,check.py}` | In-process cubic timings, independent integer checksum and SciPy parity. Raw measurements in [results.json](../benchmarks/results.json). |

`scripts/verify.sh` exited 0. Formatting and Clippy passed. Seven release tests covered linear null space, coupon spread recovery, weighted residuals and peers, piecewise basis, analytic accrual and roll, cancellation and invalid grid inputs, survival and market quote conversion. SciPy independently checked zero and forward fits and flat-curve basis. Rust, Clang, NumPy and SciPy agreed exactly on the grid checksum. No hosted workflows.

Open validation boundary, no dealer quote reconciliation or external production marks. Timings apply only to grouped spline evaluation.
