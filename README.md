# creditrv-rs

Dependency-free Rust analytics for fixed-rate bond relative value, CDS basis and credit index rolls. Inputs are year fractions from settlement, annual decimal rates and dirty prices per unit principal. Multiply a spread by 10,000 for basis points.

## Use

Build with `cargo build --release`. The CLI writes CSV. The fit command reads headerless `time,rate,weight` rows. Pass increasing breaks starting at zero and one penalty per interval. The basis command uses flat instantaneous rates and hazard, regular quarterly coupons and a common quarterly accrual schedule.

```sh
target/release/creditrv fit forward "$BREAKS_CSV" "$PENALTIES_CSV" < forwards.csv
target/release/creditrv basis "$YEARS" "$COUPON" "$RECOVERY" "$RATE" "$HAZARD" "$DIRTY"
```

Use the library for irregular schedules, coupon-price fits, peer marks and multi-name portfolios. Add `creditrv-core` from this Git repository. Each schedule row pairs a payment time with either a cash amount including redemption or a premium/swap accrual fraction.

```rust
use creditrv_core::{basis, hazards, Basis, Name, Result, Schedule, Steps};

fn trade(forwards: Schedule, survival: Schedule, recovery: f64,
         flows: Schedule, dirty: f64, premiums: Schedule, swap: Schedule)
         -> Result<Basis> {
    let h = hazards(survival)?;
    let name = Name { hazard: Steps::new(&h)?, recovery };
    basis(Steps::new(forwards)?, name, flows, dirty, premiums, swap)
}
```

## Valuation conventions

- **Curves.** For a clamped cubic B-spline g, minimize Σ wᵢ(modelᵢ − quoteᵢ)² + Σ λⱼ ∫ⱼ (g″)² dt. Constant penalties give fixed smoothing. [Waggoner's variable penalty](https://fraser.stlouisfed.org/files/docs/historical/frbatl/wp/frbatl_wp_1997-10.pdf) lets curvature vary by maturity. `fit` takes observations of g itself and solves a banded Cholesky system. `fit_bonds` uses damped Gauss–Newton on discounted cash flows with an optional base curve. Fit sovereign rates first, then issuer or sector spreads against that base. For zero rates, f = g + tg′. For forwards, z = ∫₀ᵗ g(u)du / t. Discounting uses exp(−tz).
- **Relative value.** `rich_cheap` centers observed minus fitted rates and divides by weighted population standard deviation. Positive scores indicate cheapness. `matrix` matches sector and seniority, then multiplies confidence weights by exp(−(d² + g²)/2) for scaled maturity and rating gaps. Add the weighted mean peer Z residual to the target maturity's fitted zero spread, then discount every cash flow at that constant additional Z. Effective peer count is (Σw)²/Σw².
- **Bond–CDS basis.** With discount D, survival Q and intensity h, solve P = Σ CᵢDᵢQᵢ + R∫DQh dt by shifting every hazard by the same amount. Recompute PECS = (1 − R)∫DQh dt / A on the shifted curve. A includes scheduled risky premiums and linear premium accrual through default. Integration splits at every rate, hazard and payment boundary and uses exponential moments. See the [New York Fed staff report, appendix A](https://www.newyorkfed.org/medialibrary/media/research/staff_reports/sr650.pdf). Z solves P = Σ CᵢDᵢ exp(−Ztᵢ). Spot par ASW = (Σ CᵢDᵢ − P) / Σ αᵢDᵢ on a single projection and discount curve. Each basis is unshifted CDS par minus the respective bond spread. Thus CDS − PECS = (CDS − Z) + (Z − ASW) + (ASW − PECS).
- **CDX and iTraxx.** `index` sums weighted protection PVs L and risky annuities A separately. Intrinsic spread is L/A, skew is market minus intrinsic, and fair protection upfront is L − coupon × A. Weights use original notional and sum to the surviving factor. `Market::Spread` uses intrinsic A for conversion. Supply a market annuity with `SpreadAnnuity` or `Upfront` for independent market PV. `roll(old, new)` prices buying new and selling old protection at equal original notional. Excess cost is the market upfront difference less the fair difference.

## Local verification and performance

Run `scripts/verify.sh` with Rust, rustfmt, Clippy, Clang and uv. It checks for hosted workflows, runs release tests, compares fits to SciPy B-splines and credit values to quadrature and Brent roots, then regenerates [results.json](benchmarks/results.json).

Measured on Apple M5 Max. Each sample evaluates 8,192 points on 16 spans 8,192 times in process. Two warmups precede nine timed runs. The analytic spline Σₖ max(t − k, 0)³ on a binary grid yields the exact checksum `31203296.73046875` in every implementation.

| Implementation | Median ms | Time / Rust |
|---|---:|---:|
| Rust release | 25.60 | 1.00× |
| Clang -O3 | 32.03 | 1.25× |
| NumPy broadcasting | 118.09 | 4.61× |
| SciPy PPoly | 195.37 | 7.63× |

Rust and C reuse output buffers with span-local coordinates. NumPy broadcasts local coordinates and allocates intermediates. SciPy locates spans from absolute times. These timings cover cubic evaluation only. Calibration, credit valuation, setup, process startup and checksum reduction are excluded.

## Scope

Callers supply knots, smoothing strengths, peer classifications, calendars, accruals and calibrated curves. The matrix is an independent estimator with no proprietary BVAL data or methodology. There is no extrapolation, optionality, default settlement lag or ISDA date engine. Credit valuation assumes piecewise constant forwards and hazards, recovery of par at default and accrual starting at time zero. Hazard shifts preserve nonnegative intensities. Bisection requires a bracketed root and does not establish uniqueness for distressed bonds. Validate conventions and liquidity inputs before using marks in production.

MIT licensed.
