# creditrv-rs

Rust library and CSV/JSON CLI for fitting sovereign and credit curves, marking bonds from comparables, reconciling bond and CDS spreads, and valuing credit index rolls. Times are years from settlement. Rates are annual decimals and dirty prices are per unit principal. Multiply spreads by 10,000 for basis points.

## Treasury results

The [Federal Reserve Gürkaynak–Sack–Wright panel](https://www.federalreserve.gov/data/nominal-yield-curve.htm) contains smoothed nominal Treasury estimates. The [extract](data/MANIFEST.md) retains 17,093 dates. There are 10,252 complete 1–30 year curves from November 1985 through December 2026, covering 307,560 yields. The ten-year zero was below the two-year zero on 923 of those dates. The slope moved from −101.53 bp on June 30, 2023 to +30.31 bp at the end of this snapshot.

<!-- empirical -->
| Date | 2Y zero % | 10Y zero % | 10Y − 2Y bp | Fit RMSE bp | 10Y par % | Duration years |
|---|---:|---:|---:|---:|---:|---:|
| 1985-11-25 | 8.3626 | 9.8969 | 153.43 | 0.2027 | 10.1504 | 6.6572 |
| 2008-12-31 | 0.5713 | 2.8791 | 230.78 | 0.3744 | 2.7925 | 8.8102 |
| 2020-03-31 | 0.2768 | 0.7858 | 50.90 | 0.0478 | 0.7802 | 9.6547 |
| 2023-06-30 | 4.8475 | 3.8322 | -101.53 | 0.2345 | 3.9508 | 8.4724 |
| 2026-12-18 | 4.7154 | 5.0185 | 30.31 | 0.0759 | 5.1094 | 8.0610 |
<!-- /empirical -->

Zeros and slopes use the published continuously compounded rates. RMSE measures the difference between those 30 rates and an equal-weight variable roughness penalty (VRP) fit on each date. The annual-pay par coupon and parallel-shift duration use fitted discount factors. They describe hypothetical par bonds. The residuals measure interpolation and smoothing differences within an already fitted curve. They cannot establish tradable mispricing.

## Run locally

```sh
cargo build --release --locked
bin=target/release/creditrv
$bin history data/gsw.csv.gz > target/history.csv
$bin trade examples/bond.json
$bin trade examples/roll.json
$bin basis 5 0.05 0.40 0.03 0.02 0.97
printf 'time,rate,weight\n1,.041,1\n2,.04,2\n3,NA,1\n5,.044,1\n' |
  $bin diagnose zero 0,2,5 0.01,0.1
```

- `history` reads a headered CSV with Date and SVENY01 through SVENY30 in percent, including gzip. It reports skipped dates on stderr and writes date, tenor, decimal zero, fitted zero, discount, and equal-weight residual score. The fixed grid uses breaks [0, 2, 5, 10, 20, 30] and penalties [0.01, 0.05, 0.2, 1, 2]. The schedule is an example chosen for this study.
- `fit` and `diagnose` take `zero|forward breaks_csv penalties_csv [path]`. Supply observations of the chosen ordinate. CSV accepts an optional `time,rate,weight` header or stdin. A .json file takes an array of objects with those fields. Both formats accept .gz. Incomplete records are counted and skipped, including CSV blanks, NA, N/A, NaN, null and dot, or JSON null and absent keys. Malformed numbers, infinities and nonpositive weights fail. `diagnose` prints rank, retained condition number, effective degrees of freedom, weighted RSS and GCV to stderr and adds residual, leverage and HC0 standard error columns to the fitted rates.
- `basis` assumes flat rates and intensities, whole quarters and quarterly coupons. `trade` reads a [bond](examples/bond.json) or [two-series roll](examples/roll.json) with custom schedules. Use pairs of end time and forward, cash amount including redemption, or year fraction as appropriate. Credit input is either survival pairs or nested CDS triples of maturity, running coupon and protection upfront. The examples are calculation fixtures. The staged data contain no observed CDS quotes.

## Models and conventions

**Curves.** Minimize Σ wᵢ(modelᵢ − quoteᵢ)² + Σ λⱼ ∫ⱼ (g″)² dt for a clamped cubic B-spline g. Use one nonnegative penalty per span, following [Waggoner's variable penalty](https://fraser.stlouisfed.org/files/docs/historical/frbatl/wp/frbatl_wp_1997-10.pdf). For zeros, f = g + tg′. For forwards, z = ∫₀ᵗ g(u)du / t. Discounting uses exp(−tz). The banded Cholesky path in `fit` falls back to an augmented SVD at a weak pivot and requires unique coefficients. `Smoother` uses two Gauss nodes per interval for exact integrated curvature. It can return the minimum-norm solution with explicit numerical rank. Reuse it across dates with identical maturities and weights. `fit_bonds` uses damped Gauss–Newton with the augmented price Jacobian, including integrated forward exposures. Supply a fitted sovereign curve as the base to estimate issuer or sector spreads.

**Inference.** `select_gcv` compares caller-supplied penalty multipliers by n RSS / (n − tr H)², excluding saturated candidates. H is the smoother in square-root-weighted coordinates. `Diagnostics::standard_errors` estimates pointwise uncertainty in fitted ordinates conditional on weights and penalties. HC0 uses raw residuals, HC1 uses n/(n − tr H), and HC2/HC3 divide squared residuals by one or two powers of 1 − leverage. Cluster versions use CRV1 with G/(G − 1) × (n − 1)/(n − tr H), CRV2 with inverse square-root adjustment of I − Hgg, or CRV3 with inverse adjustment and (G − 1)/G. These are leverage-based extensions to penalized fits. HAC uses Bartlett weights in input order. Wild bootstrap applies seeded Rademacher signs to residuals and reports replicate standard deviations. These estimates omit smoothing bias and model selection uncertainty. CRV2/3 need nonsingular within-group corrections. Choose a defensible ordering or grouping before using these options.

**Relative value.** `rich_cheap` centers observed minus fitted rates and divides by weighted population standard deviation. Positive scores indicate cheapness. `matrix` matches sector and seniority and applies a Gaussian kernel over scaled maturity and rating gaps. It normalizes confidence weights in log space, adds the weighted peer Z residual to the fitted maturity spread and discounts the target cash flows with this constant additional Z. Effective peer count is (Σw)²/Σw². Callers should filter implausibly distant peers.

**Bond–CDS basis.** With discount D, survival Q and intensity h, solve P = Σ CᵢDᵢQᵢ + R∫DQh dt by shifting every hazard by the same amount. Recompute PECS = (1 − R)∫DQh dt / A on the shifted curve. A includes scheduled risky premiums and linear premium accrual through default. Integration splits at every rate, hazard and payment boundary and uses exponential moments. See the [New York Fed staff report, appendix A](https://www.newyorkfed.org/medialibrary/media/research/staff_reports/sr650.pdf). Z solves P = Σ CᵢDᵢ exp(−Ztᵢ). Spot par ASW = (Σ CᵢDᵢ − P) / Σ αᵢDᵢ on a single projection and discount curve. Thus CDS − PECS = (CDS − Z) + (Z − ASW) + (ASW − PECS).

**CDX and iTraxx.** `hazards` uses log-linear survival. `bootstrap_cds` calibrates nonnegative step intensities sequentially from upfront or par quotes on nested schedules. `index` sums weighted protection PVs L and risky annuities A separately. Intrinsic spread is L/A, skew is market minus intrinsic, and fair protection upfront is L − coupon × A. `contributions` exposes each name's PVs and annuity share. Original-notional weights sum to the surviving factor. Market spread conversion uses intrinsic A unless supplied a market annuity. The library also accepts upfront with annuity. `roll(old, new)` buys new and sells old protection at equal original notional. Excess cost is the market upfront difference less the fair difference.

## Local benchmarks

[Recorded run](benchmarks/results.json) on Apple M4, macOS arm64, Rust 1.101.0, Apple Clang 21, Python 3.12.13 with NumPy 2.6.0 and SciPy 1.18.1, R 4.6.2. Each median covers nine samples after two warmups. Each sample executes 256 full passes over the same 307,560 observations in process. Times include native worker creation once per sample. CSV parsing, calibration, packing, process startup, file output and checksums are outside the clocks.

<!-- timings -->
| Kernel | Engine | Median ms | Time / Rust | Checksum | Absolute checksum Δ | Max absolute cell Δ |
|---|---|---:|---:|---:|---:|---:|
| Par risk | Rust | 16.5904 | 1.000× | 52528168.79826692 | 0 | 0 |
| Par risk | Clang | 16.4460 | 0.991× | 52528168.79826692 | 0 | 0 |
| Par risk | NumPy | 365.6193 | 22.038× | 52528168.79826692 | 0 | 1.13687e-13 |
| Par risk | R | 1077.0000 | 64.917× | 52528168.79826692 | 0 | 1.13687e-13 |
| Rich-cheap | Rust | 18.7124 | 1.000× | 263150.674090245 | 0 | 0 |
| Rich-cheap | Clang | 19.2090 | 1.027× | 263150.674090245 | 0 | 0 |
| Rich-cheap | NumPy | 126.3209 | 6.751× | 263150.674090245 | 0 | 1.08358e-13 |
| Rich-cheap | R | 361.0000 | 19.292× | 263150.674090245 | 0 | 1.08358e-13 |
<!-- /timings -->

The sum of the two medians was 35.30 ms in Rust and 35.66 ms in Clang, a difference small enough to treat as a tie. The combined ratios were 13.93× versus NumPy and 40.73× versus R. The rich-cheap kernel alone fell short of 10× versus NumPy. CPU scheduling and cache state can change the ordering.

- **Par risk** computes the annual coupon (1 − Dₙ)/ΣDᵢ and the first two discounted cash-flow time moments at every maturity. These are positive dollar duration and convexity under a parallel continuous zero-rate shift.
- **Rich-cheap** standardizes observed minus fitted zeros across maturities for each date. Weights tD(t) are proportional to zero-coupon DV01. The separate CLI history report uses equal weights.
- Rust and C use the same double-precision inputs, four workers, 64-date blocks, fused operations and reusable output planes. Rust uses native CPU code generation and fat LTO, C uses `clang -O3 -mcpu=native`. NumPy uses vectorized operations with reusable buffers. Base R uses vectorized columns. Neither scripting reference launches explicit workers. Checksums sum absolute outputs with `math.fsum`. Every output cell is compared to Rust. SciPy separately checks the fitted panel, discount factors, and credit examples. No dealer system was timed.

Run `./scripts/verify.sh` with Rust, rustfmt, Clippy, Clang and Python 3.11+ with NumPy and SciPy. The script uses /tmp/sota-venv/bin/python if present and otherwise python3. R runs when Rscript is available. Local verification writes fresh measurements to target/results.json and checks the published tables. Use `RECORD=1 ./scripts/verify.sh` to replace the snapshot and tables. Revisit the surrounding interpretation after recording.

## Limits

Callers supply calendars, day counts, liquidity inputs and credit quotes. There is no extrapolation, optionality, default settlement lag or ISDA date engine. Credit valuation assumes piecewise constant forwards and intensities, recovery of par at default and accrual starting at time zero. Hazard shifts preserve nonnegative intensities. Bisection uses finite brackets with an upper bound of 100 and cannot establish uniqueness for distressed bonds. The comparable estimator is independent of proprietary BVAL data and methodology. Treasury validation does not establish accuracy against traded corporate bonds or index marks.

MIT licensed.
