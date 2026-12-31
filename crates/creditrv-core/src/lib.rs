//! Times in years, rates in decimals, present values per unit principal.
#![forbid(unsafe_code)]
mod credit;
mod spline;
pub use credit::*;
pub use spline::*;

pub type Result<T> = std::result::Result<T, &'static str>;
fn check(ok: bool) -> Result<()> {
    ok.then_some(()).ok_or("invalid input or non-finite result")
}
fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}
fn finite(x: f64) -> Result<f64> {
    check(x.is_finite())?;
    Ok(x)
}

mod diagnostics;
pub use diagnostics::*;
mod ladder;
pub use ladder::*;
