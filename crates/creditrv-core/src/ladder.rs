use super::*;

/// Annual par bonds repriced under a parallel continuously compounded zero shift.
/// All dates for maturity 1, then all dates for maturity 2, etc.
pub struct ParLadder<'a> {
    discounts: &'a [f64],
    dates: usize,
}
impl<'a> ParLadder<'a> {
    pub fn new(discounts: &'a [f64], dates: usize) -> Result<Self> {
        check(dates > 0 && !discounts.is_empty() && discounts.len().is_multiple_of(dates))?;
        // Bound the reciprocal annuity and the sum of t² D(t) before
        // entering the repeated pricing loop.
        let upper = f64::MAX / (4. * ((discounts.len() / dates) as f64).powi(3));
        check(
            discounts
                .iter()
                .all(|x| (f64::MIN_POSITIVE..=upper).contains(x)),
        )?;
        Ok(Self { discounts, dates })
    }
    /// Output planes: par coupon, positive dollar duration, dollar convexity.
    /// Each has the same layout as discounts. No allocations per call.
    #[inline]
    pub fn evaluate(&self, out: &mut [f64]) -> Result<()> {
        let n = self.discounts.len();
        check(out.len() == 3 * n)?;
        let (coupon, rest) = out.split_at_mut(n);
        let (duration, convexity) = rest.split_at_mut(n);
        const BLOCK: usize = 64;
        let m = self.dates;
        for start in (0..m).step_by(BLOCK) {
            let len = BLOCK.min(m - start);
            let mut block = |len: usize| {
                let mut a = [0.; BLOCK];
                let mut b = [0.; BLOCK];
                let mut c = [0.; BLOCK];
                for (i, row) in self.discounts.chunks_exact(m).enumerate() {
                    let t = (i + 1) as f64;
                    let range = i * m + start..i * m + start + len;
                    let d = &row[start..start + len];
                    let p = &mut coupon[range.clone()];
                    let u = &mut duration[range.clone()];
                    let v = &mut convexity[range];
                    for j in 0..len {
                        let td = t * d[j];
                        let ttd = t * td;
                        a[j] += d[j];
                        b[j] += td;
                        c[j] += ttd;
                        let rate = (1. - d[j]) / a[j];
                        p[j] = rate;
                        u[j] = rate.mul_add(b[j], td);
                        v[j] = rate.mul_add(c[j], ttd);
                    }
                }
            };
            // Expose a constant trip count for full tiles.
            if len == BLOCK {
                block(BLOCK)
            } else {
                block(len)
            }
        }
        Ok(())
    }
}

/// Weighted cross-sectional rich/cheap scores for a rectangular quote
/// panel. As in ParLadder, dates are contiguous within each tenor.
pub struct ResidualPanel<'a> {
    observed: &'a [f64],
    fitted: &'a [f64],
    weights: &'a [f64],
    dates: usize,
}

impl<'a> ResidualPanel<'a> {
    pub fn new(
        observed: &'a [f64],
        fitted: &'a [f64],
        weights: &'a [f64],
        dates: usize,
    ) -> Result<Self> {
        check(
            dates > 0
                && observed.len() == fitted.len()
                && weights.len() == observed.len()
                && weights.iter().all(|&w| positive(w))
                && observed.len().is_multiple_of(dates)
                && observed.len() / dates >= 2
                && observed.iter().chain(fitted).all(|x| x.is_finite()),
        )?;
        Ok(Self {
            observed,
            fitted,
            weights,
            dates,
        })
    }
    /// Shift by the first residual before accumulating moments. Undefined dispersions
    /// return an error. Output is scratch space until the call succeeds.
    pub fn scores(&self, out: &mut [f64]) -> Result<()> {
        const TILE: usize = 64;
        let m = self.dates;
        check(out.len() == self.observed.len())?;

        for start in (0..m).step_by(TILE) {
            let mut block = |len: usize| -> Result<()> {
                let mut mean = [0.; TILE];
                let mut variance = [0.; TILE];
                let mut sum = [0.; TILE];
                let mut origin = [0.; TILE];
                for (j, a) in origin[..len].iter_mut().enumerate() {
                    *a = self.observed[start + j] - self.fitted[start + j];
                }
                for (((x, y), w), z) in self
                    .observed
                    .chunks_exact(m)
                    .zip(self.fitted.chunks_exact(m))
                    .zip(self.weights.chunks_exact(m))
                    .zip(out.chunks_exact_mut(m))
                {
                    let x = &x[start..start + len];
                    let y = &y[start..start + len];
                    let w = &w[start..start + len];
                    let z = &mut z[start..start + len];
                    for j in 0..len {
                        z[j] = (x[j] - y[j]) - origin[j];
                        let wz = w[j] * z[j];
                        variance[j] = wz.mul_add(z[j], variance[j]);
                        mean[j] += wz;
                        sum[j] += w[j];
                    }
                }
                for j in 0..len {
                    let inv = 1. / sum[j];
                    mean[j] *= inv;
                    variance[j] = 1. / (-mean[j]).mul_add(mean[j], variance[j] * inv).sqrt();
                }
                check(variance[..len].iter().fold(true, |ok, &v| ok & positive(v)))?;
                for row in out.chunks_exact_mut(m) {
                    let z = &mut row[start..start + len];
                    for j in 0..len {
                        z[j] = (z[j] - mean[j]) * variance[j];
                    }
                }
                Ok(())
            };
            if m - start >= TILE {
                block(TILE)?
            } else {
                block(m - start)?
            }
        }
        Ok(())
    }
}
