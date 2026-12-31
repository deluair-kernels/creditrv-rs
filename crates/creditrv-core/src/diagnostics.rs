//! Fixed-design penalized least squares. All leverage and residual
//! corrections operate in sqrt(weight)-scaled observation space.
use super::*;
use nalgebra::{DMatrix as Mat, DVector as VecD};

fn knots(b: &[f64]) -> Vec<f64> {
    [&[0.; 3][..], b, &[*b.last().unwrap(); 3]].concat()
}

pub(crate) fn curvature(b: &[f64], lambda: &[f64]) -> Result<Mat<f64>> {
    check(
        !lambda.is_empty()
            && b.len() == lambda.len() + 1
            && b[0] == 0.
            && b.windows(2).all(|p| positive(p[1] - p[0])),
    )?;
    let k = knots(b);
    let mut p = Mat::zeros(2 * lambda.len(), b.len() + 2);
    // Two-point Gauss-Legendre is exact for squared linear curvature.
    for (s, &l) in lambda.iter().enumerate() {
        check(l.is_finite() && l >= 0.)?;
        let h = b[s + 1] - b[s];
        for (i, [_, _, c, d]) in spline::span_basis(&k, s + 3).into_iter().enumerate() {
            for j in 0..2 {
                let x = h * (0.5 + (2. * j as f64 - 1.) / 12f64.sqrt());
                p[(2 * s + j, s + i)] = finite((l * h / 2.).sqrt() * (2. * c + 6. * d * x))?;
            }
        }
    }
    Ok(p)
}

pub(crate) fn inverse(a: Mat<f64>) -> Result<(Mat<f64>, usize, f64)> {
    check(a.iter().all(|x| x.is_finite()))?;
    let scale = a.nrows().max(a.ncols()) as f64;
    let svd = a
        .clone()
        .try_svd(true, true, 8. * f64::EPSILON, 1000)
        .ok_or("SVD failed")?;
    // Small singular values can converge while the retained vectors are
    // inaccurate. Guard the factorization before applying the rank cutoff.
    let reconstructed = svd.clone().recompose()?;
    let tolerance = 128. * scale * f64::EPSILON * a.amax();
    if !reconstructed
        .iter()
        .zip(a.iter())
        .all(|(x, y)| (x - y).abs() <= tolerance)
    {
        return Err("inaccurate SVD reconstruction");
    }
    let s = &svd.singular_values;
    let tol = finite(scale * f64::EPSILON * s[0])?;
    let rank = s.iter().take_while(|&&x| x > tol).count();
    check(rank > 0)?;
    let condition = finite(s[0] / s[rank - 1])?;
    let pinv = svd.pseudo_inverse(tol)?;
    check(pinv.iter().all(|x| x.is_finite()))?;
    Ok((pinv, rank, condition))
}

/// Reusable operator for a fixed grid, weight vector and penalty schedule.
pub struct Smoother {
    breaks: Vec<f64>,
    grid: Vec<(f64, f64)>,
    x: Mat<f64>,
    map: Mat<f64>,
    pub rank: usize,
    /// Ratio of largest to smallest retained singular value.
    pub condition: f64,
}

pub struct Diagnostics {
    pub curve: Curve,
    pub rank: usize,
    pub condition: f64,
    pub effective_df: f64,
    pub weighted_rss: f64,
    pub gcv: Option<f64>,
    pub leverage: Vec<f64>,
    pub residuals: Vec<f64>,
    design: Mat<f64>,
    map: Mat<f64>,
    roots: Vec<f64>,
}

impl Smoother {
    pub fn new(b: &[f64], lambda: &[f64], q: &[Quote]) -> Result<Self> {
        check(q.len() >= 2)?;
        let penalty = curvature(b, lambda)?;
        let m = q.len();
        let k = knots(b);
        let n = b.len() + 2;
        let mut a = Mat::zeros(m + penalty.nrows(), n);
        a.rows_mut(m, penalty.nrows()).copy_from(&penalty);
        for (i, r) in q.iter().enumerate() {
            check(positive(r.weight) && r.t >= 0. && r.t <= b[b.len() - 1])?;
            let s = b[1..b.len() - 1].partition_point(|&t| t <= r.t);
            for (j, p) in spline::span_basis(&k, s + 3).into_iter().enumerate() {
                a[(i, s + j)] = r.weight.sqrt() * spline::value(p, r.t - b[s]);
            }
        }
        let x = a.rows(0, m).into_owned();
        let (inv, rank, condition) = inverse(a)?;
        Ok(Self {
            breaks: b.to_vec(),
            grid: q.iter().map(|r| (r.t, r.weight)).collect(),
            x,
            map: inv.columns(0, m).into_owned(),
            rank,
            condition,
        })
    }
    pub(crate) fn unique(&self, kind: Kind, q: &[Quote]) -> Result<Curve> {
        if self.rank < self.map.nrows() {
            return Err("rank deficient spline design");
        }
        self.curve(kind, q)
    }
    /// Returns the minimum-norm coefficient solution, including at reduced rank.
    pub fn curve(&self, kind: Kind, q: &[Quote]) -> Result<Curve> {
        check(
            q.len() == self.grid.len()
                && q.iter()
                    .zip(&self.grid)
                    .all(|(r, &pair)| (r.t, r.weight) == pair && r.rate.is_finite()),
        )?;
        let c =
            &self.map * VecD::from_iterator(q.len(), q.iter().map(|r| r.rate * r.weight.sqrt()));
        let k = knots(&self.breaks);
        let pieces = (0..self.breaks.len() - 1)
            .map(|s| {
                let p = spline::span_basis(&k, s + 3);
                std::array::from_fn(|j| (0..4).map(|i| p[i][j] * c[s + i]).sum())
            })
            .collect();
        Ok(Curve {
            kind,
            spline: Cubic::new(self.breaks.clone(), pieces)?,
        })
    }
    pub fn diagnose(&self, kind: Kind, q: &[Quote]) -> Result<Diagnostics> {
        let curve = self.curve(kind, q)?;
        let residuals = q
            .iter()
            .map(|r| finite(r.rate - curve.spline.at(r.t)?))
            .collect::<Result<Vec<_>>>()?;
        let weighted_rss = finite(
            q.iter()
                .zip(&residuals)
                .map(|(r, e)| r.weight * e * e)
                .sum(),
        )?;
        // Avoid materializing the observations-by-observations smoother.
        let leverage = (0..q.len())
            .map(|i| finite(self.x.row(i).transpose().dot(&self.map.column(i))))
            .collect::<Result<Vec<_>>>()?;
        let effective_df = finite(leverage.iter().sum())?;
        let m = q.len() as f64;
        let gcv = if m - effective_df > 1e-10 {
            Some(finite(m * weighted_rss / (m - effective_df).powi(2))?)
        } else {
            None
        };
        Ok(Diagnostics {
            curve,
            rank: self.rank,
            condition: self.condition,
            effective_df,
            weighted_rss,
            gcv,
            leverage,
            residuals,
            design: self.x.clone(),
            map: self.map.clone(),
            roots: q.iter().map(|r| r.weight.sqrt()).collect(),
        })
    }
}

/// Select the finite minimum GCV over caller-specified penalty multipliers.
pub fn select_gcv(
    kind: Kind,
    b: &[f64],
    lambda: &[f64],
    q: &[Quote],
    scales: &[f64],
) -> Result<(f64, Diagnostics)> {
    let mut best = None;
    let mut score = f64::INFINITY;
    for &scale in scales {
        check(scale.is_finite() && scale >= 0.)?;
        let l: Vec<_> = lambda.iter().map(|x| x * scale).collect();
        let d = Smoother::new(b, &l, q)?.diagnose(kind, q)?;
        if let Some(g) = d.gcv
            && g < score
        {
            score = g;
            best = Some((scale, d));
        }
    }
    best.ok_or("no nonsaturated candidate")
}

#[derive(Clone, Copy)]
pub enum Correction {
    One,
    Two,
    Three,
}
pub enum Errors<'a> {
    HC0,
    HC1,
    HC2,
    HC3,
    Cluster(&'a [u64], Correction),
    /// Bartlett kernel in input row order.
    Hac(usize),
    /// Fixed-design Rademacher wild bootstrap, centered on replicate mean.
    Wild {
        draws: usize,
        seed: u64,
    },
}
impl Diagnostics {
    /// Pointwise standard errors of fitted ordinates at the input tenors.
    /// Conditional on the smoothing schedule, without a smoothing bias correction.
    pub fn standard_errors(&self, method: Errors) -> Result<Vec<f64>> {
        let m = self.roots.len();
        check(self.leverage.len() == m && self.residuals.len() == m)?;
        let n = m as f64;
        // Accumulate the covariance in coefficient space, then project
        // onto the unweighted rows. Only CR2/CR3 need within-group blocks.
        let p = self.map.nrows();
        let e = VecD::from_iterator(
            m,
            self.residuals.iter().zip(&self.roots).map(|(e, w)| e * w),
        );
        let mut score = self.map.clone();
        for j in 0..m {
            score.column_mut(j).scale_mut(e[j]);
        }
        let mut covariance = Mat::<f64>::zeros(p, p);
        match method {
            Errors::Cluster(ids, version) => {
                check(ids.len() == m)?;
                let mut groups = std::collections::BTreeMap::new();
                for (i, id) in ids.iter().enumerate() {
                    groups.entry(id).or_insert_with(Vec::new).push(i);
                }
                let g = groups.len() as f64;
                check(g > 1.)?;
                for idx in groups.values() {
                    let mut u = e.select_rows(idx);
                    if !matches!(version, Correction::One) {
                        let h = self.design.select_rows(idx) * self.map.select_columns(idx);
                        let a = (Mat::identity(idx.len(), idx.len()) - (&h + h.transpose()) * 0.5)
                            .symmetric_eigen();
                        check(a.eigenvalues.iter().all(|&v| v > 1e-10))?;
                        let mut v = a.eigenvectors.transpose() * u;
                        for (y, &x) in v.iter_mut().zip(a.eigenvalues.iter()) {
                            *y /= if matches!(version, Correction::Two) {
                                x.sqrt()
                            } else {
                                x
                            };
                        }
                        u = a.eigenvectors * v;
                    }
                    let s = self.map.select_columns(idx) * u;
                    covariance.ger(1., &s, &s, 1.);
                }
                covariance *= match version {
                    Correction::One => {
                        check(n - self.effective_df > 1e-10)?;
                        g / (g - 1.) * (n - 1.) / (n - self.effective_df)
                    }
                    Correction::Two => 1.,
                    Correction::Three => (g - 1.) / g,
                };
            }
            Errors::Hac(lags) => {
                check(lags < m)?;
                covariance = &score * score.transpose();
                for lag in 1..=lags {
                    let kernel = 1. - lag as f64 / (lags + 1) as f64;
                    let cross = score.columns(lag, m - lag) * score.columns(0, m - lag).transpose();
                    covariance += (&cross + cross.transpose()) * kernel;
                }
            }
            Errors::Wild { draws, mut seed } => {
                check(draws >= 2 && seed != 0)?;
                let mut mean = VecD::<f64>::zeros(p);
                let mut signs = VecD::<f64>::zeros(m);
                let mut sample = mean.clone();
                for d in 1..=draws {
                    for x in signs.iter_mut() {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        *x = if seed >> 63 == 1 { 1. } else { -1. };
                    }
                    score.mul_to(&signs, &mut sample);
                    sample -= &mean;
                    mean.axpy(1. / d as f64, &sample, 1.);
                    covariance.ger((d - 1) as f64 / d as f64, &sample, &sample, 1.);
                }
                covariance /= (draws - 1) as f64;
            }
            method => {
                for j in 0..m {
                    let gap = 1. - self.leverage[j];
                    let factor = match method {
                        Errors::HC0 => 1.,
                        Errors::HC1 => {
                            check(n - self.effective_df > 1e-10)?;
                            n / (n - self.effective_df)
                        }
                        Errors::HC2 => {
                            check(gap > 1e-10)?;
                            1. / gap
                        }
                        Errors::HC3 => {
                            check(gap > 1e-10)?;
                            1. / gap.powi(2)
                        }
                        _ => unreachable!(),
                    };
                    let col = score.column(j);
                    covariance.ger(factor, &col, &col, 1.);
                }
            }
        }
        let tmp = &self.design * covariance;
        self.design
            .row_iter()
            .zip(tmp.row_iter())
            .zip(&self.roots)
            .map(|((row, v), w)| {
                let var = finite(row.dot(&v))?;
                check(var >= -128. * f64::EPSILON * row.norm() * v.norm())?;
                finite(var.max(0.).sqrt() / w)
            })
            .collect()
    }
}
