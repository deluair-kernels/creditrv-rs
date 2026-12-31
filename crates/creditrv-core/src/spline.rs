use super::*;

/// Local coefficients in ascending powers of time since the left break.
#[derive(Debug, Clone)]
pub struct Cubic {
    breaks: Vec<f64>,
    pieces: Vec<[f64; 4]>,
    prefix: Vec<f64>,
}
fn integral(p: [f64; 4], x: f64) -> f64 {
    x * (p[0] + x * (p[1] / 2. + x * (p[2] / 3. + x * p[3] / 4.)))
}
fn value([a, b, c, d]: [f64; 4], x: f64) -> f64 {
    a + x * (b + x * (c + x * d))
}
impl Cubic {
    pub fn new(breaks: Vec<f64>, pieces: Vec<[f64; 4]>) -> Result<Self> {
        check(
            breaks.first() == Some(&0.)
                && !pieces.is_empty()
                && breaks.len() == pieces.len() + 1
                && pieces.iter().flatten().all(|x| x.is_finite()),
        )?;
        let mut prefix = vec![0.];
        for (w, &p) in breaks.windows(2).zip(&pieces) {
            check(positive(w[1] - w[0]))?;
            prefix.push(finite(prefix.last().unwrap() + integral(p, w[1] - w[0]))?);
        }
        Ok(Self {
            breaks,
            pieces,
            prefix,
        })
    }
    fn local(&self, t: f64) -> Result<(usize, f64)> {
        check(t >= 0. && t <= *self.breaks.last().unwrap())?;
        let i = self.breaks[1..self.pieces.len()].partition_point(|&v| v <= t);
        Ok((i, t - self.breaks[i]))
    }
    pub fn at(&self, t: f64) -> Result<f64> {
        let (i, x) = self.local(t)?;
        finite(value(self.pieces[i], x))
    }
    pub fn integrated(&self, t: f64) -> Result<f64> {
        let (i, x) = self.local(t)?;
        finite(self.prefix[i] + integral(self.pieces[i], x))
    }
    pub fn derivative(&self, t: f64) -> Result<f64> {
        let (i, x) = self.local(t)?;
        let [_, b, c, d] = self.pieces[i];
        finite(b + x * (2. * c + 3. * x * d))
    }
    /// Evaluate a grid grouped by span. Each row holds local offsets for one span.
    pub fn grid(&self, offsets: &[f64], out: &mut [f64]) -> Result<()> {
        check(
            !offsets.is_empty()
                && offsets.len() == out.len()
                && offsets.len().is_multiple_of(self.pieces.len()),
        )?;
        let n = out.len() / self.pieces.len();
        for ((xs, ys), (&p, w)) in offsets
            .chunks_exact(n)
            .zip(out.chunks_exact_mut(n))
            .zip(self.pieces.iter().zip(self.breaks.windows(2)))
        {
            let width = w[1] - w[0];
            for (&x, y) in xs.iter().zip(ys) {
                *y = if (0.0..=width).contains(&x) {
                    value(p, x)
                } else {
                    f64::NAN
                };
            }
        }
        check(out.iter().fold(true, |ok, y| ok & y.is_finite()))
    }
}

#[derive(Debug, Clone, Copy)]
pub enum Kind {
    Zero,
    Forward,
}
#[derive(Debug)]
pub struct Curve {
    pub kind: Kind,
    pub spline: Cubic,
}
impl Curve {
    pub fn zero(&self, t: f64) -> Result<f64> {
        match self.kind {
            Kind::Forward if t != 0. => finite(self.spline.integrated(t)? / t),
            _ => self.spline.at(t),
        }
    }
    pub fn forward(&self, t: f64) -> Result<f64> {
        match self.kind {
            Kind::Zero => finite(self.spline.at(t)? + t * self.spline.derivative(t)?),
            Kind::Forward => self.spline.at(t),
        }
    }
    pub fn discount(&self, t: f64) -> Result<f64> {
        finite((-t * self.zero(t)?).exp())
    }
}

// Cox-de Boor recurrence in the local power basis on one nonempty span.
fn basis(k: &[f64], span: usize) -> [[f64; 4]; 4] {
    let mut p = [[0.; 4]; 4];
    p[3][0] = 1.;
    for degree in 1..=3 {
        for j in 3 - degree..=3 {
            let i = span + j - 3;
            let mut q = [0.; 4];
            for side in 0..=1 {
                if j + side > 3 {
                    continue;
                }
                let l = k[i + side];
                let r = k[i + side + degree];
                if r == l {
                    continue;
                }
                let (a, b) = if side == 0 {
                    (k[span] - l, 1.)
                } else {
                    (r - k[span], -1.)
                };
                for h in 0..degree {
                    let v = p[j + side][h] / (r - l);
                    q[h] += a * v;
                    q[h + 1] += b * v;
                }
            }
            p[j] = q;
        }
    }
    p
}
/// One observation of the fitted ordinate, with inverse variance weight.
#[derive(Clone, Copy)]
pub struct Quote {
    pub t: f64,
    pub rate: f64,
    pub weight: f64,
}

/// Weighted cubic fit. Supply one nonnegative curvature penalty per span.
pub fn fit(kind: Kind, breaks: &[f64], lambda: &[f64], quotes: &[Quote]) -> Result<Curve> {
    check(
        !lambda.is_empty()
            && lambda.len() + 1 == breaks.len()
            && breaks[0] == 0.
            && breaks.windows(2).all(|w| positive(w[1] - w[0]))
            && quotes.len() >= 2,
    )?;
    let n = breaks.len() + 2;
    let k = [&[0.; 3][..], breaks, &[*breaks.last().unwrap(); 3]].concat();
    let mut gram = vec![[0.; 4]; n];
    let mut rhs = vec![0.; n];
    let mut polys = Vec::with_capacity(lambda.len());
    for (s, &penalty) in lambda.iter().enumerate() {
        check(penalty.is_finite() && penalty >= 0.)?;
        let p = basis(&k, s + 3);
        let h = breaks[s + 1] - breaks[s];
        // Exact integral of the product of two linear second derivatives.
        for i in 0..4 {
            for j in 0..=i {
                let mid = |a: usize| 2. * p[a][2] + 3. * h * p[a][3];
                gram[s + i][i - j] +=
                    penalty * h * (mid(i) * mid(j) + 3. * h * h * p[i][3] * p[j][3]);
            }
        }
        polys.push(p);
    }
    for &Quote { t, rate, weight } in quotes {
        check(t >= 0. && t <= breaks[n - 3] && rate.is_finite() && positive(weight))?;
        let s = breaks[1..n - 3].partition_point(|&v| v <= t);
        let row = polys[s].map(|p| value(p, t - breaks[s]));
        for i in 0..4 {
            rhs[s + i] += weight * row[i] * rate;
            for j in 0..=i {
                gram[s + i][i - j] += weight * row[i] * row[j];
            }
        }
    }
    // In-place band Cholesky and triangular solves.
    for i in 0..n {
        let scale = gram[i][0];
        for j in i.saturating_sub(3)..=i {
            let mut v = gram[i][i - j];
            for h in i.saturating_sub(3)..j {
                v -= gram[i][i - h] * gram[j][j - h];
            }
            if i == j {
                if !positive(v) || v <= scale * 64. * f64::EPSILON {
                    return Err("singular or ill-conditioned fit");
                }
                gram[i][0] = v.sqrt();
            } else {
                gram[i][i - j] = v / gram[j][0];
                rhs[i] -= gram[i][i - j] * rhs[j];
            }
        }
        rhs[i] /= gram[i][0];
    }
    for i in (0..n).rev() {
        for j in i + 1..n.min(i + 4) {
            rhs[i] -= gram[j][j - i] * rhs[j];
        }
        rhs[i] /= gram[i][0];
    }
    let pieces = polys
        .iter()
        .enumerate()
        .map(|(s, p)| std::array::from_fn(|j| (0..4).map(|i| p[i][j] * rhs[s + i]).sum()))
        .collect();
    Ok(Curve {
        kind,
        spline: Cubic::new(breaks.to_vec(), pieces)?,
    })
}

/// Weighted population-standardized residuals, positive for cheap bonds.
pub fn rich_cheap(curve: &Curve, quotes: &[Quote]) -> Result<Vec<f64>> {
    let (mut sum, mut mean, mut m2) = (0., 0., 0.);
    let mut residuals = Vec::with_capacity(quotes.len());
    for q in quotes {
        check(positive(q.weight))?;
        let x = q.rate - curve.spline.at(q.t)?;
        sum += q.weight;
        let delta = x - mean;
        mean += q.weight / sum * delta;
        m2 += q.weight * delta * (x - mean);
        residuals.push(x);
    }
    let sigma = (m2 / sum).sqrt();
    if !positive(sigma) {
        return Err("undefined residual dispersion");
    }
    for x in &mut residuals {
        *x = finite((*x - mean) / sigma)?;
    }
    Ok(residuals)
}

/// Dirty price and cash flows per unit principal. Supply a base discount
/// curve when fitting an issuer or sector spread on top of sovereign rates.
pub struct BondQuote<'a> {
    pub flows: Schedule<'a>,
    pub price: f64,
    pub weight: f64,
}

/// Damped Gauss-Newton fit in price space, with exact integrated forward exposures.
pub fn fit_bonds(
    kind: Kind,
    breaks: &[f64],
    lambda: &[f64],
    bonds: &[BondQuote],
    base: Option<&Curve>,
) -> Result<Curve> {
    check(
        bonds.len() >= 2
            && !lambda.is_empty()
            && lambda.len() + 1 == breaks.len()
            && breaks[0] == 0.
            && breaks.windows(2).all(|w| positive(w[1] - w[0])),
    )?;
    let n = breaks.len() + 2;
    let k = [&[0.; 3][..], breaks, &[*breaks.last().unwrap(); 3]].concat();
    let mut functions = Vec::with_capacity(n);
    for i in 0..n {
        let pieces = (0..lambda.len())
            .map(|s| {
                if (s..s + 4).contains(&i) {
                    basis(&k, s + 3)[i - s]
                } else {
                    [0.; 4]
                }
            })
            .collect();
        functions.push(Curve {
            kind,
            spline: Cubic::new(breaks.to_vec(), pieces)?,
        });
    }
    let mut penalty = vec![0.; n * n];
    for (s, &l) in lambda.iter().enumerate() {
        check(l >= 0. && l.is_finite())?;
        let h = breaks[s + 1] - breaks[s];
        for i in s..s + 4 {
            for j in s..s + 4 {
                let p = functions[i].spline.pieces[s];
                let q = functions[j].spline.pieces[s];
                penalty[i * n + j] += l
                    * h
                    * ((2. * p[2] + 3. * h * p[3]) * (2. * q[2] + 3. * h * q[3])
                        + 3. * h * h * p[3] * q[3]);
            }
        }
    }
    let mut design = Vec::new();
    for bond in bonds {
        check(positive(bond.price) && positive(bond.weight) && !bond.flows.is_empty())?;
        let mut prev = 0.;
        for &(t, c) in bond.flows {
            check(positive(t - prev) && positive(c))?;
            prev = t;
            design.push(
                c * if let Some(r) = base {
                    r.discount(t)?
                } else {
                    1.
                },
            );
            for f in &functions {
                design.push(t * f.zero(t)?);
            }
        }
    }
    let mut gram = vec![0.; n * n];
    let mut step = vec![0.; n];
    let mut jac = vec![0.; n];
    let mut x = vec![0.; n];
    let mut trial = x.clone();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(u, v)| u * v).sum::<f64>();
    let mut evaluate = |x: &[f64], system: Option<(&mut [f64], &mut [f64])>| {
        let mut system = system;
        let mut loss = 0.;
        for (i, row) in penalty.chunks_exact(n).enumerate() {
            let g = dot(row, x);
            loss += x[i] * g;
            if let Some((a, b)) = &mut system {
                a[i * n..(i + 1) * n].copy_from_slice(row);
                b[i] = -g;
            }
        }
        let mut rows = design.chunks_exact(n + 1);
        for bond in bonds {
            jac.fill(0.);
            let mut residual = -bond.price;
            for row in rows.by_ref().take(bond.flows.len()) {
                let pv = row[0] * (-dot(&row[1..], x)).exp();
                residual += pv;
                if system.is_some() {
                    for (j, e) in jac.iter_mut().zip(&row[1..]) {
                        *j -= pv * e;
                    }
                }
            }
            loss += bond.weight * residual * residual;
            if let Some((a, b)) = &mut system {
                for i in 0..n {
                    let w = bond.weight * jac[i];
                    b[i] -= w * residual;
                    for j in 0..=i {
                        a[i * n + j] += w * jac[j];
                    }
                }
            }
        }
        loss
    };
    for _ in 0..80 {
        let loss = finite(evaluate(&x, Some((&mut gram, &mut step))))?;
        for i in 0..n {
            let scale = gram[i * n + i];
            for j in 0..=i {
                let v = gram[i * n + j] - dot(&gram[i * n..i * n + j], &gram[j * n..j * n + j]);
                if i == j {
                    if !positive(v) || v <= scale * 64. * f64::EPSILON {
                        return Err("singular bond fit");
                    }
                    gram[i * n + i] = v.sqrt();
                } else {
                    gram[i * n + j] = v / gram[j * n + j];
                    step[i] -= gram[i * n + j] * step[j];
                }
            }
            step[i] /= gram[i * n + i];
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                step[i] -= gram[j * n + i] * step[j];
            }
            step[i] /= gram[i * n + i];
        }
        if step.iter().all(|v| v.abs() < 1e-11) {
            let mut pieces = vec![[0.; 4]; lambda.len()];
            for (f, w) in functions.iter().zip(x) {
                for (p, q) in pieces.iter_mut().zip(&f.spline.pieces) {
                    for i in 0..4 {
                        p[i] += w * q[i];
                    }
                }
            }
            return Ok(Curve {
                kind,
                spline: Cubic::new(breaks.to_vec(), pieces)?,
            });
        }
        let mut alpha = 1.;
        loop {
            for i in 0..n {
                trial[i] = x[i] + alpha * step[i];
            }
            if evaluate(&trial, None) < loss {
                break;
            }
            alpha *= 0.5;
            if alpha < 1e-10 {
                return Err("bond fit line search stalled");
            }
        }
        x.copy_from_slice(&trial);
    }
    Err("bond fit iteration limit")
}
