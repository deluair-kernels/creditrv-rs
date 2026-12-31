use super::*;

/// Log-linear survival interpolation from Q(0)=1. Output feeds Steps::new.
pub fn hazards(survival: &[(f64, f64)]) -> Result<Vec<(f64, f64)>> {
    check(!survival.is_empty())?;
    let (mut start, mut prev) = (0., 1.);
    let mut rows = Vec::with_capacity(survival.len());
    for &(t, q) in survival {
        check(positive(t - start) && positive(q) && q <= prev)?;
        let h = if q > prev * 0.5 {
            -((q - prev) / prev).ln_1p()
        } else {
            prev.ln() - q.ln()
        };
        rows.push((t, finite(h / (t - start))?));
        start = t;
        prev = q;
    }
    Ok(rows)
}

/// (end time, value). Values are instantaneous forwards or default intensities.
#[derive(Debug, Clone, Copy)]
pub struct Steps<'a>(&'a [(f64, f64)]);
impl<'a> Steps<'a> {
    pub fn new(rows: &'a [(f64, f64)]) -> Result<Self> {
        let mut start = 0.;
        for &(end, v) in rows {
            check(positive(end - start) && v.is_finite())?;
            start = end;
        }
        check(start > 0.)?;
        Ok(Self(rows))
    }
    fn covers(self, t: f64) -> Result<()> {
        check(t >= 0. && t <= self.0.last().unwrap().0)
    }
    pub fn discount(self, t: f64) -> Result<f64> {
        self.covers(t)?;
        let (mut start, mut integral) = (0., 0.);
        for &(end, r) in self.0 {
            integral += (end.min(t) - start) * r;
            if end >= t {
                break;
            }
            start = end;
        }
        finite((-integral).exp())
    }
    fn floor(self, t: f64) -> Result<f64> {
        self.covers(t)?;
        let mut min = f64::INFINITY;
        for &(end, v) in self.0 {
            check(v >= 0.)?;
            min = min.min(v);
            if end >= t {
                break;
            }
        }
        Ok(-min)
    }
}

/// End times paired with cash amounts (bond) or year fractions (premium/swap).
pub type Schedule<'a> = &'a [(f64, f64)];
fn maturity(rows: Schedule) -> Result<f64> {
    let mut prev = 0.;
    for &(end, v) in rows {
        check(positive(end - prev) && positive(v))?;
        prev = end;
    }
    check(prev > 0.)?;
    Ok(prev)
}

#[derive(Debug, Clone, Copy)]
pub struct Legs {
    pub protection: f64,
    pub annuity: f64,
}
impl Legs {
    pub fn par(self) -> f64 {
        self.protection / self.annuity
    }
    pub fn upfront(self, coupon: f64) -> f64 {
        self.protection - coupon * self.annuity
    }
}

// Integrals of exp(-ku) and u exp(-ku) over [0,h].
fn moments(k: f64, h: f64) -> (f64, f64, f64) {
    let x = k * h;
    let e = (-x).exp();
    if x.abs() < 0.01 {
        let (mut a, mut b, mut term) = (1., 0.5, 1.);
        for i in 1..=7 {
            term *= -x / i as f64;
            a += term / (i + 1) as f64;
            b += term / (i + 2) as f64;
        }
        (h * a, h * h * b, e)
    } else {
        let a = -(-x).exp_m1() / k;
        (a, (a - h * e) / k, e)
    }
}

/// Returns discounted default mass and the survival-contingent payment PV.
fn integrate(
    r: Steps,
    hazard: Steps,
    shift: f64,
    rows: Schedule,
    accrue: bool,
) -> Result<(f64, f64)> {
    let (mut i, mut j, mut t, mut dq, mut mass, mut pv) = (0, 0, 0., 1., 0., 0.);
    for &(end, amount) in rows {
        let start = t;
        while t < end {
            let (rd, f) = r.0[i];
            let (hd, base) = hazard.0[j];
            let next = end.min(rd).min(hd);
            let h = base + shift;
            let (a, b, e) = moments(f + h, next - t);
            mass += dq * h * a;
            if accrue {
                pv += dq * h * amount / (end - start) * ((t - start) * a + b);
            }
            dq *= e;
            t = next;
            i += usize::from(t == rd);
            j += usize::from(t == hd);
        }
        pv += dq * amount;
    }
    Ok((finite(mass)?, finite(pv)?))
}

#[derive(Clone, Copy)]
pub struct Name<'a> {
    pub hazard: Steps<'a>,
    pub recovery: f64,
}
impl Name<'_> {
    fn validate(self, r: Steps, t: f64) -> Result<f64> {
        r.covers(t)?;
        check((0.0..1.0).contains(&self.recovery))?;
        self.hazard.floor(t)
    }
    pub fn cds(self, r: Steps, premiums: Schedule, shift: f64) -> Result<Legs> {
        check(shift.is_finite() && shift >= self.validate(r, maturity(premiums)?)?)?;
        let (mass, annuity) = integrate(r, self.hazard, shift, premiums, true)?;
        check(positive(annuity))?;
        Ok(Legs {
            protection: mass * (1. - self.recovery),
            annuity,
        })
    }
    pub fn bond(self, r: Steps, flows: Schedule, shift: f64) -> Result<f64> {
        check(shift.is_finite() && shift >= self.validate(r, maturity(flows)?)?)?;
        let (mass, pv) = integrate(r, self.hazard, shift, flows, false)?;
        finite(pv + self.recovery * mass)
    }
}

fn solve(
    mut lo: f64,
    mut hi: f64,
    price: f64,
    mut pv: impl FnMut(f64) -> Result<f64>,
) -> Result<f64> {
    let mut left = pv(lo)? - price;
    let right = pv(hi)? - price;
    let tol = 2e-14 * price.abs().max(1.);
    if left.abs() <= tol {
        return Ok(lo);
    }
    if right.abs() <= tol {
        return Ok(hi);
    }
    if left.signum() == right.signum() {
        return Err("price outside calibration bracket");
    }
    for _ in 0..100 {
        let mid = (lo + hi) / 2.;
        let err = pv(mid)? - price;
        if err.abs() <= tol {
            return Ok(mid);
        }
        if err.signum() == left.signum() {
            lo = mid;
            left = err;
        } else {
            hi = mid;
        }
    }
    Err("price residual exceeds tolerance")
}
pub fn z_spread(r: Steps, flows: Schedule, price: f64) -> Result<f64> {
    let t = maturity(flows)?;
    check(positive(price))?;
    r.covers(t)?;
    // Discount once, outside the root loop.
    let cash = flows
        .iter()
        .map(|&(u, c)| Ok((u, finite(c * r.discount(u)?)?)))
        .collect::<Result<Vec<_>>>()?;
    solve(-100. / t, 100., price, |s| {
        finite(cash.iter().map(|&(u, c)| c * (-s * u).exp()).sum())
    })
}

#[derive(Debug)]
pub struct Basis {
    pub shift: f64,
    pub cds: f64,
    pub pecs: f64,
    pub z: f64,
    pub asw: f64,
    pub cds_minus_pecs: f64,
    pub cds_minus_z: f64,
    pub cds_minus_asw: f64,
}
/// Single discount/projection curve, spot par asset swap, unit redemption.
pub fn basis(
    r: Steps,
    name: Name,
    flows: Schedule,
    price: f64,
    premiums: Schedule,
    swap: Schedule,
) -> Result<Basis> {
    let t = maturity(flows)?;
    check(positive(price) && maturity(premiums)? == t && maturity(swap)? == t)?;
    let floor = name.validate(r, t)?;
    let shift = solve(floor, 100., price, |s| {
        let (mass, pv) = integrate(r, name.hazard, s, flows, false)?;
        finite(pv + name.recovery * mass)
    })?;
    let cds = name.cds(r, premiums, 0.)?.par();
    let pecs = name.cds(r, premiums, shift)?.par();
    let z = z_spread(r, flows, price)?;
    let mut annuity = 0.;
    for &(u, a) in swap {
        annuity += a * r.discount(u)?;
    }
    let mut rf = 0.;
    for &(u, c) in flows {
        rf += c * r.discount(u)?;
    }
    let asw = finite((rf - price) / annuity)?;
    Ok(Basis {
        shift,
        cds,
        pecs,
        z,
        asw,
        cds_minus_pecs: finite(cds - pecs)?,
        cds_minus_z: finite(cds - z)?,
        cds_minus_asw: finite(cds - asw)?,
    })
}

#[derive(Debug, Clone, Copy)]
pub struct Index {
    pub legs: Legs,
    pub intrinsic: f64,
    pub market: f64,
    pub skew: f64,
    pub fair_upfront: f64,
    pub market_upfront: f64,
    pub factor: f64,
}
/// Market annuities and upfronts are per unit original notional.
pub enum Market {
    Spread(f64),
    SpreadAnnuity { spread: f64, annuity: f64 },
    Upfront { pv: f64, annuity: f64 },
}
/// Weights on original notional. Missing weight represents settled defaults.
pub fn index(
    r: Steps,
    premiums: Schedule,
    names: &[(f64, Name)],
    coupon: f64,
    quote: Market,
) -> Result<Index> {
    let (legs, factor) = aggregate(r, premiums, names, coupon, |_, _| {})?;
    let intrinsic = finite(legs.par())?;
    let (market, market_upfront) = match quote {
        Market::Spread(s) => (s, (s - coupon) * legs.annuity),
        Market::SpreadAnnuity { spread, annuity } => {
            check(positive(annuity))?;
            (spread, (spread - coupon) * annuity)
        }
        Market::Upfront { pv, annuity } => {
            check(positive(annuity))?;
            (coupon + pv / annuity, pv)
        }
    };
    check(market >= 0. && market.is_finite())?;
    Ok(Index {
        legs,
        intrinsic,
        market,
        skew: market - intrinsic,
        fair_upfront: finite(legs.upfront(coupon))?,
        market_upfront: finite(market_upfront)?,
        factor,
    })
}
#[derive(Debug)]
pub struct Roll {
    pub fair_cost: f64,
    pub market_cost: f64,
    pub excess_cost: f64,
    pub intrinsic_change: f64,
    pub market_change: f64,
}
/// Buy new protection, sell old protection at equal original notional.
pub fn roll(old: Index, new: Index) -> Roll {
    let fair_cost = new.fair_upfront - old.fair_upfront;
    let market_cost = new.market_upfront - old.market_upfront;
    Roll {
        fair_cost,
        market_cost,
        excess_cost: market_cost - fair_cost,
        intrinsic_change: new.intrinsic - old.intrinsic,
        market_change: new.market - old.market,
    }
}

#[derive(Clone, Copy)]
pub struct Bucket {
    pub sector: u32,
    pub rating: i32,
    pub seniority: u32,
}
pub struct Comparable {
    pub bucket: Bucket,
    pub maturity: f64,
    pub z: f64,
    pub weight: f64,
}
#[derive(Debug)]
pub struct Mark {
    pub price: f64,
    pub z: f64,
    pub adjustment: f64,
    pub effective_count: f64,
}
/// Transfer peer Z residuals relative to the common fitted spread curve.
pub fn matrix(
    r: Steps,
    spread: &Curve,
    flows: Schedule,
    target: Bucket,
    peers: &[Comparable],
    tenor_scale: f64,
    rating_scale: f64,
) -> Result<Mark> {
    let t = maturity(flows)?;
    check(positive(tenor_scale) && positive(rating_scale))?;
    let (mut sum, mut sq, mut adj) = (0., 0., 0.);
    let mut peak = f64::NEG_INFINITY;
    for p in peers {
        if p.bucket.sector != target.sector || p.bucket.seniority != target.seniority {
            continue;
        }
        check(positive(p.weight) && positive(p.maturity))?;
        let d = (p.maturity - t) / tenor_scale;
        let g = p.bucket.rating.abs_diff(target.rating) as f64 / rating_scale;
        // Online log-sum-exp keeps tiny but relatively important peers.
        check(p.z.is_finite())?;
        let log_w = p.weight.ln() - 0.5 * (d * d + g * g);
        if !log_w.is_finite() {
            continue;
        }
        if log_w > peak {
            let scale = (peak - log_w).exp();
            sum *= scale;
            adj *= scale;
            sq *= scale * scale;
            peak = log_w;
        }
        let w = (log_w - peak).exp();
        sum += w;
        sq += w * w;
        adj += w * (p.z - spread.zero(p.maturity)?);
    }
    if !positive(sum) || !positive(sq) {
        return Err("no usable comparable weight");
    }
    let adjustment = finite(adj / sum)?;
    let z = finite(spread.zero(t)? + adjustment)?;
    let mut price = 0.;
    for &(u, c) in flows {
        price += c * r.discount(u)? * (-z * u).exp();
    }
    Ok(Mark {
        price: finite(price)?,
        z,
        adjustment,
        effective_count: finite(sum * sum / sq)?,
    })
}

/// Piecewise constant intensities calibrated to nested CDS schedules.
/// Each (maturity, running coupon, upfront) targets protection minus
/// coupon times risky annuity. Set upfront to zero for a par spread.
pub fn bootstrap_cds(
    r: Steps,
    recovery: f64,
    premiums: Schedule,
    quotes: &[(f64, f64, f64)],
) -> Result<Vec<(f64, f64)>> {
    maturity(premiums)?;
    check(!quotes.is_empty() && (0.0..1.0).contains(&recovery))?;
    let mut rows = Vec::with_capacity(quotes.len());
    let mut prev = 0.;
    for &(t, c, u) in quotes {
        check(positive(t - prev) && c.is_finite() && c >= 0. && u.is_finite())?;
        let m = premiums.partition_point(|&(end, _)| end <= t);
        check(m > 0 && premiums[m - 1].0 == t)?;
        rows.push((t, 0.));
        let h = solve(0., 100., u, |x| {
            rows.last_mut().unwrap().1 = x;
            let name = Name {
                hazard: Steps::new(&rows)?,
                recovery,
            };
            finite(name.cds(r, &premiums[..m], 0.)?.upfront(c))
        })?;
        rows.last_mut().unwrap().1 = h;
        prev = t;
    }
    Ok(rows)
}

#[derive(Debug)]
pub struct Contribution {
    pub weight: f64,
    pub protection: f64,
    pub annuity: f64,
    pub upfront: f64,
    /// Derivative of index spread with respect to the name's par spread
    /// holding risky annuities constant.
    pub spread_weight: f64,
}

/// Ordered attribution per original notional. The spread weights sum to one.
pub fn contributions(
    r: Steps,
    premiums: Schedule,
    names: &[(f64, Name)],
    coupon: f64,
) -> Result<Vec<Contribution>> {
    let mut out = Vec::with_capacity(names.len());
    let total = aggregate(r, premiums, names, coupon, |w, l| {
        out.push(Contribution {
            weight: w,
            protection: w * l.protection,
            annuity: w * l.annuity,
            upfront: w * l.upfront(coupon),
            spread_weight: 0.,
        });
    })?
    .0;
    for entry in &mut out {
        entry.spread_weight = entry.annuity / total.annuity;
    }
    Ok(out)
}

fn aggregate(
    r: Steps,
    premiums: Schedule,
    names: &[(f64, Name)],
    coupon: f64,
    mut visit: impl FnMut(f64, Legs),
) -> Result<(Legs, f64)> {
    check(coupon >= 0. && coupon.is_finite())?;
    let mut legs = Legs {
        protection: 0.,
        annuity: 0.,
    };
    let mut factor = 0.;
    for &(w, name) in names {
        check(positive(w))?;
        let l = name.cds(r, premiums, 0.)?;
        visit(w, l);
        legs.protection += w * l.protection;
        legs.annuity += w * l.annuity;
        factor += w;
    }
    check(positive(factor) && factor <= 1. + 1e-12 && positive(legs.annuity))?;
    finite(legs.upfront(coupon))?;
    Ok((legs, factor))
}
