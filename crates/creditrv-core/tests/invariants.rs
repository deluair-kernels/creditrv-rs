use creditrv_core::*;
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 2e-10, "{x} != {y}");
}
fn flat(r: f64) -> Curve {
    Curve {
        kind: Kind::Zero,
        spline: Cubic::new(vec![0., 10.], vec![[r, 0., 0., 0.]]).unwrap(),
    }
}

#[test]
fn linear_null_space_and_transform() {
    let q = [0., 0.1, 1., 1.2, 3., 5.].map(|t| Quote {
        t,
        rate: 0.02 + 0.003 * t,
        weight: 1. + t,
    });
    for kind in [Kind::Forward, Kind::Zero] {
        let c = fit(kind, &[0., 0.2, 1., 5.], &[0.1, 1., 10.], &q).unwrap();
        for i in 0..=50 {
            let t = i as f64 / 10.;
            close(c.spline.at(t).unwrap(), 0.02 + 0.003 * t);
            close(c.spline.derivative(t).unwrap(), 0.003);
            close(c.spline.integrated(t).unwrap(), t * (0.02 + 0.0015 * t));
        }
        assert!(c.zero(5.01).is_err());
    }
    assert!(fit(Kind::Zero, &[0., 5.], &[0.], &q[..2]).is_err());
}
#[test]
fn coupon_fit_recovers_linear_spread() {
    let base = flat(0.01);
    let cash: Vec<Vec<_>> = (1..=10)
        .map(|n| {
            (1..=n)
                .map(|i| (i as f64, if i == n { 1.04 } else { 0.04 }))
                .collect()
        })
        .collect();
    for kind in [Kind::Zero, Kind::Forward] {
        let slope = match kind {
            Kind::Zero => 0.002,
            Kind::Forward => 0.001,
        };
        let quotes: Vec<_> = cash
            .iter()
            .map(|flows| BondQuote {
                flows,
                price: flows
                    .iter()
                    .map(|&(t, c)| c * (-t * (0.03 + slope * t)).exp())
                    .sum(),
                weight: 1.,
            })
            .collect();
        let curve = fit_bonds(
            kind,
            &[0., 2., 5., 10.],
            &[0.1, 0.2, 1.],
            &quotes,
            Some(&base),
        )
        .unwrap();
        close(curve.zero(7.5).unwrap(), 0.02 + slope * 7.5);
    }
}
#[test]
fn residuals_and_comparables() {
    let c = flat(0.02);
    let q = [-1., 1.].map(|x| Quote {
        t: 1.,
        rate: 0.02 + x * 0.01,
        weight: 1.,
    });
    let scores = rich_cheap(&c, &q).unwrap();
    close(scores[0], -1.);
    close(scores[1], 1.);
    let bucket = Bucket {
        sector: 1,
        rating: 2,
        seniority: 3,
    };
    let peers = [1, 1, 2].map(|sector| Comparable {
        bucket: Bucket { sector, ..bucket },
        maturity: 2.,
        z: 0.03 * sector as f64,
        weight: 1.,
    });
    let r = Steps::new(&[(2., 0.01)]).unwrap();
    let mark = matrix(r, &c, &[(2., 1.)], bucket, &peers, 1., 1.).unwrap();
    close(mark.price, (-0.08_f64).exp());
    close(mark.effective_count, 2.);
    assert!(matrix(r, &c, &[(2., 1.)], bucket, &peers[2..], 1., 1.).is_err());
}
#[test]
fn piecewise_defaults_and_basis() {
    let r = Steps::new(&[(0.3, 0.01), (1., 0.02)]).unwrap();
    let n = Name {
        hazard: Steps::new(&[(0.6, 0.03), (1., 0.01)]).unwrap(),
        recovery: 0.4,
    };
    let p = [(0.5, 0.5), (1., 0.5)];
    let flows = [(0.5, 0.02), (1., 1.02)];
    let price = n.bond(r, &flows, -0.005).unwrap();
    let b = basis(r, n, &flows, price, &p, &p).unwrap();
    close(b.shift, -0.005);
    close(b.cds_minus_pecs, b.cds_minus_asw + b.asw - b.pecs);
    close(b.cds_minus_z, b.cds - b.z);
    assert!(basis(r, n, &flows, 2., &p, &p).is_err());
    assert!(n.cds(r, &p, -0.011).is_err());
    assert!(n.cds(r, &[(2., 2.)], 0.).is_err());
}
#[test]
fn analytic_accrual_and_index_roll() {
    let r = Steps::new(&[(1., 0.)]).unwrap();
    let name = Name {
        hazard: Steps::new(&[(1., 0.02)]).unwrap(),
        recovery: 0.4,
    };
    let other = Name {
        hazard: Steps::new(&[(1., 0.05)]).unwrap(),
        recovery: 0.2,
    };
    let p = [(1., 1.)];
    let a = name.cds(r, &p, 0.).unwrap();
    close(a.par(), 0.012);
    close(a.annuity, -(-0.02_f64).exp_m1() / 0.02);
    let old = index(r, &p, &[(0.8, name)], 0.01, Market::Spread(0.012)).unwrap();
    let new = index(
        r,
        &p,
        &[(0.5, name), (0.5, other)],
        0.01,
        Market::Spread(0.03),
    )
    .unwrap();
    let b = other.cds(r, &p, 0.).unwrap();
    close(
        new.intrinsic,
        (a.protection + b.protection) / (a.annuity + b.annuity),
    );
    close(old.factor, 0.8);
    close(roll(old, new).excess_cost, new.skew * new.legs.annuity);
    assert!(index(r, &p, &[(1.1, name)], 0.01, Market::Spread(0.01)).is_err());
}
#[test]
fn cancellation_limit_and_bad_grid() {
    let r = Steps::new(&[(1., -0.01)]).unwrap();
    let name = Name {
        hazard: Steps::new(&[(1., 0.01)]).unwrap(),
        recovery: 0.,
    };
    let a = name.cds(r, &[(1., 1.)], 0.).unwrap();
    close(a.annuity, 1.005);
    close(a.protection, 0.01);
    assert!(flat(0.).spline.grid(&[f64::NAN], &mut [0.]).is_err());
}
#[test]
fn survival_and_market_upfront_roundtrip() {
    let h = hazards(&[(1., (-0.02_f64).exp()), (2., (-0.06_f64).exp())]).unwrap();
    close(h[0].1, 0.02);
    close(h[1].1, 0.04);
    assert!(hazards(&[(1., 0.9), (2., 0.91)]).is_err());
    let n = Name {
        hazard: Steps::new(&h).unwrap(),
        recovery: 0.4,
    };
    let r = Steps::new(&[(2., 0.01)]).unwrap();
    let p = [(1., 1.), (2., 1.)];
    let a = index(
        r,
        &p,
        &[(1., n)],
        0.01,
        Market::SpreadAnnuity {
            spread: 0.02,
            annuity: 1.9,
        },
    )
    .unwrap();
    let b = index(
        r,
        &p,
        &[(1., n)],
        0.01,
        Market::Upfront {
            pv: 0.019,
            annuity: 1.9,
        },
    )
    .unwrap();
    close(a.market, b.market);
    close(roll(a, b).market_cost, 0.);
}
