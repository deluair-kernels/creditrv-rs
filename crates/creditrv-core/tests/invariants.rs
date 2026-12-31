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

#[test]
fn inference_singletons_and_gcv() {
    let q: Vec<_> = (0..12)
        .map(|i| Quote {
            t: i as f64,
            weight: 1. + (i % 3) as f64,
            rate: 0.04 + (i as f64).cos() * 0.002,
        })
        .collect();
    let edges = [0., 3., 6., 11.];
    let lambda = [0.1, 0.5, 1.];
    let (_, d) = select_gcv(Kind::Zero, &edges, &lambda, &q, &[0.1, 1., 10.]).unwrap();
    assert_eq!(d.rank, 6);
    assert!((2.0..6.).contains(&d.effective_df));
    for scale in [0.1, 1., 10.] {
        let single = Smoother::new(&edges, &lambda.map(|l| l * scale), &q)
            .unwrap()
            .diagnose(Kind::Zero, &q)
            .unwrap();
        assert!(single.gcv.unwrap() >= d.gcv.unwrap());
    }
    let ids: Vec<_> = (0..12).collect();
    for (simple, other, factor) in [
        (Errors::HC0, Errors::Hac(0), 1.),
        (Errors::HC1, Errors::Cluster(&ids, Correction::One), 1.),
        (Errors::HC2, Errors::Cluster(&ids, Correction::Two), 1.),
        (
            Errors::HC3,
            Errors::Cluster(&ids, Correction::Three),
            (11. / 12f64).sqrt(),
        ),
    ] {
        for (x, y) in d
            .standard_errors(simple)
            .unwrap()
            .iter()
            .zip(d.standard_errors(other).unwrap())
        {
            close(x * factor, y);
        }
    }
    let pairs: Vec<_> = ids.iter().map(|i| i / 2).collect();
    for version in [Correction::One, Correction::Two, Correction::Three] {
        assert!(
            d.standard_errors(Errors::Cluster(&pairs, version))
                .unwrap()
                .iter()
                .all(|&v| v > 0.)
        );
    }
    assert!(d.standard_errors(Errors::Hac(12)).is_err());
    assert!(
        d.standard_errors(Errors::Hac(3))
            .unwrap()
            .iter()
            .all(|&v| v > 0.)
    );
    let wild = || {
        d.standard_errors(Errors::Wild {
            draws: 4096,
            seed: 88,
        })
        .unwrap()
    };
    assert_eq!(wild(), wild());
    for (x, y) in wild().iter().zip(d.standard_errors(Errors::HC0).unwrap()) {
        assert!((x / y - 1.).abs() < 0.08);
    }
}

#[test]
fn reduced_rank_and_saturation() {
    let q = [0., 1., 2., 3.].map(|t| Quote {
        t,
        rate: 0.03 * t,
        weight: 1.,
    });
    let smoother = Smoother::new(&[0., 3.], &[0.], &q).unwrap();
    let d = smoother.diagnose(Kind::Zero, &q).unwrap();
    assert_eq!(d.rank, 4);
    assert!(d.gcv.is_none());
    assert!(d.standard_errors(Errors::HC3).is_err());
    let mut changed = q;
    changed[0].weight = 0.1;
    assert!(smoother.curve(Kind::Zero, &changed).is_err());
    let duplicate = [q[1]; 3];
    let op = Smoother::new(&[0., 3.], &[1.], &duplicate).unwrap();
    assert_eq!(op.rank, 3);
    close(
        op.curve(Kind::Zero, &duplicate).unwrap().zero(1.).unwrap(),
        0.03,
    );
}

#[test]
fn discounted_par_and_scores_across_tile_boundary() {
    let m = 67;
    let mut d = vec![0.95; m];
    d.extend(vec![0.90; m]);
    let mut out = vec![0.; 6 * m];
    ParLadder::new(&d, m).unwrap().evaluate(&mut out).unwrap();
    let par = 0.10 / 1.85;
    for i in [0, 63, 64, 66] {
        close(out[m + i], par);
        close(out[3 * m + i], par * 0.95 + (1. + par) * 1.8);
        close(out[5 * m + i], par * 0.95 + (1. + par) * 3.6);
    }
    let mut w = vec![1.; 2 * m];
    w[m..].fill(4.);
    let y = vec![0.; 2 * m];
    ResidualPanel::new(&d, &y, &w, m)
        .unwrap()
        .scores(&mut out[..2 * m])
        .unwrap();
    for i in 0..m {
        close(out[i], 2.);
        close(out[i + m], -0.5);
    }
    assert!(
        ResidualPanel::new(&d, &d, &w, m)
            .unwrap()
            .scores(&mut out[..2 * m])
            .is_err()
    );
    assert!(ParLadder::new(&[f64::INFINITY], 1).is_err());
}

#[test]
fn nested_bootstrap_and_attribution() {
    let r = Steps::new(&[(0.35, -0.01), (2., 0.05)]).unwrap();
    let h = Steps::new(&[(1., 0.012), (2., 0.074)]).unwrap();
    let n = Name {
        hazard: h,
        recovery: 0.4,
    };
    let p = [(0.3, 0.3), (1., 0.7), (1.5, 0.5), (2., 0.5)];
    let s = n.cds(r, &p[..2], 0.).unwrap().par();
    let u = n.cds(r, &p, 0.).unwrap().upfront(0.05);
    let cal = bootstrap_cds(r, 0.4, &p, &[(1., s, 0.), (2., 0.05, u)]).unwrap();
    close(cal[0].1, 0.012);
    close(cal[1].1, 0.074);
    assert!(bootstrap_cds(r, 0.4, &p, &[(0.2, s, 0.)]).is_err());
    assert!(bootstrap_cds(r, 0.4, &p, &[(1., s, 0.), (2., 0., 0.)]).is_err());
    let names = [(0.4, n), (0.5, Name { recovery: 0.2, ..n })];
    let idx = index(r, &p, &names, 0.05, Market::Spread(0.03)).unwrap();
    let attr = contributions(r, &p, &names, 0.05).unwrap();
    close(attr.iter().map(|x| x.spread_weight).sum(), 1.);
    close(attr.iter().map(|x| x.upfront).sum(), idx.fair_upfront);
}

#[test]
fn distant_peers_and_singular_coupon_fit() {
    let r = Steps::new(&[(10., 0.)]).unwrap();
    let bucket = Bucket {
        sector: 0,
        rating: 0,
        seniority: 0,
    };
    let peers = [Comparable {
        bucket,
        maturity: 8.,
        z: 0.04,
        weight: 1e-200,
    }];
    let flows = [(1., 1.)];
    let mark = matrix(r, &flat(0.03), &flows, bucket, &peers, 0.001, 1.).unwrap();
    close(mark.z, 0.04);
    close(mark.effective_count, 1.);
    let bonds = [0.95, 0.96].map(|price| BondQuote {
        flows: &flows,
        price,
        weight: 1.,
    });
    assert!(fit_bonds(Kind::Zero, &[0., 1.], &[1.], &bonds, None).is_err());
}
