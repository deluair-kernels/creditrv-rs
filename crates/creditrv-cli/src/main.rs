use creditrv_core::*;
use serde::Deserialize;
use std::fs::File;
use std::io::{self, Read};

type Any<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn reader(path: &str) -> Any<Box<dyn Read>> {
    let input: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    if path.ends_with(".gz") {
        Ok(Box::new(flate2::read::MultiGzDecoder::new(input)))
    } else {
        Ok(input)
    }
}
fn numbers(s: &str) -> Any<Vec<f64>> {
    Ok(s.split(',')
        .map(|v| v.trim().parse())
        .collect::<std::result::Result<_, _>>()?)
}
fn field(s: &str) -> Any<Option<f64>> {
    match s.trim().to_ascii_lowercase().as_str() {
        "" | "na" | "nan" | "n/a" | "null" | "." => Ok(None),
        x => {
            let v: f64 = x.parse()?;
            if !v.is_finite() {
                return Err("nonfinite input".into());
            }
            Ok(Some(v))
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Row {
    time: Option<f64>,
    rate: Option<f64>,
    weight: Option<f64>,
}

fn quotes(path: &str) -> Any<Vec<Quote>> {
    let mut out = Vec::new();
    let mut skipped = 0;
    let mut push = |r: Row| match r {
        Row {
            time: Some(t),
            rate: Some(rate),
            weight: Some(weight),
        } => out.push(Quote { t, rate, weight }),
        _ => skipped += 1,
    };
    if path.trim_end_matches(".gz").ends_with(".json") {
        let rows: Vec<Row> = serde_json::from_reader(reader(path)?)?;
        for r in rows {
            push(r);
        }
    } else {
        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .trim(csv::Trim::All)
            .from_reader(reader(path)?);
        for (i, row) in csv.records().enumerate() {
            let rec = row?;
            if i == 0 && rec.iter().eq(["time", "rate", "weight"]) {
                continue;
            }
            if rec.len() != 3 {
                return Err("expected time,rate,weight".into());
            }
            push(Row {
                time: field(&rec[0])?,
                rate: field(&rec[1])?,
                weight: field(&rec[2])?,
            });
        }
    }
    if skipped > 0 {
        eprintln!("skipped {skipped} incomplete quotes");
    }
    Ok(out)
}

fn fit_file(args: &[String]) -> Any<()> {
    let kind = match args[1].as_str() {
        "zero" => Kind::Zero,
        "forward" => Kind::Forward,
        _ => return Err("expected zero or forward".into()),
    };
    let b = numbers(&args[2])?;
    let l = numbers(&args[3])?;
    let rows = quotes(args.get(4).map_or("-", String::as_str))?;
    if args[0] == "diagnose" {
        let d = Smoother::new(&b, &l, &rows)?.diagnose(kind, &rows)?;
        eprintln!(
            "rank={}/{} condition={} df={} rss={} gcv={:?}",
            d.rank,
            b.len() + 2,
            d.condition,
            d.effective_df,
            d.weighted_rss,
            d.gcv
        );
        let se = d.standard_errors(Errors::HC0)?;
        println!("time,zero,forward,residual,leverage,hc0");
        for (i, q) in rows.iter().enumerate() {
            println!(
                "{},{},{},{},{},{}",
                q.t,
                d.curve.zero(q.t)?,
                d.curve.forward(q.t)?,
                d.residuals[i],
                d.leverage[i],
                se[i]
            );
        }
    } else {
        let curve = fit(kind, &b, &l, &rows)?;
        println!("time,zero,forward,discount");
        for q in rows {
            println!(
                "{},{},{},{}",
                q.t,
                curve.zero(q.t)?,
                curve.forward(q.t)?,
                curve.discount(q.t)?
            );
        }
    }
    Ok(())
}

fn history(path: &str) -> Any<()> {
    let mut csv = csv::ReaderBuilder::new()
        .trim(csv::Trim::All)
        .from_reader(reader(path)?);
    let header = csv.headers()?;
    let column = |s: &str| {
        header
            .iter()
            .position(|h| h == s)
            .ok_or_else(|| format!("missing column {s}"))
    };
    let date = column("Date")?;
    let cols = (1..=30)
        .map(|n| column(&format!("SVENY{n:02}")))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let mut grid: Vec<_> = (1..=30)
        .map(|t| Quote {
            t: t as f64,
            weight: 1.,
            rate: 0.,
        })
        .collect();
    let op = Smoother::new(
        &[0., 2., 5., 10., 20., 30.],
        &[0.01, 0.05, 0.2, 1., 2.],
        &grid,
    )?;
    let mut out = csv::Writer::from_writer(io::stdout().lock());
    out.write_record(["date", "tenor", "zero", "fitted", "discount", "score"])?;
    let (mut used, mut skipped) = (0, 0);
    for record in csv.records() {
        let row = record?;
        let mut complete = !row[date].is_empty();
        for (q, &col) in grid.iter_mut().zip(&cols) {
            if let Some(x) = field(&row[col])? {
                q.rate = x / 100.;
            } else {
                complete = false;
            }
        }
        if !complete {
            skipped += 1;
            continue;
        }
        let curve = op.curve(Kind::Zero, &grid)?;
        let scores = rich_cheap(&curve, &grid)?;
        for (q, z) in grid.iter().zip(scores) {
            out.serialize((
                &row[date],
                q.t,
                q.rate,
                curve.zero(q.t)?,
                curve.discount(q.t)?,
                z,
            ))?;
        }
        used += 1;
    }
    out.flush()?;
    eprintln!("{used} complete curves, {skipped} skipped");
    if used == 0 {
        return Err("no complete curve".into());
    }
    Ok(())
}

fn print_basis(b: Basis) {
    println!("cds,pecs,z,asw,shift,cds_minus_pecs,cds_minus_z,cds_minus_asw");
    println!(
        "{},{},{},{},{},{},{},{}",
        b.cds, b.pecs, b.z, b.asw, b.shift, b.cds_minus_pecs, b.cds_minus_z, b.cds_minus_asw
    );
}

type Pairs = Vec<(f64, f64)>;
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Credit {
    Survival(Pairs),
    Cds(Vec<(f64, f64, f64)>),
}
impl Credit {
    fn calibrate(&self, r: Steps, recovery: f64, p: &Pairs) -> Result<Pairs> {
        match self {
            Self::Survival(q) => hazards(q),
            Self::Cds(c) => bootstrap_cds(r, recovery, p, c),
        }
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Constituent {
    weight: f64,
    recovery: f64,
    credit: Credit,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Series {
    premiums: Pairs,
    names: Vec<Constituent>,
    coupon: f64,
    market: f64,
    annuity: Option<f64>,
}
impl Series {
    fn price(&self, r: Steps) -> Result<Index> {
        let curves = self
            .names
            .iter()
            .map(|n| n.credit.calibrate(r, n.recovery, &self.premiums))
            .collect::<Result<Vec<_>>>()?;
        let names = self
            .names
            .iter()
            .zip(&curves)
            .map(|(n, h)| {
                Ok((
                    n.weight,
                    Name {
                        recovery: n.recovery,
                        hazard: Steps::new(h)?,
                    },
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let market = match self.annuity {
            Some(annuity) => Market::SpreadAnnuity {
                spread: self.market,
                annuity,
            },
            None => Market::Spread(self.market),
        };
        index(r, &self.premiums, &names, self.coupon, market)
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields, tag = "type", rename_all = "snake_case")]
enum Trade {
    Bond {
        forwards: Pairs,
        credit: Credit,
        recovery: f64,
        flows: Pairs,
        price: f64,
        premiums: Pairs,
        swap: Pairs,
    },
    Roll {
        forwards: Pairs,
        old: Series,
        new: Series,
    },
}
fn trade(path: &str) -> Any<()> {
    match serde_json::from_reader(reader(path)?)? {
        Trade::Bond {
            forwards,
            credit,
            recovery,
            flows,
            price,
            premiums,
            swap,
        } => {
            let r = Steps::new(&forwards)?;
            let h = credit.calibrate(r, recovery, &premiums)?;
            print_basis(basis(
                r,
                Name {
                    hazard: Steps::new(&h)?,
                    recovery,
                },
                &flows,
                price,
                &premiums,
                &swap,
            )?);
        }
        Trade::Roll { forwards, old, new } => {
            let r = Steps::new(&forwards)?;
            let (a, b) = (old.price(r)?, new.price(r)?);
            let diff = roll(a, b);
            println!(
                "old_factor,new_factor,old_intrinsic,new_intrinsic,old_skew,new_skew,fair_cost,market_cost,excess_cost"
            );
            println!(
                "{},{},{},{},{},{},{},{},{}",
                a.factor,
                b.factor,
                a.intrinsic,
                b.intrinsic,
                a.skew,
                b.skew,
                diff.fair_cost,
                diff.market_cost,
                diff.excess_cost
            );
        }
    }
    Ok(())
}
fn flat_basis(args: &[String]) -> Any<()> {
    let num = |i: usize| args[i].parse::<f64>();
    let years = num(1)?;
    if !(0.25..=100.).contains(&years) || (years * 4.).fract() != 0. {
        return Err("use whole quarters up to 100 years".into());
    }
    let coupon = num(2)?;
    if coupon < 0. {
        return Err("negative coupon".into());
    }
    let premiums: Vec<_> = (1..=(years * 4.) as usize)
        .map(|i| (i as f64 / 4., 0.25))
        .collect();
    let flows: Pairs = if coupon == 0. {
        vec![(years, 1.)]
    } else {
        premiums
            .iter()
            .map(|&(t, a)| (t, a * coupon + if t == years { 1. } else { 0. }))
            .collect()
    };
    let r = [(years, num(4)?)];
    let h = [(years, num(5)?)];
    let name = Name {
        hazard: Steps::new(&h)?,
        recovery: num(3)?,
    };
    print_basis(basis(
        Steps::new(&r)?,
        name,
        &flows,
        num(6)?,
        &premiums,
        &premiums,
    )?);
    Ok(())
}

fn run() -> Any<()> {
    const USAGE: &str = concat!(
        "usage: creditrv basis years coupon recovery forward hazard dirty_price",
        " | creditrv fit|diagnose zero|forward breaks_csv penalties_csv [path]",
        " | creditrv history gsw.csv.gz | creditrv trade file.json"
    );
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("history") if args.len() == 2 => history(&args[1]),
        Some("trade") if args.len() == 2 => trade(&args[1]),
        Some("fit" | "diagnose") if (4..=5).contains(&args.len()) => fit_file(&args),
        Some("basis") if args.len() == 7 => flat_basis(&args),
        _ => Err(USAGE.into()),
    }
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
