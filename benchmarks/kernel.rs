use creditrv_core::Cubic;
use std::{hint::black_box, time::Instant};
fn main() {
    let pieces = (0..16)
        .map(|s| {
            let mut p = [0.; 4];
            for j in 0..=s {
                let x = j as f64;
                p[0] += x * x * x;
                p[1] += 3. * x * x;
                p[2] += 3. * x;
                p[3] += 1.;
            }
            p
        })
        .collect();
    let spline = Cubic::new((0..=16).map(f64::from).collect(), pieces).unwrap();
    let offsets: Vec<_> = (0..8192).map(|i| (i % 512) as f64 / 512.).collect();
    let mut out = vec![0.; 8192];
    for i in 0..11 {
        let start = Instant::now();
        for _ in 0..8192 {
            black_box(&spline)
                .grid(black_box(&offsets), black_box(&mut out))
                .unwrap();
        }
        let elapsed = start.elapsed().as_secs_f64();
        if i >= 2 {
            println!("{elapsed} {:.17}", out.iter().sum::<f64>());
        }
    }
}
