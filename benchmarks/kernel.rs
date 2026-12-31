use creditrv_core::{ParLadder, ResidualPanel};
use std::{
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let scores = std::env::args().nth(1).as_deref() == Some("scores");
    let bytes = std::fs::read(if scores {
        "target/quotes.bin"
    } else {
        "target/discounts.bin"
    })
    .unwrap();
    let data: Vec<f64> = bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|x| f64::from_le_bytes(*x))
        .collect();
    let workers = 4;
    let size = data.len() / workers;
    let width = if scores { size / 3 } else { 3 * size };
    assert_eq!(data.len() % workers, 0);
    assert_eq!(width % 30, 0);
    let mut out = vec![0.; width * workers];
    let mut panels = vec![];
    let mut ladders = vec![];
    for part in data.chunks_exact(size) {
        if scores {
            let (x, rest) = part.split_at(width);
            let (y, w) = rest.split_at(width);
            panels.push(ResidualPanel::new(x, y, w, width / 30).unwrap());
        } else {
            ladders.push(ParLadder::new(part, size / 30).unwrap());
        }
    }
    for run in 0..11 {
        let start = Instant::now();
        std::thread::scope(|scope| {
            for (i, y) in out.chunks_exact_mut(width).enumerate() {
                if scores {
                    let panel = &panels[i];
                    scope.spawn(move || {
                        for _ in 0..256 {
                            panel.scores(black_box(y)).unwrap();
                        }
                    });
                } else {
                    let ladder = &ladders[i];
                    scope.spawn(move || {
                        for _ in 0..256 {
                            ladder.evaluate(black_box(y)).unwrap();
                        }
                    });
                }
            }
        });
        let elapsed = start.elapsed().as_secs_f64();
        if run >= 2 {
            println!("{elapsed}");
        }
    }
    let mut file = BufWriter::new(std::fs::File::create("target/rust.bin").unwrap());
    for x in out {
        file.write_all(&x.to_le_bytes()).unwrap();
    }
    file.flush().unwrap();
}
