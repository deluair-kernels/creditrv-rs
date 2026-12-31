use creditrv_core::*;
use std::io::{self, Read};

fn run() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let num = |i: usize| -> std::result::Result<f64, Box<dyn std::error::Error>> {
        Ok(args.get(i).ok_or("missing argument")?.parse()?)
    };
    match args.first().map(String::as_str){
        Some("basis") if args.len()==7=>{
            let years=num(1)?;
            if !(0.25..=100.).contains(&years)||(years*4.).fract()!=0.{return Err("use whole quarters up to 100 years".into())}
            let coupon=num(2)?;
            let premiums:Vec<_>=(1..=(years*4.) as usize).map(|i|(i as f64/4.,0.25)).collect();
            let flows:Vec<_>=premiums.iter().map(|&(t,a)|(t,a*coupon+if t==years{1.}else{0.})).collect();
            let b=basis(Steps::new(&[(years,num(4)?)])?,Name{hazard:Steps::new(&[(years,num(5)?)])?,recovery:num(3)?},&flows,num(6)?,&premiums,&premiums)?;
            println!("cds,pecs,z,asw,shift,cds_minus_pecs,cds_minus_z,cds_minus_asw");
            println!("{},{},{},{},{},{},{},{}",b.cds,b.pecs,b.z,b.asw,b.shift,b.cds_minus_pecs,b.cds_minus_z,b.cds_minus_asw);
        }
        Some("fit") if args.len()==4=>{
            let kind=match args[1].as_str(){"zero"=>Kind::Zero,"forward"=>Kind::Forward,_=>return Err("expected zero or forward".into())};
            let parse=|s:&str|s.split(',').map(|v|v.trim().parse::<f64>()).collect::<std::result::Result<Vec<_>,_>>();
            let breaks=parse(&args[2])?;
            let mut input=String::new();io::stdin().read_to_string(&mut input)?;
            let mut quotes=vec![];
            for line in input.lines(){
                let row=parse(line)?;
                let &[t,rate,weight]=row.as_slice() else{return Err("expected time,rate,weight".into())};
                quotes.push(Quote{t,rate,weight});
            }
            let curve=fit(kind,&breaks,&parse(&args[3])?,&quotes)?;
            println!("time,zero,forward,discount");
            for q in quotes{println!("{},{},{},{}",q.t,curve.zero(q.t)?,curve.forward(q.t)?,curve.discount(q.t)?);}
        }
        _=>return Err("usage: creditrv basis years coupon recovery forward hazard dirty_price | creditrv fit zero|forward breaks_csv penalties_csv < quotes.csv".into())
    }
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
