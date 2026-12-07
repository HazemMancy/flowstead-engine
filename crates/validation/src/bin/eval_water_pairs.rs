//! `eval-water-pairs POINTS PARAMS OUT`: the engine's value of every water-pair point (D130) for every k_ij(T) row
//! of PARAMS (`id,pair,k0,k1,k2`) whose pair matches. Writes `id,point,model` (empty model where the engine has no
//! answer). POINTS: `pair,kind,T_K,P_Pa,x_w` (from `make_fit_points.py`). Used by `fit_water_pairs.py`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use fs_validation::water_pairs::{Point, eos, model};
use std::fmt::Write as _;
use std::process::ExitCode;

fn rows(path: &str) -> Result<Vec<Vec<String>>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    Ok(text
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').map(|s| s.trim().to_string()).collect())
        .collect())
}

fn num(s: &str) -> Result<f64, String> {
    s.parse::<f64>().map_err(|e| format!("'{s}': {e}"))
}

fn run(args: &[String]) -> Result<(), String> {
    let [_, points, params, out] = args else {
        return Err("usage: eval-water-pairs POINTS PARAMS OUT".into());
    };
    let pts: Vec<Point> = rows(points)?
        .iter()
        .map(|f| {
            Ok(Point {
                pair: f[0].clone(),
                kind: f[1].clone(),
                t: num(&f[2])?,
                p: num(&f[3])?,
                x_w: num(&f[4])?,
            })
        })
        .collect::<Result<_, String>>()?;
    let pars: Vec<(String, String, [f64; 3])> = rows(params)?
        .iter()
        .map(|f| Ok((f[0].clone(), f[1].clone(), [num(&f[2])?, num(&f[3])?, num(&f[4])?])))
        .collect::<Result<_, String>>()?;
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let chunk = pars.len().div_ceil(threads).max(1);
    let parts: Vec<Result<String, String>> = std::thread::scope(|s| {
        let handles: Vec<_> = pars
            .chunks(chunk)
            .map(|c| {
                let pts = &pts;
                s.spawn(move || {
                    let mut o = String::new();
                    for (id, pair, k) in c {
                        let e = eos(pair, *k)?;
                        for (n, pt) in pts.iter().enumerate().filter(|(_, p)| &p.pair == pair) {
                            match model(&e, pt) {
                                Some(v) => writeln!(o, "{id},{n},{v:.12e}"),
                                None => writeln!(o, "{id},{n},"),
                            }
                            .map_err(|e| e.to_string())?;
                        }
                    }
                    Ok(o)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_else(|_| Err("thread panicked".into())))
            .collect()
    });
    let mut text = String::from("id,point,model\n");
    for p in parts {
        text.push_str(&p?);
    }
    std::fs::write(out, text).map_err(|e| format!("{out}: {e}"))
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
