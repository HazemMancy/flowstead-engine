//! Task K3 (D184): bubble points of the pairs of GERG's compounds in `validation/literature/bubble-points`, with the
//! engine's flash at a fixed vapour fraction, beside Peng-Robinson with the shipped k_ij and Lee-Kesler-Plocker. No limit was
//! set. GERG is no better than Peng-Robinson here: 6.5 against 4.5 %. The pairs whose gamma its authors calculated from Eq. 39,
//! without data, can be useless: n-butane + n-nonane 55 % (CoolProp with the same constants: 54.5 %).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, reason = "test file")]

#[path = "../../thermo/tests/gerg_set/mod.rs"]
mod gerg_set;

use fs_flash::{SaturationOptions, flash_t_vf};
use fs_thermo::ThermoModel;
use fs_thermo::gerg::GergEos;
use fs_thermo::lkp::{LkpEos, pair_k};
use gerg_set::{peng_robinson, set};

/// The bubble pressure nearest to the measured one, as an error in %.
fn error(m: &dyn ThermoModel, t: f64, x: &[f64], p: f64) -> Option<f64> {
    let r = flash_t_vf(m, t, 0.0, x, &SaturationOptions::default()).ok()?;
    std::iter::once(&r.primary)
        .chain(&r.others)
        .map(|s| 100.0 * (s.p / p - 1.0))
        .min_by(|a, b| a.abs().total_cmp(&b.abs()))
}

type Point = [f64; 3];

fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let v: Vec<f64> = v.collect();
    v.iter().sum::<f64>() / v.len().max(1) as f64
}

#[test]
fn measured_bubble_points() {
    let mut pairs: Vec<(String, String, Vec<Point>)> = Vec::new();
    for text in [
        include_str!("../../../validation/literature/bubble-points/thermoml-binaries.csv"),
        include_str!("../../../validation/literature/bubble-points/added-pairs.csv"),
    ] {
        for line in text.lines().skip(1) {
            let v: Vec<&str> = line.rsplitn(5, ',').collect();
            let q = [v[3], v[2], v[1]].map(|s| s.parse::<f64>().unwrap());
            let (a, b) = v[4].rsplit_once(',').unwrap();
            if pairs.last().is_none_or(|p| (p.0.as_str(), p.1.as_str()) != (a, b)) {
                pairs.push((a.to_string(), b.to_string(), Vec::new()));
            }
            pairs.last_mut().unwrap().2.push(q);
        }
    }
    // A debug build is 30 times slower: it takes three points of each pair, without a score.
    let thin = cfg!(debug_assertions);
    if thin {
        pairs
            .iter_mut()
            .for_each(|p| p.2 = p.2.iter().step_by(4).copied().collect());
    }
    pairs.retain(|(a, b, _)| GergEos::from_set(&set(&[a, b])).is_ok());
    // Eight threads.
    let rows: Vec<(String, Vec<[Option<f64>; 3]>)> = std::thread::scope(|s| {
        let work: Vec<_> = (0..8)
            .map(|w| {
                let mine: Vec<_> = pairs.iter().enumerate().filter(|(k, _)| k % 8 == w).collect();
                s.spawn(move || {
                    mine.iter()
                        .map(|(k, (a, b, points))| {
                            let names = set(&[a, b]);
                            let g = GergEos::from_set(&names).unwrap();
                            let pr = peng_robinson(&[a, b]);
                            let kij = pair_k(names.get(0).unwrap(), names.get(1).unwrap());
                            let l = kij.and_then(|k| LkpEos::from_set_with(&names, &[(0, 1, k.0)]).ok());
                            let e: Vec<[Option<f64>; 3]> = points
                                .iter()
                                .map(|[t, x, p]| {
                                    let x = [*x, 1.0 - x];
                                    [
                                        error(&g, *t, &x, *p),
                                        error(&pr, *t, &x, *p),
                                        l.as_ref().and_then(|l| error(l, *t, &x, *p)),
                                    ]
                                })
                                .collect();
                            (*k, (format!("{a} + {b}"), e))
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        let mut all: Vec<_> = work.into_iter().flat_map(|w| w.join().unwrap()).collect();
        all.sort_by_key(|r| r.0);
        all.into_iter().map(|r| r.1).collect()
    });
    let show = |e: &[[Option<f64>; 3]]| {
        let column = |k: usize| {
            let v: Vec<f64> = e.iter().filter_map(|r| r[k]).collect();
            format!(
                "{:.2} ({:+.2}; {} unsolved)",
                mean(v.iter().map(|v| v.abs())),
                mean(v.iter().copied()),
                e.len() - v.len()
            )
        };
        [column(0), column(1), column(2)].join(" | ")
    };
    println!("error in P, %: average (bias; unsolved) of GERG | Peng-Robinson | Lee-Kesler-Plocker");
    for (name, e) in &rows {
        println!("{name}: {} points: {}", e.len(), show(e));
    }
    let all: Vec<[Option<f64>; 3]> = rows.iter().flat_map(|r| r.1.clone()).collect();
    let common: Vec<[Option<f64>; 3]> = all.iter().filter(|r| r.iter().all(Option::is_some)).copied().collect();
    println!("{} pairs, all: {} points: {}", rows.len(), all.len(), show(&all));
    println!("solved by all three: {} points: {}", common.len(), show(&common));
    if thin {
        return;
    }
    // These hold the result where it is.
    assert_eq!((rows.len(), all.len()), (37, 437));
    let average = mean(all.iter().filter_map(|r| r[0]).map(f64::abs));
    assert!((average - 6.52).abs() < 0.01, "{average}");
    assert!(all.iter().filter(|r| r[0].is_none()).count() == 8);
}
