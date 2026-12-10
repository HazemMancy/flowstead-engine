//! Plus-fraction characterisation of a compositional analysis: the Pedersen split, equal-weight lumping and the
//! mixing of characterised fluids (task M5A-3, DECISIONS D150, D152).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source: Pedersen, K.S., Christensen, P.L., Shaikh, J.A., Phase Behavior of Petroleum Reservoir Fluids, 3rd ed.,
//! CRC Press, 2024 ([PCS24]; the owner's copy, read from the page images; never committed):
//!
//! ```text
//! C_N  = A + B ln z_N                                   Eq. 5.10, p. 130   (N = C+ .. C_max)
//! z+   = sum z_N,   M+ = sum z_N M_N / sum z_N          Eqs. 5.11, 5.12, p. 132
//! rho_N = C + D ln C_N                                  Eq. 5.20, p. 133
//! rho+ = sum z_N M_N / sum (z_N M_N / rho_N)            Eq. 5.21, p. 134   (C, D also through the density of the
//!                                                                          last SCN before the plus fraction;
//!                                                                          a C7+ alone: C6 at 0.86 rho+, p. 135)
//! M_N  = 14 C_N - 4                                     Eq. 5.22, p. 134
//! Tc_k = sum z_i M_i Tc_i / sum z_i M_i  (Pc, omega alike)   Eqs. 5.29-5.31, p. 141 (equal-weight groups, p. 138)
//! Tc_i^mix = sum Frac_j z_i^j Tc_i^j / sum Frac_j z_i^j (Pc, omega alike)   Eqs. 5.41-5.43, p. 145
//! ```
//!
//! The book's worked tables (5.8, p. 139-140; 5.9, p. 141; 5.12, p. 145) take M_N from its Table 2.3 (p. 27,
//! Katz and Firoozabadi 1978) up to C45 and from Eq. 5.22 above; both rules are offered ([`ScnMolarMass`]).
//! Units: molar mass kg/kmol (numerically g/mol), density kg/m3 at 15 C and atmospheric pressure. Mole amounts are
//! on whatever basis the caller gives (fractions or percent), kept as given.

use fs_numerics::{RootTol, brent, math, sum};

/// [PCS24] Table 2.3 (p. 27), transcribed from the page image (`data/petroleum/`).
const TABLE_2_3: &str = include_str!("../../../data/petroleum/pcs24-table-2.3-katz-firoozabadi.csv");
/// [PCS24] Table 5.6 (p. 135), transcribed from the page image (`data/petroleum/`).
const TABLE_5_6: &str = include_str!("../../../data/petroleum/pcs24-table-5.6-generalized-densities.csv");

/// Default heaviest carbon number of the split ([PCS24] p. 132: "C80 is a reasonable choice").
pub const C_MAX_DEFAULT: u32 = 80;
/// Largest C_max accepted ([PCS24] p. 132: components as heavy as C200 for heavy oils).
pub const C_MAX_LIMIT: u32 = 200;
/// C6 density as a fraction of rho(C7+) when no SCN density is measured ([PCS24] p. 135).
pub const C6_DENSITY_RATIO: f64 = 0.86;

/// How the molar mass of a split SCN is assigned.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ScnMolarMass {
    /// [PCS24] Table 2.3 up to C45, Eq. 5.22 above: what the book's Tables 5.8, 5.9 and 5.12 use.
    #[default]
    Table23ThenEq522,
    /// Eq. 5.22 for every carbon number.
    Eq522,
}

impl ScnMolarMass {
    pub fn method_id(self) -> &'static str {
        match self {
            Self::Table23ThenEq522 => "pcs24-table-2.3-then-eq-5.22",
            Self::Eq522 => "pcs24-eq-5.22",
        }
    }
}

/// [PCS24] Table 5.6 columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeneralizedDensity {
    Paraffinic,
    AromaticNaphthenic,
}

/// One measured single-carbon-number fraction before the plus fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScnSpec {
    pub carbon_number: u32,
    pub amount: f64,
    /// kg/kmol.
    pub molar_mass: f64,
    /// kg/m3 at 15 C; `None` takes [PCS24] Table 5.6 when the request names a column, else it is refused.
    pub rho15: Option<f64>,
}

/// The plus fraction C(n)+.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlusSpec {
    pub carbon_number: u32,
    pub amount: f64,
    pub molar_mass: f64,
    pub rho15: f64,
}

/// The split request.
#[derive(Debug, Clone, PartialEq)]
pub struct SplitSpec {
    /// Contiguous, rising, ending at C(n-1); may be empty only for a C7+ fraction.
    pub scns: Vec<ScnSpec>,
    pub plus: PlusSpec,
    pub c_max: u32,
    pub molar_mass: ScnMolarMass,
    pub generalized_density: Option<GeneralizedDensity>,
}

/// Where an SCN's numbers come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScnOrigin {
    Measured,
    /// Density from [PCS24] Table 5.6 (molar mass measured).
    GeneralizedDensity,
    /// From the plus fraction by Eqs. 5.10-5.12, 5.20-5.22.
    Split,
}

/// One SCN after the split.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScnFraction {
    pub carbon_number: u32,
    pub amount: f64,
    pub molar_mass: f64,
    pub rho15: f64,
    pub origin: ScnOrigin,
}

/// The split and the constants that produced it.
#[derive(Debug, Clone, PartialEq)]
pub struct PlusSplit {
    /// Measured SCNs, then C(n) to C_max.
    pub fractions: Vec<ScnFraction>,
    /// Eq. 5.10 with z on the caller's basis: C_N = A + B ln z_N.
    pub a: f64,
    pub b: f64,
    /// Eq. 5.20: rho_N = C + D ln C_N (kg/m3).
    pub c: f64,
    pub d: f64,
    /// (carbon number, density kg/m3) the density line passes through.
    pub density_anchor: (u32, f64),
}

/// Why a split, lump or mix was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum PlusFractionError {
    Invalid {
        what: String,
        value: f64,
    },
    /// The SCN list is not contiguous up to C(n-1), or does not start at C7 or above.
    ScnSequence {
        detail: String,
    },
    /// No density for an SCN and no Table 5.6 column chosen, or a carbon number outside Table 5.6.
    NoDensity {
        carbon_number: u32,
    },
    /// No density anchor: the plus fraction is not C7+ and no SCN precedes it.
    NoDensityAnchor {
        plus: u32,
    },
    /// M+ is not between M(C+) and the uniform mean of C+ to C_max: no falling distribution of Eq. 5.10 fits.
    MolarMassOutOfReach {
        molar_mass: f64,
        low: f64,
        high: f64,
    },
    /// rho+ cannot be reached with positive densities up to C_max.
    DensityOutOfReach {
        rho15: f64,
    },
    /// A data table did not parse (a build defect; tested).
    Table {
        which: &'static str,
    },
    /// A root solve failed (should not happen inside the checked bracket).
    Solve {
        what: &'static str,
        detail: String,
    },
    /// Lumping or mixing needs single-SCN fractions; the named entry is already a lump.
    NotSingleScn {
        first: u32,
        last: u32,
    },
}

impl core::fmt::Display for PlusFractionError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Invalid { what, value } => write!(f, "invalid {what}: {value}"),
            Self::ScnSequence { detail } => write!(f, "single carbon number fractions: {detail}"),
            Self::NoDensity { carbon_number } => write!(
                f,
                "no density for C{carbon_number}: give it, or name a Pedersen et al. 2024 Table 5.6 column (C6 to C29)"
            ),
            Self::NoDensityAnchor { plus } => write!(
                f,
                "the density of C{plus}+ cannot be split: Eq. 5.20 needs the density of C{} or a C7+ plus fraction",
                plus.saturating_sub(1)
            ),
            Self::MolarMassOutOfReach { molar_mass, low, high } => write!(
                f,
                "plus-fraction molar mass {molar_mass} is outside ({low:.3}, {high:.3}) reachable by Eq. 5.10 up to \
                 C_max; raise C_max (up to 200) or check the analysis"
            ),
            Self::DensityOutOfReach { rho15 } => {
                write!(
                    f,
                    "plus-fraction density {rho15} kg/m3 cannot be met by Eq. 5.20 with positive densities"
                )
            }
            Self::Table { which } => write!(f, "data table {which} did not parse"),
            Self::Solve { what, detail } => write!(f, "{what}: {detail}"),
            Self::NotSingleScn { first, last } => {
                write!(
                    f,
                    "C{first}-C{last} is a lump; lumping and mixing take single carbon number fractions"
                )
            }
        }
    }
}

impl std::error::Error for PlusFractionError {}

fn table_column(text: &'static str, col: usize, which: &'static str) -> Result<Vec<(u32, f64)>, PlusFractionError> {
    let bad = || PlusFractionError::Table { which };
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let n: u32 = f.first().and_then(|s| s.trim().parse().ok()).ok_or_else(bad)?;
        let v: f64 = f.get(col).and_then(|s| s.trim().parse().ok()).ok_or_else(bad)?;
        out.push((n, v));
    }
    Ok(out)
}

/// [PCS24] Table 2.3 molar masses, C6 to C45, kg/kmol.
pub fn table_2_3_molar_mass() -> Result<Vec<(u32, f64)>, PlusFractionError> {
    table_column(TABLE_2_3, 5, "PCS24 Table 2.3")
}

/// [PCS24] Table 5.6 densities, C6 to C29, kg/m3.
pub fn table_5_6_density(which: GeneralizedDensity) -> Result<Vec<(u32, f64)>, PlusFractionError> {
    let col = match which {
        GeneralizedDensity::Paraffinic => 1,
        GeneralizedDensity::AromaticNaphthenic => 2,
    };
    Ok(table_column(TABLE_5_6, col, "PCS24 Table 5.6")?
        .into_iter()
        .map(|(n, g)| (n, g * 1000.0))
        .collect())
}

/// The molar mass of SCN `n` by the rule (kg/kmol).
pub fn scn_molar_mass(rule: ScnMolarMass, n: u32, table: &[(u32, f64)]) -> f64 {
    let eq = 14.0 * f64::from(n) - 4.0;
    match rule {
        ScnMolarMass::Eq522 => eq,
        ScnMolarMass::Table23ThenEq522 => table.iter().find(|(c, _)| *c == n).map_or(eq, |(_, m)| *m),
    }
}

fn positive(what: &str, v: f64) -> Result<(), PlusFractionError> {
    if v.is_finite() && v > 0.0 {
        Ok(())
    } else {
        Err(PlusFractionError::Invalid {
            what: what.to_owned(),
            value: v,
        })
    }
}

fn solve_err<E: core::fmt::Display>(what: &'static str) -> impl Fn(fs_numerics::RootError<E>) -> PlusFractionError {
    move |e| PlusFractionError::Solve {
        what,
        detail: e.to_string(),
    }
}

/// Split the plus fraction ([PCS24] section 5.1.3).
pub fn split_plus_fraction(spec: &SplitSpec) -> Result<PlusSplit, PlusFractionError> {
    let p = spec.plus;
    let n = p.carbon_number;
    if !(7..C_MAX_LIMIT).contains(&n) {
        return Err(PlusFractionError::Invalid {
            what: "plus-fraction carbon number (7 or more)".into(),
            value: f64::from(n),
        });
    }
    if spec.c_max <= n || spec.c_max > C_MAX_LIMIT {
        return Err(PlusFractionError::Invalid {
            what: format!("C_max (above C{n}, at most {C_MAX_LIMIT})"),
            value: f64::from(spec.c_max),
        });
    }
    positive("plus-fraction amount", p.amount)?;
    positive("plus-fraction molar mass", p.molar_mass)?;
    positive("plus-fraction density", p.rho15)?;

    // Measured SCNs.
    let generalized = match spec.generalized_density {
        Some(g) => Some(table_5_6_density(g)?),
        None => None,
    };
    let mut fractions = Vec::with_capacity(spec.scns.len() + (spec.c_max - n + 1) as usize);
    for (k, s) in spec.scns.iter().enumerate() {
        let expect = n - (spec.scns.len() - k) as u32;
        if s.carbon_number != expect || s.carbon_number < 7 {
            return Err(PlusFractionError::ScnSequence {
                detail: format!(
                    "C{} found where C{expect} was expected (contiguous from C7 or above, ending at C{})",
                    s.carbon_number,
                    n - 1
                ),
            });
        }
        positive(&format!("amount of C{}", s.carbon_number), s.amount)?;
        positive(&format!("molar mass of C{}", s.carbon_number), s.molar_mass)?;
        let (rho, origin) = match (s.rho15, &generalized) {
            (Some(r), _) => {
                positive(&format!("density of C{}", s.carbon_number), r)?;
                (r, ScnOrigin::Measured)
            }
            (None, Some(t)) => (
                t.iter()
                    .find(|(c, _)| *c == s.carbon_number)
                    .map(|(_, r)| *r)
                    .ok_or(PlusFractionError::NoDensity {
                        carbon_number: s.carbon_number,
                    })?,
                ScnOrigin::GeneralizedDensity,
            ),
            (None, None) => {
                return Err(PlusFractionError::NoDensity {
                    carbon_number: s.carbon_number,
                });
            }
        };
        fractions.push(ScnFraction {
            carbon_number: s.carbon_number,
            amount: s.amount,
            molar_mass: s.molar_mass,
            rho15: rho,
            origin,
        });
    }
    let anchor = match fractions.last() {
        Some(f) => (f.carbon_number, f.rho15),
        None if n == 7 => (6, C6_DENSITY_RATIO * p.rho15),
        None => return Err(PlusFractionError::NoDensityAnchor { plus: n }),
    };

    // Molar masses of C(n) .. C_max.
    let table = match spec.molar_mass {
        ScnMolarMass::Table23ThenEq522 => table_2_3_molar_mass()?,
        ScnMolarMass::Eq522 => Vec::new(),
    };
    let ns: Vec<u32> = (n..=spec.c_max).collect();
    let dn: Vec<f64> = ns.iter().map(|&c| f64::from(c - n)).collect();
    let mw: Vec<f64> = ns.iter().map(|&c| scn_molar_mass(spec.molar_mass, c, &table)).collect();

    // Eqs. 5.10-5.12: z_N = z+ w_N / sum w, w_N = exp(t (N - n)), t = 1/B < 0. The mean molar mass rises
    // monotonically with t (its derivative is the covariance of M and N under the weights, positive since M_N rises
    // with N), from M(C+) at t -> -inf to the uniform mean at t = 0.
    let mean_m = |t: f64| -> f64 {
        let w: Vec<f64> = dn.iter().map(|&d| math::exp(t * d)).collect();
        let wm: Vec<f64> = w.iter().zip(&mw).map(|(a, b)| a * b).collect();
        sum(&wm) / sum(&w)
    };
    const T_LOW: f64 = -60.0;
    let (low, high) = (mean_m(T_LOW), mean_m(0.0));
    if !(p.molar_mass > low && p.molar_mass < high) {
        return Err(PlusFractionError::MolarMassOutOfReach {
            molar_mass: p.molar_mass,
            low,
            high,
        });
    }
    let t = brent(
        |t| Ok::<f64, core::convert::Infallible>(mean_m(t) - p.molar_mass),
        T_LOW,
        0.0,
        RootTol::x(0.0, 1e-15),
        300,
    )
    .map_err(solve_err("Eq. 5.10 mass balance"))?
    .x;
    let w: Vec<f64> = dn.iter().map(|&d| math::exp(t * d)).collect();
    let wsum = sum(&w);
    let z: Vec<f64> = w.iter().map(|wi| p.amount * wi / wsum).collect();
    let b = 1.0 / t;
    let a = f64::from(n) - b * math::ln(z[0]);

    // Eqs. 5.20, 5.21 through the anchor: rho_N = rho0 + D ln(N / N0). rho+ rises with D.
    let (n0, rho0) = anchor;
    let ln_ratio: Vec<f64> = ns.iter().map(|&c| math::ln(f64::from(c) / f64::from(n0))).collect();
    let zm: Vec<f64> = z.iter().zip(&mw).map(|(a, b)| a * b).collect();
    let zm_sum = sum(&zm);
    let rho_plus = |d: f64| -> f64 {
        let v: Vec<f64> = zm.iter().zip(&ln_ratio).map(|(m, l)| m / (rho0 + d * l)).collect();
        zm_sum / sum(&v)
    };
    let l_max = ln_ratio.last().copied().unwrap_or(1.0);
    // Every density positive: D > -rho0 / ln(C_max / N0) (ln ratios are positive, N0 < n).
    let d_low = -rho0 / l_max * (1.0 - 1e-9);
    let mut d_high = rho0;
    while rho_plus(d_high) < p.rho15 {
        d_high *= 2.0;
        if d_high > 1e9 {
            return Err(PlusFractionError::DensityOutOfReach { rho15: p.rho15 });
        }
    }
    if rho_plus(d_low) > p.rho15 {
        return Err(PlusFractionError::DensityOutOfReach { rho15: p.rho15 });
    }
    let d = brent(
        |d| Ok::<f64, core::convert::Infallible>(rho_plus(d) - p.rho15),
        d_low,
        d_high,
        RootTol::x(0.0, 1e-13),
        300,
    )
    .map_err(solve_err("Eq. 5.21 density balance"))?
    .x;
    let c = rho0 - d * math::ln(f64::from(n0));
    for (k, &cn) in ns.iter().enumerate() {
        fractions.push(ScnFraction {
            carbon_number: cn,
            amount: z[k],
            molar_mass: mw[k],
            rho15: rho0 + d * ln_ratio[k],
            origin: ScnOrigin::Split,
        });
    }
    Ok(PlusSplit {
        fractions,
        a,
        b,
        c,
        d,
        density_anchor: anchor,
    })
}

/// A C7+ pseudo-component: one SCN or a lump of SCNs `first..=last`, with its EOS constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pseudo {
    pub first: u32,
    pub last: u32,
    pub amount: f64,
    /// Mole mean, kg/kmol (conserves mass).
    pub molar_mass: f64,
    /// Volume-additive, kg/m3 at 15 C (the rule of Eq. 5.21).
    pub rho15: f64,
    /// K.
    pub tc: f64,
    /// Pa.
    pub pc: f64,
    pub omega: f64,
    /// Mole-mean carbon number (the SCN itself for one SCN): the hydrocarbon k_ij family (D152 Q-B6).
    pub carbon_number: f64,
}

impl Pseudo {
    pub fn is_single(&self) -> bool {
        self.first == self.last
    }

    /// "C<n>" or "C<first>-C<last>".
    pub fn name(&self) -> String {
        if self.is_single() {
            format!("C{}", self.first)
        } else {
            format!("C{}-C{}", self.first, self.last)
        }
    }
}

/// [PCS24] Eqs. 5.1-5.5 on every fraction of a split (the EOS's coefficient set).
pub fn pedersen_pseudos(split: &PlusSplit, set: crate::PedersenSet) -> Result<Vec<Pseudo>, crate::PedersenError> {
    split
        .fractions
        .iter()
        .map(|f| {
            let p = crate::pedersen_c7plus(set, f.molar_mass, f.rho15)?;
            Ok(Pseudo {
                first: f.carbon_number,
                last: f.carbon_number,
                amount: f.amount,
                molar_mass: f.molar_mass,
                rho15: f.rho15,
                tc: p.tc,
                pc: p.pc,
                omega: p.omega,
                carbon_number: f64::from(f.carbon_number),
            })
        })
        .collect()
}

/// Combine fractions into one pseudo-component: amounts summed, M mole mean, rho volume additive, Tc, Pc, omega
/// weight means (Eqs. 5.29-5.31).
fn combine(members: &[Pseudo]) -> Pseudo {
    let z: Vec<f64> = members.iter().map(|m| m.amount).collect();
    let zm: Vec<f64> = members.iter().map(|m| m.amount * m.molar_mass).collect();
    let (zs, zms) = (sum(&z), sum(&zm));
    let mean = |f: fn(&Pseudo) -> f64| {
        let v: Vec<f64> = members.iter().map(|m| m.amount * m.molar_mass * f(m)).collect();
        sum(&v) / zms
    };
    let vol: Vec<f64> = members.iter().map(|m| m.amount * m.molar_mass / m.rho15).collect();
    Pseudo {
        first: members.iter().map(|m| m.first).min().unwrap_or(0),
        last: members.iter().map(|m| m.last).max().unwrap_or(0),
        amount: zs,
        molar_mass: zms / zs,
        rho15: zms / sum(&vol),
        tc: mean(|m| m.tc),
        pc: mean(|m| m.pc),
        omega: mean(|m| m.omega),
        carbon_number: {
            let zn: Vec<f64> = members.iter().map(|m| m.amount * m.carbon_number).collect();
            sum(&zn) / zs
        },
    }
}

/// Equal-weight lumping ([PCS24] section 5.3, p. 138-141) into `groups` pseudo-components. The cut points fall
/// between SCNs: an SCN joins the group in which its cumulative weight starts (the book's Table 5.9 puts the whole
/// of C11 in the first group, p. 141). Groups that would be empty are not formed.
pub fn lump_equal_weight(scns: &[Pseudo], groups: usize) -> Result<Vec<Pseudo>, PlusFractionError> {
    if groups == 0 {
        return Err(PlusFractionError::Invalid {
            what: "number of lumped groups".into(),
            value: 0.0,
        });
    }
    if let Some(l) = scns.iter().find(|s| !s.is_single()) {
        return Err(PlusFractionError::NotSingleScn {
            first: l.first,
            last: l.last,
        });
    }
    let w: Vec<f64> = scns.iter().map(|s| s.amount * s.molar_mass).collect();
    let total = sum(&w);
    positive("total C7+ weight", total)?;
    let mut buckets: Vec<Vec<Pseudo>> = vec![Vec::new(); groups];
    let mut before: Vec<f64> = Vec::with_capacity(w.len());
    for (s, wi) in scns.iter().zip(&w) {
        let start = sum(&before) / total;
        // floor(start * groups), clamped; start < 1 always since wi > 0.
        let mut k = 0usize;
        while k + 1 < groups && start * groups as f64 >= (k + 1) as f64 {
            k += 1;
        }
        buckets[k].push(*s);
        before.push(*wi);
    }
    Ok(buckets.iter().filter(|b| !b.is_empty()).map(|b| combine(b)).collect())
}

/// Mix characterised fluids SCN by SCN ([PCS24] Eqs. 5.41-5.43, p. 145): `fluids` as (molar fraction of the fluid
/// in the blend, its single-SCN pseudo-components). The fluid fractions need not sum to one; they are normalised.
pub fn mix_scns(fluids: &[(f64, &[Pseudo])]) -> Result<Vec<Pseudo>, PlusFractionError> {
    let fr: Vec<f64> = fluids.iter().map(|f| f.0).collect();
    for f in &fr {
        if !(f.is_finite() && *f >= 0.0) {
            return Err(PlusFractionError::Invalid {
                what: "fluid fraction".into(),
                value: *f,
            });
        }
    }
    let total = sum(&fr);
    positive("sum of fluid fractions", total)?;
    let mut lo = u32::MAX;
    let mut hi = 0;
    for (_, scns) in fluids {
        for s in *scns {
            if !s.is_single() {
                return Err(PlusFractionError::NotSingleScn {
                    first: s.first,
                    last: s.last,
                });
            }
            lo = lo.min(s.first);
            hi = hi.max(s.first);
        }
    }
    let mut out = Vec::new();
    for n in lo..=hi {
        let members: Vec<Pseudo> = fluids
            .iter()
            .filter_map(|(f, scns)| {
                scns.iter().find(|s| s.first == n).map(|s| Pseudo {
                    amount: s.amount * f / total,
                    ..*s
                })
            })
            .filter(|m| m.amount > 0.0)
            .collect();
        if members.is_empty() {
            continue;
        }
        // Eqs. 5.41-5.43 weigh by Frac z (mole), not by weight.
        let z: Vec<f64> = members.iter().map(|m| m.amount).collect();
        let zs = sum(&z);
        let mole_mean = |f: fn(&Pseudo) -> f64| {
            let v: Vec<f64> = members.iter().map(|m| m.amount * f(m)).collect();
            sum(&v) / zs
        };
        let zm: Vec<f64> = members.iter().map(|m| m.amount * m.molar_mass).collect();
        let vol: Vec<f64> = members.iter().map(|m| m.amount * m.molar_mass / m.rho15).collect();
        out.push(Pseudo {
            first: n,
            last: n,
            amount: zs,
            molar_mass: sum(&zm) / zs,
            rho15: sum(&zm) / sum(&vol),
            tc: mole_mean(|m| m.tc),
            pc: mole_mean(|m| m.pc),
            omega: mole_mean(|m| m.omega),
            carbon_number: f64::from(n),
        });
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn tables_parse() {
        let t = table_2_3_molar_mass().unwrap();
        assert_eq!(t.len(), 40);
        assert_eq!(t[0], (6, 84.0));
        assert_eq!(t[39], (45, 626.0));
        // Table 2.3 equals Eq. 5.22 from C27 to C45 (the book's own consistency).
        for n in 27..=45 {
            assert_eq!(
                scn_molar_mass(ScnMolarMass::Table23ThenEq522, n, &t),
                14.0 * f64::from(n) - 4.0
            );
        }
        for g in [GeneralizedDensity::Paraffinic, GeneralizedDensity::AromaticNaphthenic] {
            let d = table_5_6_density(g).unwrap();
            assert_eq!(d.len(), 24);
            assert_eq!(d[0].0, 6);
            assert_eq!(d[23].0, 29);
        }
    }

    fn c7plus_only(m: f64) -> SplitSpec {
        SplitSpec {
            scns: vec![],
            plus: PlusSpec {
                carbon_number: 7,
                amount: 10.0,
                molar_mass: m,
                rho15: 830.0,
            },
            c_max: C_MAX_DEFAULT,
            molar_mass: ScnMolarMass::Eq522,
            generalized_density: None,
        }
    }

    /// Mass balances Eqs. 5.11, 5.12, 5.21 hold, Eq. 5.10 is a straight line, and the C6 anchor is 0.86 rho+.
    #[test]
    fn balances_and_line() {
        let s = split_plus_fraction(&c7plus_only(200.0)).unwrap();
        let f = &s.fractions;
        let z: Vec<f64> = f.iter().map(|x| x.amount).collect();
        let zm: Vec<f64> = f.iter().map(|x| x.amount * x.molar_mass).collect();
        let v: Vec<f64> = f.iter().map(|x| x.amount * x.molar_mass / x.rho15).collect();
        assert!((sum(&z) - 10.0).abs() < 1e-12);
        assert!((sum(&zm) / sum(&z) - 200.0).abs() < 1e-9);
        assert!((sum(&zm) / sum(&v) - 830.0).abs() < 1e-9);
        for x in f {
            let cn = f64::from(x.carbon_number);
            assert!((s.a + s.b * math::ln(x.amount) - cn).abs() < 1e-9);
            assert!((s.c + s.d * math::ln(cn) - x.rho15).abs() < 1e-9);
        }
        assert_eq!(s.density_anchor, (6, 0.86 * 830.0));
    }

    #[test]
    fn refusals() {
        assert!(matches!(
            split_plus_fraction(&c7plus_only(90.0)),
            Err(PlusFractionError::MolarMassOutOfReach { .. })
        ));
        assert!(matches!(
            split_plus_fraction(&c7plus_only(700.0)),
            Err(PlusFractionError::MolarMassOutOfReach { .. })
        ));
        let mut s = c7plus_only(200.0);
        s.plus.carbon_number = 10;
        assert!(matches!(
            split_plus_fraction(&s),
            Err(PlusFractionError::NoDensityAnchor { plus: 10 })
        ));
        s.scns = vec![ScnSpec {
            carbon_number: 8,
            amount: 1.0,
            molar_mass: 106.0,
            rho15: None,
        }];
        assert!(matches!(
            split_plus_fraction(&s),
            Err(PlusFractionError::ScnSequence { .. })
        ));
    }

    /// Lumping conserves moles and mass; one group equals the weight mean of everything; as many groups as SCNs
    /// returns the SCNs.
    #[test]
    fn lumping_identities() {
        let s = split_plus_fraction(&c7plus_only(200.0)).unwrap();
        let p = pedersen_pseudos(&s, crate::PedersenSet::Srk).unwrap();
        for g in [1usize, 3, 5, 12] {
            let l = lump_equal_weight(&p, g).unwrap();
            assert!(l.len() <= g && !l.is_empty());
            let z = |v: &[Pseudo]| sum(&v.iter().map(|x| x.amount).collect::<Vec<_>>());
            let m = |v: &[Pseudo]| sum(&v.iter().map(|x| x.amount * x.molar_mass).collect::<Vec<_>>());
            assert!((z(&l) - z(&p)).abs() < 1e-12);
            assert!((m(&l) - m(&p)).abs() < 1e-9);
            assert_eq!(l[0].first, 7);
            assert_eq!(l[g - 1].last, 80);
        }
        // Many groups: a heavy-weight SCN fills more than one slot, so fewer lumps form, never empty ones; the lumps
        // partition C7 to C80 in order.
        let many = lump_equal_weight(&p, 1000).unwrap();
        assert!(many.len() <= 1000 && many.len() > 1);
        for w in many.windows(2) {
            assert_eq!(w[0].last + 1, w[1].first);
        }
        let one = lump_equal_weight(&p, 1).unwrap();
        let wt = |f: fn(&Pseudo) -> f64| {
            sum(&p.iter().map(|x| x.amount * x.molar_mass * f(x)).collect::<Vec<_>>())
                / sum(&p.iter().map(|x| x.amount * x.molar_mass).collect::<Vec<_>>())
        };
        assert!((one[0].tc - wt(|x| x.tc)).abs() < 1e-9 && (one[0].omega - wt(|x| x.omega)).abs() < 1e-12);
        assert!(matches!(
            lump_equal_weight(&p, 0),
            Err(PlusFractionError::Invalid { .. })
        ));
    }

    /// Mixing a fluid with itself returns it; a zero fraction drops a fluid.
    #[test]
    fn mixing_identities() {
        let a = pedersen_pseudos(
            &split_plus_fraction(&c7plus_only(200.0)).unwrap(),
            crate::PedersenSet::Srk,
        )
        .unwrap();
        let b = pedersen_pseudos(
            &split_plus_fraction(&c7plus_only(150.0)).unwrap(),
            crate::PedersenSet::Srk,
        )
        .unwrap();
        let same = mix_scns(&[(0.3, &a), (0.7, &a)]).unwrap();
        let only = mix_scns(&[(1.0, &a), (0.0, &b)]).unwrap();
        for v in [&same, &only] {
            for (x, y) in v.iter().zip(&a) {
                assert!((x.amount - y.amount).abs() < 1e-12 && (x.tc - y.tc).abs() < 1e-9);
                assert!((x.rho15 - y.rho15).abs() < 1e-9 && (x.omega - y.omega).abs() < 1e-12);
            }
        }
        let lumped = lump_equal_weight(&a, 2).unwrap();
        assert!(matches!(
            mix_scns(&[(1.0, &lumped)]),
            Err(PlusFractionError::NotSingleScn { .. })
        ));
    }
}
