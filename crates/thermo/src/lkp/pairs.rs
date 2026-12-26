//! The binary parameters K_ij of Plocker, Knapp and Prausnitz (1978): T_cij = sqrt(T_ci T_cj) K_ij, so 1 (not 0) means
//! "no correction".
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Table I was typed twice from the page image in separate passes and compared by script (142 pairs, no difference). The
//! rows of water, ammonia and methanol are kept as printed; the package refuses those compounds.

const METHANE: &str = "74-82-8";
const ETHANE: &str = "74-84-0";
const ETHYLENE: &str = "74-85-1";
const PROPANE: &str = "74-98-6";
const PROPYLENE: &str = "115-07-1";
const N_BUTANE: &str = "106-97-8";
const ISOBUTANE: &str = "75-28-5";
const N_PENTANE: &str = "109-66-0";
const ISOPENTANE: &str = "78-78-4";
const N_HEXANE: &str = "110-54-3";
const CYCLOHEXANE: &str = "110-82-7";
const BENZENE: &str = "71-43-2";
const N_HEPTANE: &str = "142-82-5";
const N_OCTANE: &str = "111-65-9";
const N_NONANE: &str = "111-84-2";
const N_DECANE: &str = "124-18-5";
const N_DODECANE: &str = "112-40-3";
const TOLUENE: &str = "108-88-3";
const ACETYLENE: &str = "74-86-2";
const ISOBUTENE: &str = "115-11-7";
const ISOOCTANE: &str = "540-84-1";
const NITROGEN: &str = "7727-37-9";
const OXYGEN: &str = "7782-44-7";
const CARBON_MONOXIDE: &str = "630-08-0";
const ARGON: &str = "7440-37-1";
const HYDROGEN_SULFIDE: &str = "7783-06-4";
pub(super) const CARBON_DIOXIDE: &str = "124-38-9";
const NITROUS_OXIDE: &str = "10024-97-2";
const AMMONIA: &str = "7664-41-7";
const R_12: &str = "75-71-8";
const METHANOL: &str = "67-56-1";
pub(super) const HYDROGEN: &str = "1333-74-0";
const KRYPTON: &str = "7439-90-9";
const WATER: &str = "7732-18-5";

/// Table I of [PKP78], p. 327, all 142 pairs as printed.
#[rustfmt::skip]
pub(super) const TABLE_I: &[(&str, &[(&str, f64)])] = &[
    (METHANE, &[(ETHANE, 1.052), (ETHYLENE, 1.014), (PROPANE, 1.113), (PROPYLENE, 1.089), (N_BUTANE, 1.171),
        (ISOBUTANE, 1.155), (N_PENTANE, 1.240), (ISOPENTANE, 1.228), (N_HEXANE, 1.304), (CYCLOHEXANE, 1.269),
        (BENZENE, 1.234), (N_HEPTANE, 1.367), (N_OCTANE, 1.423), (N_NONANE, 1.484), (N_DECANE, 1.533)]),
    (ETHANE, &[(ETHYLENE, 0.991), (PROPANE, 1.010), (PROPYLENE, 1.002), (N_BUTANE, 1.029), (ISOBUTANE, 1.036),
        (N_PENTANE, 1.064), (ISOPENTANE, 1.070), (N_HEXANE, 1.106), (CYCLOHEXANE, 1.081), (BENZENE, 1.066),
        (N_HEPTANE, 1.143), (N_OCTANE, 1.165), (N_NONANE, 1.214), (N_DECANE, 1.237)]),
    (ETHYLENE, &[(N_BUTANE, 0.998), (BENZENE, 1.094), (N_HEPTANE, 1.163)]),
    (ACETYLENE, &[(ETHYLENE, 0.948)]),
    (PROPANE, &[(PROPYLENE, 0.992), (N_BUTANE, 1.003), (ISOBUTANE, 1.003), (N_PENTANE, 1.006), (ISOPENTANE, 1.009),
        (N_HEXANE, 1.047), (CYCLOHEXANE, 1.037), (BENZENE, 1.011), (N_HEPTANE, 1.067), (N_OCTANE, 1.090),
        (N_NONANE, 1.115), (N_DECANE, 1.139)]),
    (PROPYLENE, &[(N_BUTANE, 1.010), (ISOBUTANE, 1.009), (ISOBUTENE, 1.006)]),
    (N_BUTANE, &[(ISOBUTANE, 1.001), (N_PENTANE, 0.994), (ISOPENTANE, 0.998), (N_HEXANE, 1.018),
        (CYCLOHEXANE, 1.008), (BENZENE, 0.999), (N_HEPTANE, 1.027), (N_OCTANE, 1.046), (N_NONANE, 1.064),
        (N_DECANE, 1.078)]),
    (N_PENTANE, &[(ISOPENTANE, 0.987), (N_HEXANE, 0.996), (CYCLOHEXANE, 0.996), (BENZENE, 0.977),
        (N_HEPTANE, 1.004), (N_OCTANE, 1.020), (N_NONANE, 1.033), (N_DECANE, 1.045)]),
    (N_HEXANE, &[(CYCLOHEXANE, 0.998), (BENZENE, 0.978), (N_HEPTANE, 1.008), (N_OCTANE, 1.005), (N_NONANE, 1.015),
        (N_DECANE, 1.025)]),
    (BENZENE, &[(CYCLOHEXANE, 0.979), (N_HEPTANE, 0.985), (N_OCTANE, 0.987), (ISOOCTANE, 0.982), (N_NONANE, 1.034),
        (N_DECANE, 1.047)]),
    (CYCLOHEXANE, &[(N_HEPTANE, 0.999), (N_OCTANE, 1.010), (N_NONANE, 1.021), (N_DECANE, 1.032)]),
    (N_HEPTANE, &[(N_OCTANE, 0.993), (ISOOCTANE, 1.002), (N_NONANE, 1.002), (N_DECANE, 1.010)]),
    (N_OCTANE, &[(N_NONANE, 0.993), (N_DECANE, 0.999)]),
    (N_NONANE, &[(N_DECANE, 0.991)]),
    (NITROGEN, &[(METHANE, 0.977), (ETHYLENE, 1.032), (ETHANE, 1.082), (PROPANE, 1.177), (PROPYLENE, 1.151),
        (N_BUTANE, 1.276), (N_PENTANE, 1.372), (N_HEXANE, 1.442), (OXYGEN, 0.997), (CARBON_MONOXIDE, 0.987),
        (ARGON, 0.988), (HYDROGEN_SULFIDE, 0.983), (CARBON_DIOXIDE, 1.110), (NITROUS_OXIDE, 1.073),
        (AMMONIA, 1.033)]),
    (CARBON_DIOXIDE, &[(METHANE, 0.975), (ETHANE, 0.938), (PROPANE, 0.925), (N_BUTANE, 0.955), (ISOBUTANE, 0.946),
        (N_PENTANE, 1.002), (N_HEXANE, 1.018), (CYCLOHEXANE, 1.054), (BENZENE, 1.018), (N_HEPTANE, 1.058),
        (N_OCTANE, 1.090), (N_NONANE, 1.126), (N_DECANE, 1.160), (HYDROGEN_SULFIDE, 0.922), (R_12, 0.969),
        (METHANOL, 1.069)]),
    (HYDROGEN, &[(METHANE, 1.216), (ETHANE, 1.604), (ETHYLENE, 1.498), (PROPANE, 1.826), (N_BUTANE, 2.093),
        (N_PENTANE, 2.335), (N_HEXANE, 2.456), (N_HEPTANE, 2.634), (NITROGEN, 1.080), (CARBON_MONOXIDE, 1.085),
        (CARBON_DIOXIDE, 1.624)]),
    (ARGON, &[(OXYGEN, 0.985), (AMMONIA, 1.010), (METHANE, 0.984)]),
    (OXYGEN, &[(NITROUS_OXIDE, 1.057)]),
    (CARBON_MONOXIDE, &[(METHANE, 0.974)]),
    (KRYPTON, &[(OXYGEN, 0.989)]),
    (HYDROGEN_SULFIDE, &[(ISOBUTANE, 0.947)]),
    (NITROUS_OXIDE, &[(METHANE, 1.017)]),
    (WATER, &[(CARBON_DIOXIDE, 0.920), (AMMONIA, 1.152), (METHANOL, 0.979)]),
];

/// A K_ij fitted by the engine to measured bubble points (D230), in place of the printed or estimated one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fitted {
    pub pair: (&'static str, &'static str),
    pub k: f64,
    /// The value of Table I, or the estimate, that it replaces.
    pub before: f64,
    /// Average error of the bubble pressure on the training points, %, with `before` and with values fitted without the
    /// points they are judged on (cross-validation).
    pub training_error: (f64, f64),
    /// DOI of the papers of the training points, from the ThermoML archive.
    pub papers: &'static [&'static str],
    /// What to know about the training data; may be empty.
    pub note: &'static str,
}

/// The fitted pairs (D230). A value is here only if cross-validation inside the training data lowers the error by at least
/// one point and a fifth, the folds agree within 0.02 and the density of the gas does not get worse; every other pair keeps
/// the printed value. Methane with n-hexane passed too (1.302) and was withdrawn: worse on the score set, 8.1 to 9.0 %.
pub const FITTED: &[Fitted] = &[
    Fitted {
        pair: (BENZENE, CYCLOHEXANE),
        k: 0.982,
        before: 0.979,
        training_error: (1.4, 0.2),
        papers: &[
            "10.1016/j.fluid.2007.01.042",
            "10.1016/j.jct.2005.12.003",
            "10.1021/je101304x",
        ],
        note: "training and score points from the same papers but one",
    },
    Fitted {
        pair: (BENZENE, METHANE),
        k: 1.246,
        before: 1.234,
        training_error: (16.3, 2.6),
        papers: &["10.1016/j.jct.2014.12.031"],
        note: "5 training points, same paper as the score",
    },
    Fitted {
        pair: (BENZENE, N_NONANE),
        k: 0.996,
        before: 1.034,
        training_error: (14.9, 4.5),
        papers: &["10.1016/j.fluid.2013.05.016"],
        note: "",
    },
    Fitted {
        pair: (CARBON_DIOXIDE, CYCLOHEXANE),
        k: 1.001,
        before: 1.054,
        training_error: (23.3, 11.1),
        papers: &["10.1016/j.jct.2015.07.018", "10.1021/je101342q", "10.1021/je800109s"],
        note: "gas density not checked: no data; training and score points from the same papers",
    },
    Fitted {
        pair: (CARBON_DIOXIDE, N_DODECANE),
        k: 1.234,
        before: 1.243,
        training_error: (10.5, 8.2),
        papers: &["10.1021/acs.jced.7b00517"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN_SULFIDE, N_HEPTANE),
        k: 1.042,
        before: 1.058,
        training_error: (13.2, 8.0),
        papers: &["10.1016/j.fluid.2006.09.021"],
        note: "training and score points from the same paper",
    },
    Fitted {
        pair: (CYCLOHEXANE, N_NONANE),
        k: 1.009,
        before: 1.021,
        training_error: (5.0, 2.1),
        papers: &["10.1016/j.fluid.2011.10.009"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, METHANE),
        k: 1.263,
        before: 1.216,
        training_error: (39.9, 4.2),
        papers: &["10.1016/j.fluid.2014.01.002", "10.1080/00986448008912543"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, ETHANE),
        k: 1.638,
        before: 1.604,
        training_error: (22.7, 8.5),
        papers: &["10.1021/ie50540a033", "10.1252/jcej.5.339"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, PROPANE),
        k: 1.908,
        before: 1.826,
        training_error: (79.2, 7.0),
        papers: &["10.1002/aic.690170119"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, N_BUTANE),
        k: 2.152,
        before: 2.093,
        training_error: (32.4, 9.5),
        papers: &["10.1002/aic.690210614", "10.1021/ie50493a050"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, BENZENE),
        k: 2.399,
        before: 2.318,
        training_error: (25.8, 3.9),
        papers: &[
            "10.1002/aic.690110318",
            "10.1016/j.fluid.2004.07.013",
            "10.1063/1.1732399",
        ],
        note: "gas density not checked: no data",
    },
    Fitted {
        pair: (HYDROGEN, NITROGEN),
        k: 1.129,
        before: 1.08,
        training_error: (52.4, 6.1),
        papers: &["10.1002/aic.690070306", "10.1016/0021-9614(78)90083-6"],
        note: "",
    },
    Fitted {
        pair: (HYDROGEN, CARBON_MONOXIDE),
        k: 1.159,
        before: 1.085,
        training_error: (78.0, 3.9),
        papers: &["10.1016/0378-3812(81)85008-x"],
        note: "error before: the median; with the printed value 5 of 29 points have no bubble point below 1000 MPa",
    },
    Fitted {
        pair: (HYDROGEN, CARBON_DIOXIDE),
        k: 1.663,
        before: 1.624,
        training_error: (18.6, 8.6),
        papers: &[
            "10.1016/0009-2509(81)80085-1",
            "10.1016/j.ijggc.2015.02.018",
            "10.1021/je60037a007",
        ],
        note: "density of dense fluid at 20 to 49 MPa 0.83 % off, before 0.76; gas density better",
    },
    Fitted {
        pair: (HYDROGEN, TOLUENE),
        k: 2.584,
        before: 2.499,
        training_error: (51.8, 8.0),
        papers: &[
            "10.1016/j.fluid.2004.07.013",
            "10.1016/j.fluid.2006.01.013",
            "10.1016/j.fluid.2014.08.035",
            "10.1021/acs.jced.5b00789",
        ],
        note: "gas density not checked: no data",
    },
];

/// The fitted K_ij of a pair by CAS numbers, in either order.
pub fn fitted(a: &str, b: &str) -> Option<&'static Fitted> {
    FITTED.iter().find(|f| f.pair == (a, b) || f.pair == (b, a))
}

/// Where the K_ij of a pair comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairSource {
    /// Fitted by the engine to measured bubble points ([`FITTED`]).
    Fitted,
    /// Table I of [PKP78].
    TableI,
    /// The curve of Figure 10 of [PKP78], hydrocarbons with hydrocarbons.
    Figure10,
    /// Figure 11, nitrogen with hydrocarbons.
    Figure11,
    /// Figure 12, carbon dioxide with hydrocarbons.
    Figure12,
    /// Figure 13, hydrogen with hydrocarbons.
    Figure13,
    /// Hydrogen sulfide with a hydrocarbon: the value carbon dioxide has with it, from Table I or Figure 12, as [PKP78]
    /// advise on p. 328.
    CarbonDioxide,
    /// Given by the caller.
    Given,
    /// The same compound twice: 1 by definition.
    SameCompound,
}

impl PairSource {
    /// The label of an estimated value; `None` for the others.
    pub fn estimate(self) -> Option<&'static str> {
        match self {
            Self::Figure10 => Some("from Figure 10"),
            Self::Figure11 => Some("from Figure 11"),
            Self::Figure12 => Some("from Figure 12"),
            Self::Figure13 => Some("from Figure 13"),
            Self::CarbonDioxide => Some("CO2's value for H2S"),
            Self::Fitted | Self::TableI | Self::Given | Self::SameCompound => None,
        }
    }
}

/// K_ij of Table I by CAS numbers, in either order.
pub fn table_i(a: &str, b: &str) -> Option<f64> {
    let find = |a: &str, b: &str| {
        TABLE_I
            .iter()
            .filter(|(first, _)| *first == a)
            .flat_map(|(_, row)| row.iter())
            .find(|(second, _)| *second == b)
            .map(|(_, k)| *k)
    };
    find(a, b).or_else(|| find(b, a))
}

/// The curve ends at this ratio (methane with n-decane lies at 19.8).
pub const FIGURE_10_END: f64 = 20.0;

/// The curve of Figure 10 at the ratio Tc_i v_ci / (Tc_j v_cj) of the larger to the smaller; `None` outside 1 to 20.
///
/// Digitised from the page image: 788 pixel columns that show the line alone, joined by a cubic with a standard
/// deviation of 0.0006 and 0.003 at worst. One pixel is 0.001 in K and the line is 7 pixels thick, so the reading error
/// is taken as +-0.004. The 86 hydrocarbon pairs of Table I scatter about the curve by 0.006 on average and 0.010 as a
/// standard deviation, 0.060 at worst (ethylene with n-butane): that, not the reading, is the error of an estimate.
pub fn figure_10(ratio: f64) -> Option<f64> {
    (1.0..=FIGURE_10_END)
        .contains(&ratio)
        .then(|| 0.944_201 + ratio * (0.040_710_8 + ratio * (-5.4377e-4 - 5.137e-7 * ratio)))
}

/// A curve K = c0 + c1 r + c2 r^2 + c3 r^3 of the ratio r = Tc v_c of the hydrocarbon to that of the gas, up to where it
/// is drawn. Digitised as Figure 10.
struct Curve {
    c: [f64; 4],
    end: f64,
}

impl Curve {
    fn at(&self, r: f64) -> Option<f64> {
        let [c0, c1, c2, c3] = self.c;
        (r > 0.0 && r <= self.end).then_some(c0 + r * (c1 + r * (c2 + r * c3)))
    }
}

/// Figure 11: 1063 columns, standard deviation 0.0008, reading error +-0.004; Table I lies within 0.014 of it.
const FIGURE_11: Curve = Curve {
    c: [0.897_616, 0.047_471_8, -8.823_52e-4, -1.6109e-6],
    end: 20.0,
};
/// Figure 12: 890 columns, 0.0006, +-0.004. Dashed from n-decane (13.3) on: the authors' own extrapolation. Table I
/// scatters by up to 0.05 below a ratio of 7.
const FIGURE_12: Curve = Curve {
    c: [0.911_514, 0.015_240_1, 2.417_34e-4, 1.0024e-6],
    end: 20.0,
};
/// Figure 13: 975 columns, 0.0014, +-0.008 (a coarser scale); Table I scatters by up to 0.064. The points lie on their
/// ratios only with the classical constants of hydrogen (43.6 K, 20.2 atm, omega 0).
const FIGURE_13: Curve = Curve {
    c: [1.061_373, 0.026_785_3, -1.124_203e-4, -3.567e-8],
    end: 108.9,
};

/// K_ij of a gas (by CAS) with a hydrocarbon (by CAS, `None` for a hypothetical) of `ratio`, for pairs not in Table I.
/// `co2_ratio` is the ratio to carbon dioxide, which stands in for hydrogen sulfide.
pub(super) fn gas_hydrocarbon(
    gas: &str,
    hydrocarbon: Option<&str>,
    ratio: f64,
    co2_ratio: f64,
) -> Option<(f64, PairSource)> {
    match gas {
        NITROGEN => FIGURE_11.at(ratio).map(|k| (k, PairSource::Figure11)),
        CARBON_DIOXIDE => FIGURE_12.at(ratio).map(|k| (k, PairSource::Figure12)),
        HYDROGEN => FIGURE_13.at(ratio).map(|k| (k, PairSource::Figure13)),
        HYDROGEN_SULFIDE => hydrocarbon
            .and_then(|h| table_i(CARBON_DIOXIDE, h))
            .or_else(|| FIGURE_12.at(co2_ratio))
            .map(|k| (k, PairSource::CarbonDioxide)),
        _ => None,
    }
}

/// Average error of the bubble pressure in per cent, for every pair with at least five measured points solved (D183;
/// `tests/lkp.rs` checks these numbers): 12 estimates of [`gas_hydrocarbon`], then 41 pairs of Table I. Rules of the M5
/// coordinator: above 10 % a warning that gives the error; above 20 % an estimate is refused (fixed before the scores), a
/// printed value kept with a stronger text (ruled after them).
#[rustfmt::skip]
const SCORES: &[(&str, &str, f64)] = &[
    (CARBON_DIOXIDE, "287-92-3", 6.7),   // cyclopentane
    (CARBON_DIOXIDE, "100-41-4", 2.5),   // ethylbenzene
    (CARBON_DIOXIDE, ISOPENTANE, 11.1),
    (CARBON_DIOXIDE, N_DODECANE, 14.1),
    (CARBON_DIOXIDE, "1120-21-4", 13.7), // n-undecane
    (CARBON_DIOXIDE, TOLUENE, 14.3),
    (HYDROGEN_SULFIDE, ETHANE, 17.4),
    (HYDROGEN_SULFIDE, METHANE, 4.7),
    (HYDROGEN_SULFIDE, N_BUTANE, 7.2),
    (HYDROGEN_SULFIDE, N_HEPTANE, 8.3),
    (HYDROGEN_SULFIDE, N_PENTANE, 17.1),
    (HYDROGEN_SULFIDE, PROPANE, 3.1),
    // Table I.
    (CARBON_DIOXIDE, METHANE, 4.5),
    (ARGON, METHANE, 1.2),
    (BENZENE, CARBON_DIOXIDE, 8.0),
    (BENZENE, CYCLOHEXANE, 0.2),
    (BENZENE, METHANE, 4.2),
    (BENZENE, N_HEPTANE, 3.0),
    (BENZENE, N_NONANE, 7.4),
    (CARBON_DIOXIDE, CYCLOHEXANE, 8.8),
    (CARBON_DIOXIDE, HYDROGEN_SULFIDE, 1.2),
    (CARBON_DIOXIDE, ISOBUTANE, 3.9),
    (CARBON_DIOXIDE, N_DECANE, 15.6),
    (CARBON_DIOXIDE, N_HEPTANE, 7.8),
    (CARBON_DIOXIDE, N_HEXANE, 7.3),
    (CARBON_DIOXIDE, N_NONANE, 7.5),
    (CARBON_DIOXIDE, N_OCTANE, 26.9),
    (CARBON_DIOXIDE, NITROGEN, 6.0),
    (CARBON_DIOXIDE, PROPANE, 3.4),
    (CYCLOHEXANE, METHANE, 5.3),
    (CYCLOHEXANE, N_HEPTANE, 1.0),
    (CYCLOHEXANE, N_PENTANE, 1.1),
    (ETHANE, METHANE, 3.6),
    (ETHANE, N_OCTANE, 1.5),
    (ETHANE, NITROGEN, 2.2),
    (ETHYLENE, N_HEPTANE, 11.4),
    (ISOBUTANE, METHANE, 2.3),
    (ISOBUTANE, N_BUTANE, 5.6),
    (ISOBUTANE, PROPANE, 1.1),
    (METHANE, N_BUTANE, 2.1),
    (METHANE, N_DECANE, 10.2),
    (METHANE, N_HEXANE, 8.1),
    (METHANE, N_PENTANE, 9.6),
    (METHANE, NITROGEN, 3.1),
    (METHANE, PROPANE, 1.8),
    (N_BUTANE, N_DECANE, 2.9),
    (N_BUTANE, N_NONANE, 4.1),
    (N_BUTANE, N_OCTANE, 4.4),
    (N_BUTANE, PROPANE, 1.2),
    (N_DECANE, PROPANE, 3.6),
    (N_HEXANE, NITROGEN, 9.5),
    (N_PENTANE, NITROGEN, 6.5),
    (PROPANE, PROPYLENE, 0.5),
    // Hydrogen (D230), pairs whose refit failed the rules: the printed or estimated value.
    (HYDROGEN, N_HEXANE, 22.2),
    (HYDROGEN, N_HEPTANE, 11.2),
    (HYDROGEN, CYCLOHEXANE, 7.8),
    (HYDROGEN, "108-87-2", 8.2), // methylcyclohexane
];
pub(super) const WARN_ABOVE: f64 = 10.0;
/// For an estimate; a printed value gets the stronger text.
pub(super) const REFUSE_ABOVE: f64 = 20.0;

/// The measured error of a pair: [`SCORES`], else for a fitted pair that of its cross-validation.
pub(super) fn score(a: &str, b: &str) -> Option<f64> {
    SCORES
        .iter()
        .find(|(x, y, _)| (*x, *y) == (a, b) || (*x, *y) == (b, a))
        .map(|(_, _, e)| *e)
        .or_else(|| fitted(a, b).map(|f| f.training_error.1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_i_is_complete_and_symmetric() {
        let all: Vec<(&str, &str, f64)> = TABLE_I
            .iter()
            .flat_map(|(a, row)| row.iter().map(move |(b, k)| (*a, *b, *k)))
            .collect();
        assert_eq!(all.len(), 142);
        // The sum of both passes, a guard against an edit.
        let sum: f64 = all.iter().map(|(_, _, k)| k).sum();
        assert!((sum - SUM).abs() < 1e-9, "{sum}");
        for (a, b, k) in all {
            assert_eq!(table_i(a, b), Some(k));
            assert_eq!(table_i(b, a), Some(k));
        }
        assert_eq!(table_i(NITROGEN, N_HEPTANE), None);
    }
    const SUM: f64 = 158.393;

    #[test]
    fn figure_10_has_ends() {
        assert!((figure_10(19.776).unwrap() - 1.533).abs() < 0.004);
        assert!((figure_10(5.0).unwrap() - 1.1341).abs() < 0.001);
        assert_eq!(figure_10(20.1), None);
        assert_eq!(figure_10(0.9), None);
    }
}
