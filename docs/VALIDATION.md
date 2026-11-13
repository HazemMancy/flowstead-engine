# Flowstead Engine: validation

Rule: every engineering result the engine reports is checked in a test against a reference that does not come
from the engine. This file defines the harness and the first 30 cases. `validation/REPORT.md` (generated) lists
every value: ours, reference, difference, pass or fail.

Current state: design only. No case has been run against the engine yet (there is no engine yet). Reference
values below are final unless marked "awaiting".

## 1. Kinds of reference and how each is used

| Tier | Meaning | Tolerance | Blocking |
|---|---|---|---|
| **exact** | The same model evaluated independently (hand calculation, reference script, a second implementation). Proves the equations are coded correctly. | 1e-8 relative unless stated | yes |
| **accuracy** | The real fluid: reference equations of state (the ones behind the NIST WebBook), IAPWS, measured data, standards' worked examples. Shows how good the model is. | the model's known deviation, stated per value | yes: a result outside the band is a regression or an unexplained change |
| **identity** | A law that must hold: balances, round trips, thermodynamic identities, determinism. | stated per check | yes |
| **black-box** | Numbers from another simulator (HYSYS values from the owner; DWSIM values recorded in Flowstead's `benchmarks/`). Compared as outputs only. | stated per value, with the reason for any expected difference | HYSYS values from the owner: yes, permanently. DWSIM-recorded values: no (they prove repeatability of the old engine, not correctness), reported in the comparison. |

"Accuracy" tolerances are deliberately not tightened to make the model look good, and not loosened to make a test
pass. Where Peng-Robinson is 20 % off (heat capacity of CO2 near its critical point, case V014) the report says so.

## 2. Sources of the reference values in this file

- **Reference script**: `validation/reference/cubic_reference.py` in this repository. Plain Python, written from
  the published formulae, every case with its own constants. Its Peng-Robinson results for pure fluids agree with
  CoolProp's independent Peng-Robinson backend to 12 significant digits (Z, residual enthalpy, fugacity
  coefficient, residual Cp and Cv; checked for methane at 300 K, 5 MPa and CO2 at 320 K, 10 MPa).
- **Reference equations of state**, evaluated with CoolProp 8.0.0 (MIT licence): methane (Setzmann and Wagner
  1991), ethane (Buecker and Wagner 2006), propane (Lemmon, McLinden and Wagner 2009), CO2 (Span and Wagner 1996),
  nitrogen (Span et al. 2000), water (IAPWS-95, Wagner and Pruss 2002), natural-gas mixtures (GERG-2008, Kunz and
  Wagner 2012). These are the same equations the NIST Chemistry WebBook uses for these fluids. The WebBook itself
  could not be reached from the session that wrote this file (host blocked), so the values are labelled
  "reference EOS via CoolProp 8.0.0". Task M1-9 in `docs/STATUS.md` re-checks a sample against the WebBook
  directly.
- **IAPWS-IF97**: computer-program verification values printed in the release (Tables 5, 15, 33, 35).
- **Flowstead benchmarks**: `benchmarks/*/expected.json` in `HazemMancy/Flowstead`, values recorded from the
  DWSIM-based engine (their `source` is `engine-provisional`). Black-box.
- **HYSYS**: values supplied by the owner, recorded in section 8 with date and case. HYSYS is the benchmark
  simulator (DECISIONS D18).

Constants used by the "exact" cases (fixed in the case files so the result does not depend on the database):

| Compound | Tc, K | Pc, Pa | omega | M, kg/kmol |
|---|---|---|---|---|
| Methane | 190.564 | 4599200 | 0.01142 | 16.0428 |
| Ethane | 305.322 | 4872200 | 0.0995 | 30.069 |
| Propane | 369.89 | 4251200 | 0.1521 | 44.0956 |
| n-Butane | 425.125 | 3796000 | 0.201 | 58.1222 |
| n-Decane | 617.7 | 2103000 | 0.4884 | 142.2817 |
| Carbon dioxide | 304.1282 | 7377300 | 0.22394 | 44.0098 |
| Nitrogen | 126.192 | 3395800 | 0.0372 | 28.0134 |

`R = 8.314462618 J/(mol K)`. PR: `m = 0.37464 + 1.54226 w - 0.26992 w^2`. SRK: `m = 0.480 + 1.574 w - 0.176 w^2`.
k_ij = 0 unless the case gives values. No volume shift.

## 3. Case file format

One JSON file per case in `validation/cases/<milestone>/<id>-<slug>.json`:

```json
{
  "id": "V008",
  "title": "PR, methane, 300 K, 5 MPa: Z, fugacity, departures",
  "milestone": 2,
  "target": "thermo.phase_props",
  "input": {
    "model": { "eos": "PR", "volumeShift": "none", "kij": [] },
    "components": [ { "name": "Methane", "tc": 190.564, "pc": 4599200, "omega": 0.01142, "molarMass": 0.0160428 } ],
    "composition": [1.0],
    "state": { "t": 300.0, "p": 5.0e6 },
    "cp0": 35.77752
  },
  "checks": [
    { "path": "z", "expected": 0.9018278227, "tol": { "rel": 1e-8 }, "tier": "exact", "blocking": true,
      "source": "validation/reference/cubic_reference.py; agrees with CoolProp 8.0.0 PR backend",
      "tolReason": "same model, two independent implementations agree to 1e-12" }
  ]
}
```

- `target` names the entry point: `units.to_si`, `components.cp_ig`, `thermo.phase_props`, `flash.pt`,
  `flash.ph`, `flash.p_vf`, `flash.envelope`, `api.solve` (input is then a Flowstead flowsheet), and so on.
- `components` may give constants inline (exact cases) or only names (then the database is used, and the check is
  about the product as shipped).
- `tol` has `rel` and/or `abs`; a check passes when `|ours - expected| <= max(abs, rel * |expected|)`.
- `tier`, `source`, `tolReason`, `blocking` are mandatory. A case without them fails to load.
- A check may be a balance: `"minus": [paths]`, `"plus": [paths]` as in Flowstead's benchmark format.
- `"expected": null` with `"status": "awaiting"` marks a value not yet available; it is listed in the report as
  "no reference yet" and never counted as a pass.

## 4. Report format (`validation/REPORT.md`)

```
| Case | Check | Tier | Ours | Reference | Difference | Tolerance | Result | Source |
| V008 | z     | exact | 0.9018278227 | 0.9018278227 | 0.0e0 (0.0e0 rel) | 1e-8 rel | pass | reference script |
```

followed by a summary: counts of pass, fail, awaiting, per tier and per milestone; then every failing check with
its numbers. The report is regenerated by `fs-validate` and committed; CI fails if the committed report differs
from the generated one.

## 5. The first 30 cases

### Milestone 1: units, components, ideal gas

**V001. Unit conversions.** Tier: exact. Input: every vector in Flowstead's `shared/units/test-vectors.json`
(for example 30 bara = 3 000 000 Pa; 0 barg = 101 325 Pa at the default atmospheric pressure; -40 F = 233.15 K;
18 dF = 10 K difference). Tolerance 1e-9 relative (the file's own). Both directions (`to_si` and `from_si`).
Source: `reference/flowstead/shared/units/test-vectors.json` (copied from Flowstead, DECISIONS D15).

**V002. Ideal-gas Cp of methane.** Tier: accuracy. `cp0` in J/(mol K) at 200, 298.15, 500, 1000 K:
33.5130, 35.7085, 46.5068, 72.8045. Source: ideal part of Setzmann and Wagner (1991), reference EOS via
CoolProp 8.0.0. Tolerance 1e-4 relative. Reason: the database stores the same published ideal-gas terms; the
tolerance covers the older gas constant used in the paper.

**V003. Ideal-gas Cp of carbon dioxide** at 220, 298.15, 500, 1000 K: 33.3460, 37.1408, 44.6321, 54.3126.
Source: Span and Wagner (1996) via CoolProp 8.0.0. Tolerance 1e-4 relative, same reason.

**V004. Ideal-gas Cp of nitrogen, propane and water.** Nitrogen at 200, 298.15, 600, 1000 K: 29.1075, 29.1253,
30.1091, 32.7000. Propane at 298.15, 500 K: 73.3362, 112.1712. Water at 298.15, 500, 1000 K: 33.5873, 35.2263,
41.2673. Sources: Span et al. (2000); Lemmon et al. (2009); IAPWS-95; via CoolProp 8.0.0. Tolerance 1e-4
relative. For any compound whose Cp comes from a fitted polynomial instead (DATA_SOURCES section 3), the same
check at 298.15 K and at two more temperatures inside the fit range with tolerance 1 %, reason "polynomial fit".

**V005. Ideal-gas enthalpy and entropy integrals.** Tier: identity. For every compound in the database and
`T` from `t_min` to `t_max` in 20 steps: `h_integral(298.15, T)` and `s_integral(298.15, T)` against 64-point
Gauss-Legendre quadrature of `cp(T)` and `cp(T)/T` done in the test. Tolerance 1e-10 relative. Reason: analytic
integral of the same function.

**V006. Enthalpy and entropy basis.** Tier: identity, and HYSYS (blocking, permanent).
(a) Identity: for each compound, ideal gas at 298.15 K and the datum pressure: `h = Hf` and `s` equal to the
database datum, exactly (1e-12 relative).
(b) HYSYS values of 2026-11-13 (section 8.1), Peng-Robinson, pure streams at 25.00 C, 101.3 kPa:

| Stream | Property | HYSYS | Tolerance | 
|---|---|---|---|
| Methane, vapour | molar enthalpy | -74 920 kJ/kmol | 10 |
| | mass enthalpy | -4670 kJ/kg | 1 |
| | molar entropy | 183.5 kJ/(kmol K) | 0.1 |
| | mass entropy | 11.44 kJ/(kg K) | 0.01 |
| Water, liquid | molar enthalpy | -286 200 kJ/kmol | 100 |
| | mass enthalpy | -15 890 kJ/kg | 10 |
| | molar entropy | 53.70 kJ/(kmol K) | 0.01 |
| | mass entropy | 2.981 kJ/(kg K) | 0.001 |

Tolerance: one unit in the last digit HYSYS displayed (4 significant figures). Reason: display rounding plus the
rounding of the typed pressure. These checks need the HYSYS-compatible settings of section 8.3 (heats of formation,
water alpha function, entropy datum); they stay failing or "awaiting" until those are settled, and V024 is not
counted as passed before they pass.

**V007. Water saturation pressure (IAPWS-IF97 Region 4).** Tier: exact against the release's verification table
(Table 35): `T` = 300, 500, 600 K gives `p_s` = 0.353658941e-2, 0.263889776e1, 0.123443146e2 MPa; and the backward
equation (Table 36): `p` = 0.1, 1, 10 MPa gives `T_s` = 0.372755919e3, 0.453035632e3, 0.584149488e3 K. Tolerance
1e-8 relative (9 printed digits). Used from milestone 1 as the vapour-pressure equation of water in `components`
and later by the steam-table package.

### Milestone 2: PR and SRK single-phase properties

All "exact" values: reference script, tolerance 1e-8 relative. "Accuracy" values: reference EOS via CoolProp 8.0.0.
Residual = real minus ideal gas at the same T and P, per mole. For Cp, Cv, speed of sound and Joule-Thomson
coefficient the case supplies `cp0` (the reference equation's ideal-gas Cp at that temperature) so the comparison
tests the equation of state, not the Cp correlation.

**V008. PR, methane, 300 K, 5 MPa (gas).** Exact: `Z` 0.9018278227; `ln phi` -0.1038378299; `H^r` -902.357957
J/mol; `S^r` -2.14450410 J/(mol K); `Cp^r` 5.66931949; `Cv^r` 0.59911316 J/(mol K). With `cp0` = 35.77752:
`Cp` 41.446836, `Cv` 28.062167 J/(mol K), speed of sound 434.96817 m/s, Joule-Thomson 4.31824053e-6 K/Pa,
density 35.659160 kg/m3 (derived values: tolerance 1e-7).

**V009. Same state against the real fluid.** Accuracy. Reference: `Z` 0.919550, density 34.97171 kg/m3, `Cp`
41.23421, `Cv` 28.26156 J/(mol K), speed of sound 439.2547 m/s, Joule-Thomson 3.942829e-6 K/Pa.

| Property | PR deviation | Tolerance | Reason |
|---|---|---|---|
| Z, density | -1.93 %, +1.97 % | 2.5 % | PR without volume shift over-predicts gas density by about 2 % here |
| Cp | +0.52 % | 1 % | |
| Cv | -0.71 % | 1.5 % | |
| Speed of sound | -0.98 % | 1.5 % | |
| Joule-Thomson | +9.5 % | 11 % | a derivative property; known weakness of two-parameter cubics |

**V010. PR, methane, 200 K, 5 MPa (dense, just above the critical point 190.56 K, 4.60 MPa).** Exact: `Z`
0.5234362129; `ln phi` -0.4037938020; `H^r` -2526.344397; `S^r` -9.27439351; `Cp^r` 75.19871352; `Cv^r`
1.75858913. Accuracy: reference `Z` 0.549626 (PR -4.77 %, tolerance 5.5 %), `Cp` 116.67265 (PR 108.7118 with
`cp0` 33.51304: -6.8 %, tolerance 8 %), speed of sound 291.2934 (PR 298.7886: +2.6 %, tolerance 3.5 %).
Reason: near-critical region.

**V011. PR, methane, 250 K, 10 MPa.** Exact: `Z` 0.6693885210; `ln phi` -0.3702189821; `H^r` -2697.194890;
`S^r` -7.71060767; `Cp^r` 29.56015597; `Cv^r` 1.91512043. Accuracy: `Z` 0.686495 (PR -2.49 %, tolerance 3 %);
`Cp` 66.87411 (PR 63.8276 with `cp0` 34.26749: -4.6 %, tolerance 5.5 %); speed of sound 392.2183 (PR 395.4646:
+0.83 %, tolerance 1.5 %).

**V012. PR, ethane, 300 K, 3 MPa (vapour below saturation pressure).** Exact: `Z` 0.7065514929; `ln phi`
-0.2653309822; `H^r` -2211.877688; `S^r` -5.16684110; `Cp^r` 21.85644224; `Cv^r` 1.27874434. Accuracy: `Z`
0.725896 (PR -2.66 %, tolerance 3.2 %); speed of sound 254.1104 (PR 249.6789 with `cp0` 52.69762: -1.7 %,
tolerance 2.5 %).

**V013. PR, propane, 350 K, 1 MPa.** Exact: `Z` 0.8883133697; `ln phi` -0.1080198446; `H^r` -952.722890; `S^r`
-1.82393844; `Cp^r` 5.04778994; `Cv^r` 0.51745837. Accuracy: `Z` 0.896979 (PR -0.97 %, tolerance 1.5 %);
Joule-Thomson 1.182395e-5 (PR 1.18022638e-5 with `cp0` 83.66105: -0.18 %, tolerance 2 %).

**V014. PR, carbon dioxide, 320 K, 10 MPa (supercritical, near critical: 304.13 K, 7.38 MPa).** Exact: `Z`
0.3905871799; `ln phi` -0.5044664208; `H^r` -6854.805249; `S^r` -17.22689921; `Cp^r` 227.64985409; `Cv^r`
6.03565951. Accuracy: `Z` 0.368991 (PR +5.85 %, tolerance 7 %); `Cp` 335.24445 (PR 265.7710 with `cp0` 38.12116:
-20.7 %, tolerance 23 %); speed of sound 219.1440 (PR 260.9717: +19.1 %, tolerance 21 %). Reason and consequence:
this is the limit of a cubic EOS near a critical point. The report states the deviation. It is the argument for
the Span-Wagner / GERG-2008 package in milestone 8 for CO2-rich service.

**V015. PR, nitrogen, 150 K, 5 MPa.** Exact: `Z` 0.6391034741; `ln phi` -0.3551261844; `H^r` -1574.784039; `S^r`
-7.54587688; `Cp^r` 34.88079923; `Cv^r` 1.83576795. Accuracy: `Z` 0.664917 (PR -3.88 %, tolerance 4.5 %).

**V016. SRK, the same seven states.** Exact, `Z` / `ln phi` / `H^r`:

| Fluid, T, P | Z | ln phi | H^r, J/mol |
|---|---|---|---|
| Methane 300 K 5 MPa | 0.9239109106 | -0.0799379328 | -831.398528 |
| Methane 200 K 5 MPa | 0.5534696886 | -0.3674246584 | -2480.859478 |
| Methane 250 K 10 MPa | 0.7089217426 | -0.3176224888 | -2608.616315 |
| Ethane 300 K 3 MPa | 0.7282920404 | -0.2422589589 | -2158.268328 |
| Propane 350 K 1 MPa | 0.8975829763 | -0.0985934442 | -927.281041 |
| CO2 320 K 10 MPa | 0.4168593252 | -0.4622964934 | -6834.986575 |
| Nitrogen 150 K 5 MPa | 0.6729442306 | -0.3132027238 | -1529.024063 |

Accuracy (SRK against the same references): methane 300 K `Z` +0.47 % (tolerance 1 %); methane 200 K +0.70 %
(1.5 %); methane 250 K +3.27 % (4 %); ethane +0.33 % (1 %); propane +0.07 % (0.5 %); CO2 +12.97 % (14 %);
nitrogen +1.21 % (2 %).

**V017. PR mixture, single phase.** Methane / n-butane 0.5 / 0.5, k_ij = 0.0133 (fixed by the case), 400 K,
6.895 MPa. Exact: `Z` 0.6872593566; `ln phi` = (0.1239847110, -0.7733839483); `H^r` -4058.456758 J/mol; `S^r`
-7.44643905 J/(mol K).

**V018. Lean natural gas, single phase.** N2 0.01, CO2 0.02, C1 0.88, C2 0.06, C3 0.03 at 313.15 K, 7.0 MPa
(Flowstead benchmark 01). Exact with k_ij = 0: PR `Z` 0.8565191337, density 57.771047 kg/m3, `H^r` -1437.42757
J/mol, molar mass 18.405002 kg/kmol; SRK `Z` 0.8857013916, density 55.867596. Accuracy: GERG-2008 (via CoolProp
8.0.0) `Z` 0.878833, density 56.3042 kg/m3, speed of sound 409.717 m/s; PR density +2.6 % (tolerance 3.2 %),
SRK -0.78 % (tolerance 1.5 %). Black-box (not blocking): the DWSIM-recorded density 56.9149 kg/m3 includes
DWSIM's volume shift and its own k_ij; with this engine's Peneloux-type shift switched on the expected density is
within about 0.3 % of it. The report shows the number; a larger gap is investigated, not tuned away.

**V019. Analytical derivatives.** Tier: identity. Property test of THERMO-DESIGN section 12 items 2 to 5 for PR,
PR78 and SRK: 500 random states (2 to 12 components, 100 to 800 K, 1e3 to 1e8 Pa, fixed seed). Every analytical
derivative against central differences: 1e-6 relative for first derivatives, 1e-5 for second. Gibbs-Duhem sum
below 1e-9. Symmetry of `d ln phi_i / d n_j` to 1e-10 relative.

**V020. Limits and consistency.** Tier: identity. THERMO-DESIGN section 12 items 1, 6, 7, 8, 11: closed-form Gibbs
energy; ideal-gas limit at 1 Pa (`|Z - 1| < 1e-6`); pure-fluid limit of a mixture (1e-9); component-order
invariance (1e-12); volume translation leaves K-values and entropy unchanged.

### Milestone 3: saturation, stability, flashes, envelope

**V021. Propane saturation at 300 K.** Exact (PR): `P_sat` 997429.80 Pa (tolerance 1e-8); `Z^L` 0.0346656705;
`Z^V` 0.8152489356; heat of vaporisation 14760.229 J/mol; liquid density from the EOS 508.654 kg/m3; vapour density
21.628775 kg/m3. Exact (SRK): `P_sat` 1008665.23 Pa; `Z^L` 0.0397789354; `Z^V` 0.8233180334; heat of vaporisation
14852.860 J/mol. Accuracy (Lemmon et al. 2009): `P_sat` 997682.62 Pa (PR -0.025 %, tolerance 0.5 %; SRK +1.10 %,
tolerance 1.5 %); heat of vaporisation 14659.56 J/mol (PR +0.69 %, tolerance 1.5 %); saturated liquid density
489.447 kg/m3: PR from the EOS +3.9 % (tolerance 5 %, reason: untranslated cubic), COSTALD tolerance 0.5 %
(Hankinson and Thomson report about 0.4 % average for pure liquids); saturated vapour density 21.62953 (PR
-0.003 %, tolerance 0.5 %).

**V022. Carbon dioxide saturation at 280 K.** Exact: PR `P_sat` 4159668.87 Pa, `Z^L` 0.0923353189, `Z^V`
0.6412266315; SRK `P_sat` 4198958.08 Pa, `Z^L` 0.1053630538, `Z^V` 0.6577303834. Accuracy (Span and Wagner 1996):
4160739.12 Pa (PR -0.026 %, tolerance 0.5 %; SRK +0.92 %, tolerance 1.5 %).

**V023. PT flash, C1 / C2 / C3 0.80 / 0.15 / 0.05, 233.15 K, 3.0 MPa, k_ij = 0** (the composition and state of
Flowstead benchmark 03). Exact, PR: vapour fraction 0.9442913843; liquid `x` = (0.2903986154, 0.3540123110,
0.3555890736); vapour `y` = (0.8300640122, 0.1379642623, 0.0319717255); `Z^L` 0.0951734073; `Z^V` 0.7884913127.
SRK: vapour fraction 0.9430299887; `x` = (0.2837608890, 0.3559070934, 0.3603320176); `y` = (0.8311868640,
0.1375608098, 0.0312523263). Tolerance 1e-8 on fractions and compositions (absolute). Stability at the same
state (PR): the liquid-like trial converges to `W` = (0.2663435930, 0.3808830565, 0.5576051166) with
`tm` = -0.2048317662 (tolerance 1e-8): unstable. At 300 K, 3.0 MPa the feed is stable, single phase, vapour,
`Z` = 0.9029077521.

**V024. The same flash against HYSYS** (blocking, permanent; values of 2026-11-13, section 8.2). Feed C1 / C2 /
C3 0.8000 / 0.1500 / 0.0500 at -40.00 C (233.15 K), 3000 kPa, 1000 kgmole/h, Peng-Robinson; H2O in the component
list at zero.

| Property | Vapour | Liquid | Tolerance |
|---|---|---|---|
| Phase fraction (molar) | 0.9458 | 0.0542 | 0.0001 |
| Mole fraction methane | 0.8295 | 0.2852 | 0.0001 |
| Mole fraction ethane | 0.1382 | 0.3551 | 0.0001 |
| Mole fraction propane | 0.0323 | 0.3597 | 0.0001 |
| Molecular weight | 18.89 | 31.11 | 0.01 |
| Molar density, kgmole/m3 | 1.959 | 15.15 | 0.001 / 0.01 |
| Mass density, kg/m3 | 37.00 | 471.3 | 0.01 / 0.1 |
| Molar enthalpy, kJ/kgmole | -80 870 | -105 000 | 10 / 100 |
| Molar entropy, kJ/(kgmole K) | 147.9 | 104.6 | 0.1 |
| Molar heat capacity, kJ/(kgmole K) | 48.03 | 86.63 | 0.01 |

Overall stream: molecular weight 19.55; mass density 40.20 kg/m3; molar enthalpy -82 180 kJ/kgmole; molar entropy
145.6; heat capacity 50.12 kJ/(kgmole K) (the mole-weighted phase value: 0.9458 x 48.03 + 0.0542 x 86.63 = 50.12).
Tolerance everywhere: one unit in the last displayed digit.

How the case is run. Twice:
1. With HYSYS's own component constants (Tc, Pc, acentric factor) and k_ij typed into the case file as inputs
   (HYSYS_REQUESTS R1, R2; awaiting). This tests the equations and algorithms to HYSYS's display precision and is
   the blocking check.
2. With the engine's database constants and k_ij. Differences are reported with their cause; tolerance set when
   the first numbers exist.

Where the reference calculation stands today (it is not the engine): with k_ij = 0 and the constants of section 2
it gives vapour fraction 0.9443, liquid methane 0.2904, vapour density 37.05 kg/m3. With a small positive k_ij set
of the size HYSYS is believed to use it gives 0.9460, liquid 0.2857 / 0.3550 / 0.3593, vapour 0.8294 / 0.1383 /
0.0323, vapour density 37.07 kg/m3: within 0.0005 of HYSYS but not inside the tolerance. The remaining gap is the
size expected from different critical constants, which is why run 1 needs HYSYS's. The liquid density 471.3 is
HYSYS's COSTALD value (the EOS itself gives about 505); it is checked when COSTALD exists (task M2-4).

The DWSIM-recorded result of benchmark 03 (vapour fraction 0.94604) stays in the report as a non-blocking
black-box number.

**V025. PT flash at high pressure with a k_ij, close to the mixture critical region.** Methane / n-butane
0.5 / 0.5, k_ij = 0.0133, 310.93 K, 6.895 MPa (100 F, 1000 psia). Exact, PR: vapour fraction 0.3135562462;
`x` = (0.3281055643, 0.6718944357); `y` = (0.8763148179, 0.1236851821); `ln phi^L` = (0.8774311377,
-2.7547056962); `ln phi^V` = (-0.1049588708, -1.0623439412). Tolerance 1e-8. Identity: the two phases have equal
fugacities to 1e-10 and the Gibbs energy is lower than the single-phase value.

**V026. Near-critical behaviour.** Tier: identity. Methane / n-butane 0.5 / 0.5, k_ij = 0.0133: trace the phase
envelope, take the critical point `(Tc, Pc)` found by the envelope and by the Heidemann-Khalil solver (must agree
within 0.05 K and 0.5 kPa), then flash on a 21 x 21 grid of `T = Tc +/- 1 K`, `P = Pc +/- 50 kPa`. Required at
every point: a typed result (never an error or a non-converged state); if two phases, distinct compositions and
equal fugacities (1e-9); if one phase, the stability test gives `tm >= -1e-9`; the vapour fraction on the
two-phase side varies monotonically along each isotherm; identical output on a second run and with a warm start
from the neighbouring point. Reference values for the critical point itself: awaiting (to be generated by the
reference script when the envelope tracer is added to it, task M3-9; and compared with published data for this
binary).

**V027. PH and PS round trips.** Tier: identity. For the fluids of V021, V023, V025 and the lean gas of V018, on
a grid covering vapour, liquid and two-phase states: compute `h` and `s` from the PT flash, then `flash_ph(P, h)`
and `flash_ps(P, s)` must return the original temperature within 1e-6 K and phase fractions within 1e-8.
Pure propane at `P_sat(300 K)` with `h` set at vapour fractions 0, 0.25, 0.5, 0.75, 1: temperature 300.000000 K
and the vapour fraction returned within 1e-8 (the pure-fluid enthalpy jump).

**V028. Joule-Thomson valve** (Flowstead benchmark 05): the lean gas of V018 from 313.15 K, 7.0 MPa to 2.0 MPa.
Identity (blocking): outlet molar enthalpy equals inlet within 1e-6 J/mol; molar flow conserved to 1e-12 relative.
Accuracy: isenthalpic outlet temperature from the GERG-2008 mixture model (as implemented in CoolProp 8.0.0):
290.1517 K, a drop of 23.00 K. Tolerance 3 K on the outlet temperature. Reason: Peng-Robinson over-predicts the
Joule-Thomson coefficient of lean gas by about 10 % (V009), so a PR drop near 25 K is expected and is reported as
the model's deviation. Black-box, not blocking: DWSIM-recorded outlet temperature 288.0347 K (a drop of 25.12 K),
tolerance 0.5 K, reason "different k_ij and ideal-gas Cp sources".

**V029. A trace of a heavy component and the dew point** (the owner's rule about envelope edges). Lean gas of
V018 at 2.0 MPa, PR, k_ij = 0, with n-decane added (other components scaled). Exact, dew temperature:

| n-Decane, mole fraction | Dew temperature, K | n-Decane in the first drop | Liquid fraction 5 K below the dew point |
|---|---|---|---|
| 0 | 219.984484 | - | - |
| 1e-6 | 236.025610 | 0.38188688 | 1.827e-6 |
| 1e-5 | 256.965470 | 0.62283977 | 6.539e-6 |
| 1e-4 | 286.102110 | 0.77116497 | 3.913e-5 |

Tolerance: 1e-4 K on the dew temperature, 1e-6 on the composition, 1 % relative on the liquid fraction.
What it proves: `flash_p_vf(vf = 1)` finds the true dew point of a fluid with a trace heavy end (the Wilson
initial estimate is tens of kelvin off here); a PT flash 5 K below returns the tiny liquid amount instead of
"all vapour"; and the engine's latent-heat and first-drop logic (THERMO-DESIGN section 8.4) does not use these
points as if they described the bulk fluid.

### Milestone 4: three phases and water

**V030. Three-phase separator** (Flowstead benchmark 04): methane 0.5, propane 0.1, n-hexane 0.2, water 0.2 at
313.15 K, 2.0 MPa, PR. Identity (blocking): component balance on every compound within 1e-10 of the feed; the
three phases have equal fugacities for every compound (1e-9); the aqueous phase is at least 99.5 mol % water.
Hand calculation (accuracy): water content of the gas from Raoult's law with the Poynting correction and the
gas-phase fugacity coefficient near unity: `y_w ~ P_sat,w(313.15 K) / P = 7384.9 / 2.0e6 = 0.00369`
(`P_sat,w` from IAPWS-95). Tolerance 10 % relative. Reason: ideal estimate; the EOS value depends on the
water-hydrocarbon k_ij. Black-box, not blocking: DWSIM-recorded vapour fraction 0.55824, gas water mole fraction
0.003698, oil-phase compositions; tolerance 0.01 absolute on the vapour fraction.

### HYSYS parity cases added 2026-11-13

**V031. Standard ideal liquid volume flow** (HYSYS, blocking once the densities are supplied). The V024 stream:
overall 9042 bbl/d, vapour 8415, liquid 626.9 (tolerance one unit in the last digit). The engine must reproduce
them by volume-additive mixing of each component's ideal liquid density:
`V = n sum_i x_i M_i / rho_i`. The three HYSYS numbers are mutually consistent with that rule (the reference
check with typical light-hydrocarbon values reproduces 9042 and 626.9), so the field HYSYS uses is the component's
"Ideal Liq Density". The densities for methane, ethane and propane are requested in HYSYS_REQUESTS R6. Also checked
here: phase fractions on the standard-liquid-volume basis 0.9307 / 0.06933 and on the mass basis 0.9137 / 0.08628;
actual volume flows 482.7 and 3.579 m3/h, actual-volume phase fractions 0.9926 / 0.007359.

**V032. Recorded for later milestones** (not blocking yet; values in section 8.2): lower and higher heating
values, molar and mass, for the overall stream and each phase; mass exergy 444.5 kJ/kg; liquid volume flow at
standard conditions. Each becomes blocking when the property is implemented.

## 6. Cases waiting for a number

| Case | What is needed | From |
|---|---|---|
| V006 (b), V024, V031 | HYSYS component constants, k_ij, low-pressure ideal-gas points, water saturation points, ideal liquid densities: `docs/HYSYS_REQUESTS.md` batch 1 | owner |
| V026 | critical point of methane / n-butane 0.5 / 0.5 from the reference script and from published data | task M3-9 |

Any HYSYS value the owner reports becomes a permanent blocking check, recorded in section 8 with its date and
case. Default tolerance: one unit in the last digit HYSYS displayed.

## 7. Planned next cases (not specified yet)

Wet gas with C7+ pseudo-components (hypotheticals from NBP, SG, MW); separator liquid flashed to stock-tank
conditions; water with dissolved CO2 and H2S; sour gas (H2S and CO2 above 10 %) dew point and water content against
GPSA Section 20 data; heavy condensate retrograde dew points; hydrate formation temperatures against the
Munck et al. data set; transport properties against the reference correlations; each Flowstead benchmark 01 to 22
through `api.solve`.

## 8. HYSYS values from the owner

Every value the owner reports is recorded here with its date. `*` marks a value the owner typed into HYSYS.
HYSYS version and fluid-package options: requested (HYSYS_REQUESTS R0).

### 8.1 Received 2026-11-13: pure streams (cases V006 b)

Peng-Robinson, 1000 kgmole/h.

| Stream | T | P | Molar enthalpy, kJ/kgmole | Mass enthalpy, kJ/kg | Molar entropy, kJ/(kgmole C) | Mass entropy, kJ/(kg C) |
|---|---|---|---|---|---|---|
| Methane, vapour | *25.00 C | *101.3 kPa | -7.492e+04 | -4670 | 183.5 | 11.44 |
| Water, liquid | *25.00 C | *101.3 kPa | -2.862e+05 | -1.589e+04 | 53.70 | 2.981 |

### 8.2 Received 2026-11-13: two-phase stream (cases V024, V031, V032)

Peng-Robinson. Components methane, ethane, propane, H2O (H2O at 0.0000). Feed *0.8000 / *0.1500 / *0.0500,
*-40.00 C, *3000 kPa, *1000 kgmole/h. The owner checked that phase flows, component balances, enthalpy and entropy
close between the phases and the overall stream to the displayed precision.

| Property | Overall | Vapour | Liquid |
|---|---|---|---|
| Phase fraction (molar) | - | 0.9458 | 0.0542 |
| Molar flow, kgmole/h | 1000 | 945.8 | 54.21 |
| Mass flow, kg/h | 1.955e+04 | 1.786e+04 | 1687 |
| Molecular weight | 19.55 | 18.89 | 31.11 |
| Mole fraction methane | 0.8000 | 0.8295 | 0.2852 |
| Mole fraction ethane | 0.1500 | 0.1382 | 0.3551 |
| Mole fraction propane | 0.0500 | 0.0323 | 0.3597 |
| Molar density, kgmole/m3 | 2.056 | 1.959 | 15.15 |
| Mass density, kg/m3 | 40.20 | 37.00 | 471.3 |
| Actual volume flow, m3/h | 486.3 | 482.7 | 3.579 |
| Molar enthalpy, kJ/kgmole | -8.218e+04 | -8.087e+04 | -1.050e+05 |
| Mass enthalpy, kJ/kg | -4204 | -4282 | -3375 |
| Molar entropy, kJ/(kgmole C) | 145.6 | 147.9 | 104.6 |
| Mass entropy, kJ/(kg C) | 7.447 | 7.833 | 3.362 |
| Heat capacity, kJ/(kgmole C) | 50.12 | 48.03 | 86.63 |
| Mass heat capacity, kJ/(kg C) | 2.564 | 2.543 | 2.784 |
| Std ideal liquid volume flow, bbl/d | 9042 | 8415 | 626.9 |
| Liquid volume flow at std conditions, bbl/d | 3.556e+06 | 3.364e+06 | 4.931e+04 |
| Phase fraction, volume basis | - | 0.9307 | 6.933e-02 |
| Phase fraction, mass basis | - | 0.9137 | 8.628e-02 |
| Phase fraction, actual volume | - | 0.9926 | 7.359e-03 |
| LHV molar (std), kJ/kgmole | 9.587e+05 | 9.293e+05 | 1.472e+06 |
| HHV molar (std), kJ/kgmole | 1.051e+06 | 1.020e+06 | 1.598e+06 |
| LHV mass (std), kJ/kg | 4.904e+04 | 4.920e+04 | 4.730e+04 |
| HHV mass (std), kJ/kg | 5.376e+04 | 5.399e+04 | 5.135e+04 |
| Mass exergy, kJ/kg | 444.5 | - | - |

### 8.3 What these values say about HYSYS's basis

Worked out with `validation/reference/hysys_basis_analysis.py`: Peng-Robinson residuals from the reference script
at HYSYS's own phase compositions, ideal-gas heat-capacity integrals from the reference equations, subtracted from
the HYSYS values. Uncertainties come from the 4 displayed digits.

Enthalpy. Confirmed: HYSYS enthalpy = ideal-gas heat of formation at 25 C + ideal-gas Cp integral + Peng-Robinson
departure. Implied ideal-gas heats of formation at 25 C:

| Compound | Implied from HYSYS, J/mol | Uncertainty | For comparison |
|---|---|---|---|
| Methane | -74 902 | 5 | NIST-JANAF -74 870; Reid, Prausnitz and Poling (1987) -74 900 |
| Ethane | -84 750 | 300 | Reid, Prausnitz and Poling (1987) -84 740 |
| Propane | -104 030 | 300 | Reid, Prausnitz and Poling (1987) -103 900 |
| Water | -241 810 | 50 | CODATA -241 826 |

The comparison values in the last column are quoted from memory and must be checked against the sources before
use; the implied values are calculated.

Water. With the standard Soave alpha function Peng-Robinson gives a liquid-water departure of -45 721 J/mol at
25 C, which would put HYSYS's ideal-gas heat of formation of water at -240 479 J/mol: 1340 J/mol away from every
tabulated value. With the water-specific alpha function Peng and Robinson published in 1980
(`alpha^0.5 = 1.0085677 + 0.82154 (1 - Tr^0.5)` for `Tr^0.5 < 0.85`) the departure is -44 390 J/mol and the implied
heat of formation is -241 811 J/mol, which agrees with the tabulated value inside the display precision. The same
function moves the Peng-Robinson vapour pressure of water at 25 C from 2681 Pa to 3120 Pa (IAPWS-95: 3170 Pa).
Conclusion, to be confirmed with the water saturation points of HYSYS_REQUESTS R5: HYSYS's Peng-Robinson uses this
water alpha function.

Entropy. HYSYS's entropy is not on the third-law (absolute) basis. Implied ideal-gas entropy of the pure compound
at 298.15 K and 101.3 kPa, against the third-law value at the same state:

| Compound | Implied from HYSYS, J/(mol K) | Uncertainty | Third-law value | Difference |
|---|---|---|---|---|
| Methane | 183.54 | 0.05 | 186.14 | -2.6 |
| Ethane | 194.7 | 1 | about 229.5 | about -35 |
| Propane | 162.0 | 2 | about 270.2 | about -108 |
| Water | 173.6 | 0.1 (with the 1980 alpha) | 188.72 | -15.1 |

The differences are far too large and too irregular for a reference-pressure effect. The mixing term
`-R sum x ln x` and the pressure term `-R ln P` are present as expected (the two phases of V024 give consistent
values). Working hypothesis H1: HYSYS computes the ideal-gas entropy as the indefinite integral of its own
ideal-gas heat-capacity polynomial, `s = b ln T + 2 c T + (3/2) d T^2 + (4/3) e T^3 + (5/4) f T^4 + g` per unit
mass with T in kelvin (the form of Passut and Danner, 1972), referred to a pressure of 1 psia
(6.894757 kPa), so each compound's datum is set by its polynomial and not by a physical reference state. A trial
with methane coefficients in that form, as remembered and not verified, reproduces 183.54 J/(mol K); that is one
compound and unverified input, so H1 is a hypothesis, not a result. HYSYS_REQUESTS R1, R3 and R4 are designed to
confirm or reject it.
