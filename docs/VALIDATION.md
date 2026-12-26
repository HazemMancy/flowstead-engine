# Flowstead Engine: validation

Rule: every engineering result the engine reports is checked in a test against a reference that does not come
from the engine. This file defines the harness and the first 30 cases. `validation/REPORT.md` (generated) lists
every value: ours, reference, difference, pass or fail.

Current state (2026-11-13): passing in the engine's tests: V001 (units), V002 to V005 and V006 (a) (ideal gas, task
M1-6), V007 (IAPWS-IF97 Region 4, task M1-7). Since task M1-8 these run as case files through `fs-validate`
(`validation/cases/m1/`, written by `validation/tools/make_cases_m1.py`) and the result is `validation/REPORT.md`;
Since task M2-3, V019 and V020 (items 1, 6, 7, 8) run on 1500 random states. Since task M2-2, V006 (b) runs in two parts (run 1 with HYSYS's constants, blocking; run 2 with the engine's
database, reported), and V008 to V018 run in full (exact and accuracy) as `validation/cases/m2/` (written by
`validation/tools/make_cases_m2.py`). Every other case waits for the code it tests.
Reference values below are final unless marked "awaiting".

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
  "reference EOS via CoolProp 8.0.0". Task M1-9 re-checked 10 of them against the WebBook directly (2026-11-13,
  table below): all agree within 1e-7 relative except two explained differences, so the CoolProp values stand.

  | Case | Fluid, state | Property | WebBook (SRD 69) | CoolProp 8.0.0 (this file) | Difference, rel |
  |---|---|---|---|---|---|
  | V009 | methane, 300 K, 5 MPa | density, kg/m3 | 34.97171363 | 34.97171 | -1.0e-7 |
  | V009 | methane, 300 K, 5 MPa | Cp, J/(mol K) | 41.23421381 | 41.23421 | -9.2e-8 |
  | V009 | methane, 300 K, 5 MPa | speed of sound, m/s | 439.2547424 | 439.2547 | -9.6e-8 |
  | V009 | methane, 300 K, 5 MPa | Joule-Thomson, K/Pa | 3.942829492e-6 | 3.942829e-6 | -1.2e-7 |
  | V010 | methane, 200 K, 5 MPa | Cp, J/(mol K) | 116.6726536 | 116.67265 | -3.1e-8 |
  | V011 | methane, 250 K, 10 MPa | Z | 0.6864990302 (1) | 0.686495 | -5.9e-6 |
  | V012 | ethane, 300 K, 3 MPa | speed of sound, m/s | 254.1104059 | 254.1104 | -2.3e-8 |
  | V014 | carbon dioxide, 320 K, 10 MPa | Cp, J/(mol K) | 335.2444526 | 335.24445 | -7.6e-9 |
  | V021 | propane, saturation at 300 K | pressure, Pa | 997681.1563 (2) | 997682.62 | +1.5e-6 |
  | V022 | carbon dioxide, saturation at 280 K | pressure, Pa | 4160739.119 | 4160739.12 | +2.4e-10 |

  Differences up to about 1e-7 are the rounding of the digits printed here. (1) The WebBook gives density; Z was
  computed with R = 8.314462618. CoolProp's Z uses the methane equation's own R = 8.31451, and the WebBook density
  with that R gives 0.6864951: the difference is the gas constant, not the equation. (2) CoolProp 8.0.0 gives
  997682.6202 Pa again (re-run 2026-11-13); the two implementations of Lemmon et al. (2009) differ by 1.5 Pa,
  probably through their gas constants (CoolProp uses the paper's 8.314472; 1.1e-6 apart). Immaterial against
  V021's 0.5 % band; not changed. Script: `validation/reference/nist_webbook_check.py` (fluid.cgi, 12 digits; the
  URLs are in the script). Raw pages are not committed (licence class B, DATA_SOURCES 5.1).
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

- `target` names the entry point. Runnable now (task M1-8): `units.conversions` (input `conversions`: quantity,
  unit, value, si, optional patmPa; paths `si[i]`, `back[i]`), `components.cp_ig` (component, `t` list; paths
  `cp(<T> K)`), `components.cp_integrals` (`steps`, `from`; worst normalised deviations), `components.vapour_pressure`
  (component, `t` and `p` lists; paths `psat(<T> K)`, `tsat(<p> Pa)`), `thermo.ideal_reference_identity` (worst
  deviations), `thermo.cubic` (task M2-1: `model` with `eos` PR, PR78 or SRK and `kij` as `[i, j, k0]` or
  `[i, j, k0, k1, k2]`; `components` with tc, pc, omega inline, optional `water`; `composition`; `state`; optional
  `root` minGibbs (default), vapour or liquid; paths `z`, `v`, `n_roots`), `thermo.phase_props` (task M2-2: the same
  input, components by database name with optional tc, pc, omega, molarMass (kg/kmol) and water overrides, optional
  `cp0`, `model.waterAlpha` PR1980, PR1980_HYSYS, PR1980_PAPER or Soave; paths `z`, `v`, `n_roots`, `ln_phi[i]`, `h_res`, `s_res`,
  `g_res`, `cp_res`, `cv_res`, and where the data allow `molar_mass`, `density`, `cp`, `cv`, `speed_of_sound`,
  `joule_thomson`, `h`, `s` (HYSYS-compatible basis), `h_mass`, `s_mass`), `thermo.derivatives` and
  `thermo.limits` (task M2-3: `states` per equation of state and `seed`; paths are the worst deviation of each
  group, expected 0), `flash.stability` (task M3-2: the input of `thermo.cubic` without `root`; paths `stable` (1
  or 0), `tm_min`, `feed_z`, `feed_n_roots`, and per trial `vapour_like.`, `liquid_like.`, `ideal_gas.` followed by
  `tm`, `w[i]`, `converged` (1 converged, 0 trivial, -1 not converged)), `flash.pt` (task M3-3: the same input, optionally
  `hysysIdealGas` with one entry per component; paths `n_phases`; for one phase `z`, `vapour`; for two `beta`,
  `liquid_fraction`, `x[i]`, `y[i]`, `z_l`, `z_v`, `ln_phi_l[i]`, `ln_phi_v[i]`, `fugacity_residual`, `dg`; with
  molar masses `molar_mass`, `molar_density` (mol/m3), `density` per phase (suffix `_v`, `_l`); with
  `hysysIdealGas` `h`, `s`, `cp` per phase and for the stream), `flash.pure_saturation` (task M3-3: `model`,
  one component, `t`; paths `p_sat`, `z_l`, `z_v`, `h_vap`, `fugacity_residual`, `density_l`, `density_v`).
  Planned, reported "not run (target arrives with <task>)": `thermo.liquid_density` (M2-4),
  `flash.p_vf` and `flash.t_vf` (M3-4), `flash.envelope` (M3-5), `flash.ph` and `flash.ps` (M3-6). `api.solve` (built by D191):
  input `flowsheet`, a Flowstead flowsheet, and `said`, texts to count in the messages; paths `objects.<id>...` as in the result. Any other name is refused. Numbers in paths use the shortest
  round-trip form (`200`, `298.15`, `100000`). Values are SI.
- `id` is `V###`; the file name starts with it. A case split over several files adds `"part"` (e.g. `"b, water"`);
  (id, part) is unique. `tier` is one of `exact`, `accuracy`, `identity`, `black-box`.
- `components` may give constants inline (exact cases) or only names (then the database is used, and the check is
  about the product as shipped).
- `tol` has `rel` and/or `abs`; a check passes when `|ours - expected| <= max(abs, rel * |expected|)`.
- `tier`, `source`, `tolReason`, `blocking` are mandatory. A case without them fails to load.
- A check may be a balance: `"plus": [paths]` and `"minus": [paths]` are added to and taken from the value at `path`, as in Flowstead's benchmark format (D191). A missing path is an error.
- `"expected": null` with `"status": "awaiting"` marks a value not yet available; it is listed in the report as
  "no reference yet" and never counted as a pass.
- `"status": "known-failure"` (D136), with a number expected: an owner-ruled failure. Failing is the expected outcome
  ("known failure", not a blocking failure); passing is an error, so the ruling is reviewed. `"status": "no-points"`
  (D136), with `"expected": null`: the check has no points to judge. No value is the expected outcome ("no judged
  points", never a pass); a value is an error. Both are listed in the report's section "Known failures and checks
  with no judged points".

## 4. Report format (`validation/REPORT.md`)

```
| Case | Check | Tier | Ours | Reference | Difference | Tolerance | Result | Source |
| V008 | z     | exact | 0.9018278227 | 0.9018278227 | 0.0e0 (0.0e0 rel) | 1e-8 rel | pass | reference script |
```

preceded by a summary: counts of pass, fail, no reference yet, known failure or no judged points (D136) and not run,
per tier and per milestone; then every failing check with its numbers (a failing non-blocking check is marked so),
the known failures and checks with no judged points, and the list of cases. The report has
no date or platform text. It is regenerated by `cargo run -p fs-validation` and committed; the CI job `validate`
runs `fs-validate --check`, which exits 1 on a blocking failure and 3 if the committed report differs from the
generated one (2: a case file is refused).

## 5. The first 30 cases

### Milestone 1: units, components, ideal gas

**V001. Unit conversions.** Tier: exact. Input: every vector in Flowstead's `shared/units/test-vectors.json`
(for example 30 bara = 3 000 000 Pa; 0 barg = 101 325 Pa at the default atmospheric pressure; -40 F = 233.15 K;
18 dF = 10 K difference). Tolerance 1e-9 relative (the file's own). Both directions (`to_si` and `from_si`).
Source: `reference/flowstead/shared/units/test-vectors.json` (copied from Flowstead, DECISIONS D15).

**V002. Ideal-gas Cp of methane.** Tier: accuracy. `cp0` in J/(mol K) at 200, 298.15, 500 K:
33.5130, 35.7085, 46.5068. *Amended 2026-11-13:* the 1000 K point (72.8045) was dropped as a reference because
the reference equation is valid only to 625 K, so that value is an extrapolation. At 1000 K three independent sources
disagree: NIST-JANAF (Chase 1998, reviewed 1961) 71.79, Setzmann-Wagner extrapolated 72.80, NASA Glenn (Gurvich
1991) 73.68; recorded by a non-blocking test. Every other point of V002 to V004 is inside its equation's range
(propane to 650 K, CO2, nitrogen, water to 2000 K). Source: ideal part of Setzmann and Wagner (1991), reference EOS via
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
*Amended 2026-11-14 (task M2-2, D45):* as V024 (D31), two runs. Run 1 takes HYSYS's critical constants and molar
mass as inputs (batch 1) and is blocking at the tolerance above: it passes (methane H -74 918.3, S 183.478; water
H -286 221.6, S 53.7008). Run 2 uses the engine's database (literature constants, D31): methane passes; liquid
water's entropy is 53.736 J/(mol K) (+0.036) and 2982.8 J/(kg K) (+1.8), caused by Tc, Pc and omega alone. Run 2 is
reported, not blocking, until the owner sets its tolerance.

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
density 35.659160 kg/m3 (derived values: tolerance 1e-7). *Amended 2026-11-14 (D45):* the case files carry `cp0` to full
precision from the same reference equation (35.77751628 here; CoolProp 8.0.0), because the 7-digit value printed
above moves Cv by 1.3e-7. The same holds for the other `cp0` values of V010 to V014.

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
*Amended 2026-11-14 (task M2-3, D46):* also the closed forms of M2-2 against the Helmholtz route, 1e-12. The
difference quotients follow THERMO-DESIGN section 12 item 4 as amended (step in V relative to V - B; `dv/dP` with a
volume-based pressure step; rounding noise of `ln phi` quotients not counted), and a property that is a small
difference of terms of size R or R T (H^r, S^r, Cp^r near the ideal-gas limit) is compared above 16 ulp of those
terms. Compounds are drawn from the database (44), compositions random, P log-uniform, seed 20261114. Result:
closed forms 1.3e-14; first derivatives of F 2.7e-8, second 6.1e-8; derivatives at (T, P) 9.9e-7 (band 1e-6);
Gibbs-Duhem 5.9e-13; symmetry 1.3e-12.
*Amended 2026-11-16 (D83, owner's ruling):* the temperature differences of ln phi, v and H^r use Richardson
extrapolation of central differences at ht and ht / 2. The limits are unchanged, and the rounding allowances
scale by the combination's 3 / (2 h). Result: Cp^r against dH^r/dT 1.1e-9; ln phi and v derivatives 4.51e-7.
*Amended 2026-12-24 (D180, coordinator's ruling):* the rounding allowance of ln phi is 16 ulp of its size (D46's rule), so it is
multiplied by the largest |ln phi| of the state, at least 1; it was 16 ulp of 1 whatever the size. The symmetry check gets the same 16 ulp, without the
1 / (2 h) of a quotient. No limit changed. Reason: three more compounds in the database change every random state, and one of them is isobutene +
1-butene, liquid at 123 K, ln phi -15.6 and composition derivatives of 4e-7 to 3e-5: 3.4e-5 (limit 1e-6) and symmetry 1.7e-9 (limit 1e-10), both noise. That state is now
checked against 60-digit values in `crates/thermo/tests/helmholtz.rs`. The allowance changes the numbers of 223 of 1500 states (derivatives) and 591 (symmetry), and the verdict of that
one. Still caught: a relative error of 1e-5 in every d ln phi / dn (reported as 1.00001e-5) and an asymmetry of 1e-9 in one of them (1.04e-9; Gibbs-Duhem 2.3e-8 fails too).
Result with 58 compounds: ln phi and v derivatives 3.7e-7; symmetry 3.6e-11; the other groups as without the allowance.

**V020. Limits and consistency.** Tier: identity. THERMO-DESIGN section 12 items 1, 6, 7, 8, 11: closed-form Gibbs
energy; ideal-gas limit at 1 Pa (`|Z - 1| < 1e-6`); pure-fluid limit of a mixture (1e-9); component-order
invariance (1e-12); volume translation leaves K-values and entropy unchanged.
*Amended 2026-11-14 (task M2-3, D46):* the 1 Pa test is the second-virial limit (THERMO-DESIGN section 12 item 6
as amended), 1e-3 relative; the bound `|Z - 1| < 1e-6` is false for cold heavy mixtures (worst -1.1e-5). Items 1,
6, 7 and 8 run and pass (closed-form Gibbs energy 1.1e-13; virial limits 2.9e-5; pure-fluid limit 2.7e-11;
component order 1.4e-14); item 11 (volume translation) arrives with task M2-4.
*M2-4 (D49):* item 11 runs as a test of `fs-thermo` (`tests/density.rs`): ternary with the SRK Peneloux shift, v
shifted by exactly c, S, U, Cp, Cv and ln K to 1e-12.

### Milestone 3: saturation, stability, flashes, envelope

**V021. Propane saturation at 300 K.** Exact (PR): `P_sat` 997429.80 Pa (tolerance 1e-8); `Z^L` 0.0346656705;
`Z^V` 0.8152489356; heat of vaporisation 14760.229 J/mol; liquid density from the EOS 508.654 kg/m3; vapour density
21.628775 kg/m3. Exact (SRK): `P_sat` 1008665.23 Pa; `Z^L` 0.0397789354; `Z^V` 0.8233180334; heat of vaporisation
14852.860 J/mol. Accuracy (Lemmon et al. 2009): `P_sat` 997682.62 Pa (PR -0.025 %, tolerance 0.5 %; SRK +1.10 %,
tolerance 1.5 %); heat of vaporisation 14659.56 J/mol (PR +0.69 %, tolerance 1.5 %); saturated liquid density
489.447 kg/m3: PR from the EOS +3.9 % (tolerance 5 %, reason: untranslated cubic), COSTALD tolerance 0.5 %
(Hankinson and Thomson report about 0.4 % average for pure liquids); saturated vapour density 21.62953 (PR
-0.003 %, tolerance 0.5 %).
*M2-4 (D49):* the liquid-density checks run at the PR P_sat as case `m2/V021-propane-liquid-density.json`
(`thermo.liquid_density`): EOS 508.654 (2.0e-7), COSTALD 490.81 (+0.28 %, generalized V*). The rest of V021
waits for the flash (M3).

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
`Z` = 0.9029077521. SRK (added 2026-11-15, D59): liquid-like `W` = (0.2586313652, 0.3836443972,
0.5782261562), `tm` = -0.2205019185; at 300 K stable, `Z` = 0.9191000740. Source: `stability_ss` in
`validation/reference/cubic_reference.py` (plain successive substitution, an independent implementation; it
reproduces the PR values above to all ten digits). Case files `validation/cases/m3/V023-stability-*.json`.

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
   (HYSYS_REQUESTS R1, R2: received 2026-11-13, section 8.4). This tests the equations and algorithms to HYSYS's display precision and is
   the blocking check.
2. With the engine's database constants and k_ij (D31): 0.0005 absolute on phase fractions, 0.001 absolute on
   mole fractions, 0.5 % on densities. Reference calculation with current constants and HYSYS's k_ij: vapour
   fraction 0.94599, inside.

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
*M3-5 (D74), 2026-11-15: the critical point is closed.*
- Envelope 374.15818 K, 9853.708 kPa; Heidemann-Khalil 374.15817 K, 9853.707 kPa: 1.0e-5 K and 0.46 Pa apart
  (limits 0.05 K and 0.5 kPa).
- Both are within 0.005 K and 0.65 kPa of the critical point located by the PT flash alone (374.1536 K,
  9853.06 kPa; bisection of its phase count, resolution 1e-4 K, `pt.rs`).
- Case file `V026-critical-point.json`. The comparison with published data for the binary (M3-9) stays open.
- *D161:* the envelope now reports Heidemann-Khalil's critical point (V026, V040, V068, V072), so `d_critical.*` compares
  the two solvers' starts only; the independent check is `d_crossing.*`, the traced crossing, within the same limits (here
  2.3e-5 K, 1.4 Pa), and for this binary the reference script.
*M3-9 (D79), 2026-11-15: the reference value is filled.*
- `validation/reference/m39_critical_envelope.py` uses the Gibbs-form conditions in (T, P, x), with no engine code:
  374.158166 K, 9853.707020 kPa.
- Against it: the engine's Heidemann-Khalil differs by 3e-7 K and 0.03 Pa, and its envelope by 1.2e-5 K and
  0.49 Pa. Case `V026-reference-critical-point.json`; tolerances 1e-6 relative in T and 1e-5 in P, the reference's
  finite differences.
- Bubble pressures at 250, 300 and 340 K and dew pressures at 300, 360 and 380 K (lower branch), by successive
  substitution in the reference script, are matched by the engine's `flash_t_vf` to 1e-9 relative (cases
  `V026-reference-*.json`).
- The upper dew pressure at 380 K collapses to the trivial solution under successive substitution and is not used.
- Published data for the binary: still to come (needs a paper).

**V040. Phase envelopes of the V018, V023 and V025 fluids** (task M3-5, D74). Tier: identity. PR, the constants of
section 2.
- Each line traced from 0.1 MPa through the critical point back to 0.1 MPa, with one critical point, within 0.05 K
  and 0.5 kPa of Heidemann-Khalil.
- Heidemann-Khalil for pure propane, methane and CO2 returns the EOS's own Tc and Pc (exact; 1e-12 and 1e-10
  relative).
- Case files `V040-*.json`, generated by `m3_flash_cases.py`; tests in `crates/flash/tests/envelope.rs` (below).

| Fluid | Points | Critical, envelope | Heidemann-Khalil | Cricondenbar | Cricondentherm |
|---|---|---|---|---|---|
| V018 lean gas | 42 | 215.96233 K, 6549.574 kPa | +2.5e-7 K, +0.04 Pa | 223.302 K, 6862.088 kPa | 231.419 K, 5263.904 kPa |
| V023 C1/C2/C3 | 40 | 234.39714 K, 7421.808 kPa | +2.3e-5 K, +3.61 Pa | 240.595 K, 7593.385 kPa | 250.243 K, 5927.843 kPa |
| V025 C1/nC4 | 50 | 374.15818 K, 9853.708 kPa | +1.0e-5 K, +0.46 Pa | 340.691 K, 11007.399 kPa | 384.190 K, 7397.622 kPa |

Independent checks in the tests:
1. **PT flash:** every point (outside |ln K| < 0.05 of the critical point) is a phase boundary; a step of 1e-4 in T
   or in P changes the number of phases.
2. **Saturation flashes:** every point is reproduced by the fixed-vapour-fraction flash at its temperature, to 1e-7
   (default route; 1e-3 at the cricondentherm, a double root).
3. **The D68 scan:** it reproduces every point except 10 upper dew points between the cricondentherm and the
   critical point.
4. **Beyond the extrema:** no two-phase PT-flash state 0.1 % beyond the cricondenbar or the cricondentherm, and
   some 0.1 % inside.
5. **A quality line** (V023, beta = 0.3): all 44 points are PT-flash states with vapour fraction 0.3 (0.7 past the
   critical point), within 1e-7; its critical point is the mixture's.


*M3-3 (D61), 2026-11-15.* Case files `validation/cases/m3/`, generated by
`validation/reference/m3_flash_cases.py`: V021 and V022 (PR and SRK; exact and accuracy checks), V023 (flash, PR
and SRK, and the stable state at 300 K), V025, and V024 run 1 (22 checks against HYSYS: phase fractions,
compositions, molecular weights, vapour densities, H, S and Cp of each phase and of the stream; inputs read from
the batch-1 file). All pass. Still open in V024: the liquid density (COSTALD with HYSYS's constants), the stream's
mass density, and run 2 (database constants); they need the stream-property layer of task M3-7.
*M3-7 (D64), 2026-11-15.* Run 1: liquid by saturated COSTALD with HYSYS's V* and omega_SRK 471.357 kg/m3 (HYSYS
471.3), molar 15.150 kmol/m3; stream 40.20 kg/m3 and 2.056 kmol/m3: all pass, blocking. The engine's
compressed-liquid COSTALD gives 476.67 (+1.1 %); reported non-blocking (HYSYS's pressure correction differs, D64).
Run 2 (`V024-run2-database-stream.json`, target `flash.stream`, database constants, HYSYS's k_ij): 7 of 28 inside
HYSYS's display tolerance, reported, not blocking (D45); vapour fraction 0.94606 against 0.9458 (section 8.5
predicted 0.94599 from the constants), liquid density 476.35 against 471.3. *D65:* the 1.1 % liquid-density gap (476.67 against
471.3 kg/m3 with Thomson 1982) comes from the saturation pressure used in the correction (COSTALD's generalized
0.886 MPa) rather than the correlation: with Ps the liquid's bubble pressure (here the system pressure) both
Thomson 1982 and Chueh-Prausnitz 1969 give the saturated 471.357. The mixture rule is open.
V026 as far as the flash alone goes is the test `v026_near_critical_grid` (`crates/flash/tests/pt.rs`): the
critical point is located with the flash itself (374.1536 K, 9853.06 kPa: where the incipient phase at the upper
boundary changes from the less dense to the denser one); on the 21 x 21 grid 220 points are two-phase and 221
one-phase, no error, no note, identical on a second run, same phase count from a warm start. **Amended:** "the
vapour fraction varies monotonically along each isotherm" is wrong just above Tc, where the isotherm crosses the
retrograde region and the vapour fraction passes through a minimum (at Tc + 0.1 K: 0.5393, 0.5376, 0.5807 over
40 kPa). The requirement is now "at most one turning point along each isotherm". The agreement of the critical
point with the envelope tracer and the Heidemann-Khalil solver waits for M3-5.

**V027. PH and PS round trips.** Tier: identity. For the fluids of V021, V023, V025 and the lean gas of V018, on
a grid covering vapour, liquid and two-phase states: compute `h` and `s` from the PT flash, then `flash_ph(P, h)`
and `flash_ps(P, s)` must return the original temperature within 1e-6 K and phase fractions within 1e-8.
Pure propane at `P_sat(300 K)` with `h` set at vapour fractions 0, 0.25, 0.5, 0.75, 1: temperature 300.000000 K
and the vapour fraction returned within 1e-8 (the pure-fluid enthalpy jump).

**V041. TV and UV round trips** (task M3-10, D85). Tier: identity. For the fluids of V027 (V023, V025, the lean
gas of V018) and pure propane, on V027's grid (9 temperatures, 5 pressures): from the PT flash take the overall
molar volume `v` (the equation of state's, with the volume shift) and internal energy `u`; then `flash_tv(T, v)`
and `flash_uv(u, v)` must return T and P within 1e-8 relative, the same number of phases and the vapour fraction
within 1e-8. Pure propane at 300 K with `v` between the saturated volumes at vapour fractions 0, 0.1, 0.5, 0.9, 1:
P_sat(300 K) and the lever-rule vapour fraction (TV, 1e-12), 300 K, P_sat and the vapour fraction (UV, 1e-8).
Random states (fixed seed 20261116): 100 in CI, 2 to 6 compounds of the PT random test's pool without CO2 and
H2S, 200 to 600 K, 1e4 to 2e7 Pa. Independent reference: methane at 600 K and V = R T / 1 kPa returns 1 kPa within
1e-4 (the ideal-gas limit).

*M3-10 (D85), 2026-11-16:* passes. Grid: worst dT/T 5.8e-12, dP/P 2.0e-9 (compressed liquid propane), vapour
fraction 4.7e-11. 100 random states (22 two-phase): 3.5e-12, 5.1e-9, 3.3e-10; 1000 by hand (285 two-phase):
4.9e-12, 1.0e-9, 8.7e-11. Rust tests in `crates/flash/tests/tv.rs`; no case files yet (no `flash.tv` or
`flash.uv` target in fs-validate).

**V028. Joule-Thomson valve** (Flowstead benchmark 05): the lean gas of V018 from 313.15 K, 7.0 MPa to 2.0 MPa.
Identity (blocking): outlet molar enthalpy equals inlet within 1e-6 J/mol; molar flow conserved to 1e-12 relative.
Accuracy: isenthalpic outlet temperature from the GERG-2008 mixture model (as implemented in CoolProp 8.0.0):
290.1517 K, a drop of 23.00 K. Tolerance 3 K on the outlet temperature. Reason: Peng-Robinson over-predicts the
Joule-Thomson coefficient of lean gas by about 10 % (V009), so a PR drop near 25 K is expected and is reported as
the model's deviation. Black-box, not blocking: DWSIM-recorded outlet temperature 288.0347 K (a drop of 25.12 K),
tolerance 0.5 K, reason "different k_ij and ideal-gas Cp sources".

*M3-6 (D71), 2026-11-15:* V027 and V028 pass. V027: Rust test `v027_round_trips` (135 states, worst 3.5e-9 K and
8.6e-11 in vapour fraction), `v027_pure_propane_jump` (300.000000000 K at every vapour fraction), and 24 case
files `V027-*.json` (targets `flash.ph`, `flash.ps`). V028: `V028-jt-valve.json` and benchmark 05 through `solve`:
287.9958 K, -2.156 K from GERG-2008 (3 K), -0.039 K from DWSIM (0.5 K, non-blocking), enthalpy balance exact.

*Water alpha switch (D71, owner's ruling):* a PH or PS value inside the downward jump at 0.85 Tc has two states;
the primary is below the switch, the other is kept as the alternative. Test `water_alpha_jump`: liquid at 20 MPa
and vapour at 1 MPa, PH and PS, primary below 550.03 K, alternative above, both exact, bit for bit. HYSYS
reference requested: R12.

*D72, single-phase liquid density (owner's approval, 2026-11-15):* n-heptane at 25 C and 50 MPa gives 718.18
kg/m3 with the database constants, against HYSYS's 717.84 (+0.05 %). With HYSYS's constants (V039) the gap is
0.02 kg/m3, so the difference is the constants.

**V029. A trace of a heavy component and the dew point** (the owner's rule about envelope edges). Lean gas of
V018 at 2.0 MPa, PR, k_ij = 0, with n-decane added (other components scaled). Exact, dew temperature:

| n-Decane, mole fraction | Dew temperature, K | n-Decane in the first drop | Liquid fraction 5 K below the dew point |
|---|---|---|---|
| 0 | 219.984484 | - | - |
| 1e-6 | 236.025610 | 0.38188688 | 1.827e-6 |
| 1e-5 | 256.965470 | 0.62283977 | 6.539e-6 |
| 1e-4 | 286.102110 | 0.77116497 | 3.913e-5 |

Tolerance: 1e-4 K on the dew temperature, 1e-6 on the composition, 1 % relative on the liquid fraction.
*M3-4 (D68), 2026-11-15:* all pass, from the Newton route (case files `V029-*.json`, 13 checks; the reference
script's printed digits reproduced).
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
*M4-1 (D100), 2026-11-16:* passes (`validation/cases/m4/V030-three-phase-separator.json`; PR with the database
constants and k_ij, D90 water pairs). Three phases; balance 5.6e-17; fugacity residual 2.7e-15; aqueous water
0.9999998; gas water 0.003925 (+6.4 %); vapour fraction 0.55852 against DWSIM's 0.55824.

**V042. Water content of methane, ethane, propane and n-butane** (task M4-0 step 1, D90). Tier: accuracy. The
mole fraction of water in the hydrocarbon-rich phase in equilibrium with liquid water, from the engine's PR with
the database k_ij (the shipped, fitted values), the PR1980 water alpha and the two-phase PT flash, against the
owner's transcription of Olds 1942 (Table II, 123 points), Reamer 1943 (Table II, 130), Kobayashi and Katz 1953
(Table V, 135) and Reamer 1952 (Table I, 143), 100 to 460 F, 20 to 10,000 psia
(`validation/literature/water-content/water_content_data.csv`). Checks against the owner session's independent
fit: k_ij within 0.003; AAD within 0.01 and bias within 0.05 percentage points; every point two-phase. Case files
from `validation/tools/make_cases_m4.py`.
*M4-0 (D90), 2026-11-16:* passes. AAD 2.56, 4.90, 5.20, 8.86 %; bias -0.65, +0.15, +0.88, +0.06 %.

**V043. Water content at low temperature, independent of the fit** (D96). Tier: accuracy. As V042, with data not
used in the k_ij fit (`validation/literature/water-content/lowT_data.csv`, the owner's transcription):
- Mohammadi, Chapoy, Richon and Tohidi 2004, Ind. Eng. Chem. Res. 43, 7148: Table 8 (methane, 17 points) and Table 9
  (ethane, 5 points), 283 to 313 K, 0.5 to 3 MPa.
- Chapoy, Coquelet and Richon 2003, Fluid Phase Equilib. 214, 101, Table 4: the 8 methane rows near 1 MPa. The rows
  above 5 MPa are excluded (enhancement factor 0.52 to 0.99 at 283 to 298 K, where above 1 is expected: they look low,
  not proven wrong), and the hydrate-vapour rows are not VLE.

Checks against the owner session (WATER-KIJ-NOTES.md, last section): AAD and bias within 0.01 (Mohammadi); the
Chapoy mean deviation within 0.05 (printed to one decimal); every point solved.
*M4-0 (D96), 2026-11-16:* passes. Mohammadi methane AAD 1.73 %, bias -1.12 %; ethane 3.73 %, -3.27 %; Chapoy near
1 MPa mean -4.35 %.

**V044. Hydrate formation, sI and sII, [MSR88]** (M4-4, D97, D98, D122; THERMO-DESIGN 9 "Hydrate design"). A
consistency check, not independent validation: [MSR88] fitted data that include Deaton and Frost. PR with the database
k_ij; the water mode named in each point (D122). Case files from `validation/tools/make_cases_m4.py` (`v044`).
- **Blocking (D98, fixed before any engine run):** the hydrate-pressure AAD against Deaton and Frost 1946
  (`validation/literature/hydrate/deaton_frost_1946.csv`), liquid-water and ice branches, each within 2.0 percentage
  points of the owner session's [MSR88] result. Methane and propane pure, free water (as the session); ethane at
  97.1 % (CH4 0.8, C3H8 2.1), free water, against the session's method rerun at that composition (owner's ruling,
  D122; `validation/reference/hydrate_ethane_reference.py`, SRK: 4.29 %, 5.25 %).
- **Identities (blocking):** every point solves; |r| <= 1e-9 in RT at every result; at 0 C the liquid and ice references
  differ by the volume term alone (1e-12), which the footnote's dmu0(ice) = 0 fails.
- **Reported, not judged:** CO2 (rigorous), the methane binaries (free water), the 6 flagged propane rows of Table 5.
- **R13 Part 3** (HYSYS, Ng-Robinson): report-only, no tolerance (D122): `dt[i]` = engine - HYSYS in K; HYSYS's
  structure (Type II) checked report-only.
*D122, 2026-11-18:* passes. AAD (reference): methane 3.45 % (2.3), 5.12 % (3.7); ethane 5.19 % (4.29), 5.75 % (5.25);
propane 1.47 % (1.3), 4.54 % (5.0). Worst |r| 3.3e-14; branch step 5.8e-17. CO2 18.0 % (bias -18.0 %: PR dissolves
almost no CO2, M4-7); binaries: ethane 2.95 %, propane 7.47 %, isobutane 11.35 %, n-butane 2.57 %. R13 engine -
HYSYS: gas a +1.47 to +2.35 K, gas s -0.01 to +1.25 K, all sII.
*D123, 2026-11-18:* no term error. Known model limit: [MSR88] runs 0.4 to 1.2 K warm for sII methane-propane against
Deaton and Frost (up to 4.4 MPa). Gases A to L and R16 awaited for a report-only part.
*D124, 2026-11-18:* natural gases A to L (`validation/literature/hydrate/deaton_frost_1946_natural_gases.csv`), target
`flash.hydrate_t_data`, rigorous, report-only (identity checks only). Gases A to K, n-butane: AAD 0.59 K, bias -0.47 K,
flat with P up to 9.4 MPa; isobutane +1.97 K. Gas L report-only. Tolerance proposed, owner to rule.
*D127, 2026-11-18:* tolerance ruled: gases A to K (n-butane), per gas |bias| and AAD <= 1.0 K, blocking, on the
points the lumping rule leaves judged; awaiting R16.
*D136, 2026-11-21:* R16 received (`validation/hysys/2026-11-20-R16`); report-only cases `V044-hysys-r16-*` give
engine - measured, HYSYS - measured and engine - HYSYS per point. D127's 22 checks are live in
`V044-hysys-r16-natural-gases-a-to-k-n-butane.json` (`dtj_aad[g]`, `dtj_bias[g]`), judged set computed in the target
(lumping rule; HYSYS ice-first points judged). A, B, C, D, H, J, K pass; F, G, I known failures; E no judged points.

**V045. HYSYS's water alpha switch** (D104; blocking since D106). Tier: black-box, blocking (owner's ruling, D106):
|engine - HYSYS| <= 1.0 kJ/kgmole at every point, and max(delta) - min(delta) <= 0.3 kJ/kgmole (`h_delta_span`). Pure water at 20,000 kPa, liquid, 194
temperatures from 267 to 287 C (R12; R12b, 0.1 K steps from 275 to 285 C; R12c, 0.01 K steps from 277 to 278 C).
Engine: PR with HYSYS's constants, polynomial and offset (as V033) and `PR1980_HYSYS`, switch at sqrt(Tr) = 0.922
(`validation/reference/hysys_r12_cases.py`). Molar enthalpy within 1.0 kJ/kgmole of HYSYS. Away from the switch
engine - HYSYS is -0.62 to -0.45 (D102, unexplained), so HYSYS's digits cannot set the tolerance. A point on the
wrong side of the switch is about 488 off.
*D104, 2026-11-18:* passes, all 194: engine - HYSYS -0.623 to -0.454 kJ/kgmole on both sides of the switch. With
the old switch at 0.85 Tc, the five points 277.06 to 277.10 C would sit on the upper branch, about 488 off.
*D106, 2026-11-18:* blocking; passes, all 195 checks, span 0.1685.

**V046. Pure water at 10 kPa against HYSYS** (R14, D106; tolerances D107). Tier: black-box, blocking. Vapour:
|delta| <= 0.001 kJ/kgmole, span <= 0.002. Liquid: |delta| <= 1.5, span <= 0.01 (the liquid offset is HYSYS-side, D107). Two parts: liquid, 25 to 46.00 C (43 points); vapour, 46.01 to 290 C (489 points). Thinned
from R14's 26182 usable points to every 0.5 C plus the 46.00 / 46.01 C pair (`validation/reference/hysys_r14_cases.py`).
Same model as V045. Provisional check 1.0 kJ/kgmole, with `h_delta_*` reported per part.
*D106, 2026-11-18:* vapour passes (|delta| <= 0.001). The liquid is -1.37 on all 43 points, shown as non-blocking
failures: the offset is in the liquid departure.
*D107, 2026-11-18:* blocking; passes, all 534 checks (span: liquid 0.0032, vapour 0.0011). The liquid offset cannot
come from any PR a(T) consistent with HYSYS's own Psat (`validation/reference/hysys_water_consistency.py`).

**V047. Water dew-T round trip over the V042 points** (M4-3, D111; THERMO-DESIGN 9, D95). Tier: identity, blocking.
Four cases (methane, ethane, propane, n-butane; 531 points), PR with the database k_ij, rigorous.
- **Identity:** the dew T at P of the two-phase PT flash's own water fraction (as V042) returns T within 1e-6 K, and
  every point solves.
- **Printed, not checked:** the dew T at the measured water fraction against the measured T. These are the k_ij
  fit's own points, so this is consistency, not validation; no tolerance yet (owner).
*D111, 2026-11-18:* passes. Worst identity 5.9e-9 K. Data deviation (AAD, bias, worst, K): methane 1.09, +0.49,
6.30; ethane 1.77, +0.08, 9.46; propane 1.33, -0.08, 5.46; n-butane 3.39, +1.18, 28.0.
*D112:* the data deviation stays printed only until M4-7 (owner).

**V048. Water dew T and saturated water content against HYSYS R13** (M4-3, D111; D102). Tier: black-box, not
blocking: a test reference only (D25), and HYSYS uses its own k_ij. Placeholder tolerances 0.01 K and 0.1 %; the
owner sets the real ones. Four cases:
- part 1, the water dew T of gases a and s (12 each);
- part 2, the saturated water fraction (12 each).
Gas v is not a case: HYSYS gave its hydrocarbon dew point (D102).
*D111, 2026-11-18:* engine - HYSYS:
- dew T, gas a +0.006 to +0.672 K, gas s +0.11 to +2.86 K;
- content, gas a -2.81 to +0.09 %, gas s -11.9 to -0.40 %;
- every difference grows with P; 4 of the 48 checks are within the placeholders.
*D112, 2026-11-18 (owner's ruling):*
- gas a is blocking, dew T within 1 K and content within 3 %, and passes (worst +0.67 K, -2.81 %);
- gas s stays report-only until M4-7;
- the frost points moved +0.32 to +0.41 K (ice on the EOS liquid's basis).

**V050. IAPWS-IF97 verification tables** (M4-6, D125). Tier: exact, blocking. Target `thermo.if97`. The verification
values of IAPWS R7-97(2012): Tables 5 (Region 1), 15 (Region 2) and 18 (metastable vapour), v, h, u, s, cp, w at three
states each; Tables 7, 9, 24 and 29 (backward T(p,h), T(p,s)); the B23 and B2bc points. 82 checks, each to half a unit
of the last printed digit. Region 4 (Tables 35, 36) is V007.
*D125, 2026-11-18:* passes (82 of 82).

### HYSYS parity cases added 2026-11-13

**V031. Standard ideal liquid volume flow** (HYSYS, blocking). The V024 stream: overall 9042 bbl/d, vapour 8415,
liquid 626.9 (tolerance one unit in the last digit). The engine must reproduce them by volume-additive mixing of
each component's ideal liquid density: `V = n sum_i x_i M_i / rho_i`. Confirmed 2026-11-13 with HYSYS's own
molecular weights and Ideal Liq Densities (section 8.4: methane 299.39401, ethane 355.68301, propane 506.67801
kg/m3) and 1 bbl = 0.158987294928 m3: 9042.30, 8415.53 and 626.91 bbl/d (the 0.5 bbl/d on the vapour comes from
feeding the 4-figure phase flow and compositions). Case inputs: those densities and molecular weights. Also checked
here: phase fractions on the standard-liquid-volume basis 0.9307 / 0.06933 and on the mass basis 0.9137 / 0.08628;
actual volume flows 482.7 and 3.579 m3/h, actual-volume phase fractions 0.9926 / 0.007359.

**V032. Recorded for later milestones** (not blocking yet; values in section 8.2): lower and higher heating
values, molar and mass, for the overall stream and each phase; mass exergy 444.5 kJ/kg; liquid volume flow at
standard conditions. Each becomes blocking when the property is implemented.

### Cases added from HYSYS batch 1 (2026-11-13)

All references from section 8.4. All blocking and permanent (DECISIONS D18). Each is run in "HYSYS inputs" mode:
the case file gives HYSYS's own constants of section 8.4 (molecular weight, Tc, Pc, acentricity, k_ij, the
ideal-gas enthalpy polynomial and Enthalpy Basis Offset, ideal liquid density) as inputs, so the test compares
equations and algorithms, not databases. A second, non-blocking run with the engine's database reports the
difference that the data alone make. Tolerance: 1e-7 relative or one unit in the eighth significant figure,
whichever is larger, unless stated. Reason: 8 displayed figures; the typed inputs are exact. One systematic
difference is allowed for: HYSYS's gas constant is 8.31432 J/(mol K) (section 8.5), the engine's is 8.314462618
(1.7e-5 relative). Every quantity proportional to R (departures, the `-R ln P` term) may differ by that fraction, so
the tolerance on such a check is `1e-7 |value| + 2e-5 |R-proportional part|`, the part computed by the test.

Ideal-gas Cp from HYSYS's polynomial, for the input mode: `cp = (b + 2cT + 3dT^2 + 4eT^3 + 5fT^4) x MW`
kJ/(kgmole K), T in K; this is a polynomial of degree 4 in T, i.e. `CpIdealGas::Polynomial` of ARCHITECTURE 4.3
after dividing by R.

**V033. Ideal-gas enthalpy and Cp, six compounds** (R3, 1.000 kPa, 25 to 300 C every 5 C; methane from -100 C):
361 states, molar enthalpy and molar Cp. At 1 kPa the PR departure is below 0.2 J/mol for these compounds and is
included in the engine's value anyway. Activates: now (enthalpy basis settled, D22).
*Case files 2026-11-14 (D55):* `m2/V033-run1-*.json`, target `thermo.hysys_ideal_gas`, HYSYS inputs, all 361
states. Five compounds within 1e-7; nitrogen within 5e-7 of the mass-basis part (HYSYS uses a molecular weight of
about 28.01299 for its correlation, 3.7e-7 below the displayed value). Run 2 (engine database) not yet a case.

**V034. Ideal-gas entropy, six compounds** (same states as V033): molar entropy, with `EntropyDatum::HysysCompatible`
and the datum of section 8.5 given as case input (HYSYS's polynomial, g = 1 kJ/(kg K), 1 kPa). Active.
*Case files 2026-11-14 (D55):* `m2/V034-run1-*.json`; same result as V033 (nitrogen: the same factor).

**V035. Pressure dependence of the entropy** (R3 and R4, methane at 25 C, 1.000, 6.895, 100.0 and 1000 kPa):
differences `S(P1) - S(P2)` and `H(P1) - H(P2)`. Independent of the entropy datum, so it activates now.

**V036. Water with HYSYS's Peng-Robinson** (R5, saturated liquid and vapour, 25 to 300 C every 5 C): saturation
pressure, molar enthalpy, molar entropy, molar heat capacity, vapour mass density, liquid mass density (COSTALD).
Water alpha function of section 8.5 with its parameters as case inputs (A, B, switch at Tr = 0.85, m = 0.87865
above). Tolerances from what the reference calculation achieves: saturation pressure 5e-5 relative; enthalpy
5 kJ/kgmole; entropy 0.01 kJ/(kgmole K); Cp 0.02; vapour density 5e-5 relative; COSTALD saturated liquid density
1e-4 relative. Reason: the alpha constants are known to 7 figures and HYSYS applies density smoothing. Active.

**V037. Ideal liquid density** (R6; DECISIONS D26). Ethane, acetylene, CO2, H2S, N2O: the engine's COSTALD
saturated liquid density at 60 F against HYSYS; the difference is reported; tolerance set when the first engine
numbers exist (reference-equation values differ from HYSYS by +0.07, -1.09, +1.23 and +0.01 % for ethane, CO2,
H2S and N2O, so CO2 and H2S may not be inside a tight band). Methane, ethylene, nitrogen, oxygen, argon,
hydrogen, helium, carbon monoxide: owner-approved exception, the shipped values must equal HYSYS's exactly. The
five ordinary liquids
(propane 506.67801, n-butane 583.22302, n-hexane 662.66400, benzene 882.19000, water 997.98602 kg/m3) check the
engine's own COSTALD or Rackett calculation at 15.556 C (60 F); tolerance 0.5 % until H-1 establishes the
temperature and method HYSYS uses for this field.

## 6. Cases waiting for a number

| Case | What is needed | From |
|---|---|---|
| V006 (b) entropy, V034, V036 | HYSYS's entropy datum and water alpha function, derived from batch 1 | task H-1 |
| V026 | critical point of methane / n-butane 0.5 / 0.5 from published data (the reference script's value is filled, D79) | a published critical locus for the binary (owner's library) |

Any HYSYS value the owner reports becomes a permanent blocking check, recorded in section 8 with its date and
case. Default tolerance: one unit in the last digit HYSYS displayed.

## 7. Planned next cases (not specified yet)

Wet gas with C7+ pseudo-components (hypotheticals from NBP, SG, MW); separator liquid flashed to stock-tank
conditions; water with dissolved CO2 and H2S; sour gas (H2S and CO2 above 10 %) dew point and water content against
GPSA Section 20 data; heavy condensate retrograde dew points; hydrate formation temperatures against the
Munck et al. data set; transport properties against the reference correlations; each Flowstead benchmark 01 to 22
through `api.solve`.

**Planned transport cases, V052 to V061 (M5-0, D140; THERMO-DESIGN 12A).** Not active until built. Tolerances
as proposed, ruled 2026-11-21 (D141 Q8). "Reference values" for pure fluids are CoolProp values, version pinned
(D141 Q7); mixture data are measured, from papers the owner supplies.

**V052. IAPWS 2008 water viscosity, verification table** (M5-4, built, D145). Tier: exact, blocking. IAPWS R12-08
Table 4 (p. 8), the 11 states at the given T and density, Eq. (10) with mu2 = 1 (the industrial form, section 3);
tolerance half a unit of the 6th decimal (5e-7 uPa s). Table 5 (critical enhancement) needs IAPWS-95: not tested.
`validation/cases/m5/V052-*.json`, target `transport.water`.

**V053. IAPWS 2011 water thermal conductivity, verification tables** (M5-3a, **built, D146**). Tier: exact,
blocking. Huber et al. 2012 (J. Phys. Chem. Ref. Data 41, 033102, the published IAPWS 2011 paper; replaces R15-11)
Tables 7, 8, 12, 13 and 14 (industrial form, section 5); 88 checks at half a unit of the last printed digit, Table 14's
Region 3 rows as given-inputs checks with the inputs' rounding bound (D146 W2); Table 8's misprinted lambda-bar1 checked
against Table 14 (D146 W1). Region 3 and 5 states through the engine refused (D125). Pass, 88/88.

**V054. IAPWS 2014 water surface tension** (M5-4, built, D145). Tier: exact, blocking. IAPWS R1-76(2014) Table 1
column 4 (the equation's values, pp. 4-5), 0.01 to 370 C, 75 points; tolerance 0.005 mN/m. Target `transport.water`.

**V055. Chung gas viscosity, pure gases** (M5-1, **built, D143**). Methane, ethane, propane, n-butane, nitrogen, CO2,
H2S; 250 to 500 K by 25 K; 0.1 to 30 MPa, gas side below Tc (P < 0.95 Psat). Against CoolProp 8.0.0 (pinned,
`validation/reference/coolprop_gas_viscosity.py`), Chung fed the reference density. Blocking at [C88] Table III's AAD
per compound inside that table's T and P range; report-only outside it and with the engine's Peng-Robinson density.
Propane in range: known failure (D143). H2S: refused, Chung's dense-fluid term singular at its NSRDS-NBS 10 dipole
(D153 Q-D6), an identity check. Methane with water, ammonia or SO2 on either side of Chung's dense-term pole:
refused at fluid level, identity checks (D153); methane with 10 % water computed.

**V056. Gas viscosity, natural-gas mixtures** (M5-1, Chung and LGE; **built, D143**). Now: [LGE66] Tables 1 to 5,
115 measured points of four natural gases, each method fed the measured density
(`validation/literature/gas-viscosity/`); out-of-sample for Chung, in-sample for LGE Eqs. 6 to 9. Report-only, AAD
with and without three flagged points. Also Langelandsvik et al. 2007 (124 points) and Schley et al. 2004 (448 points),
out-of-sample for both methods (D143 follow-up): Chung blocking at [C88] Table VII's 9.19 % per paper; LGE blocking
at 2.69 % on the points where it raises no warning; the rest report-only.

**V057. LBC, oils and condensates** (M5-2, built, D144). `validation/cases/m5/V057-*`. (a) The reduced-density
polynomial against the [JST62] table of Eq. 8, exact tier, blocking at one unit of the last printed digit. (b) Pure
n-hexane, n-heptane, n-decane, toluene, 280 to 400 K, saturated and 10, 50 MPa, with the engine's COSTALD density,
against CoolProp 8.0.0: report-only (band: [LBC64]'s 16 % AAD). Measured oils and condensates: waiting for the C7+
split and pseudo-component Vc (M5A).

**V058. Pedersen corresponding states** (M5-2, built, D144). `validation/cases/m5/V058-*`. (a) Methane reference:
the BWR at [HMH75]'s critical point (1e-3, blocking); [HMH75] Eq. 1 at the Table 3 states against the table and
against CoolProp 8.0.0 (report-only); the database methane against the reference constants (report-only). (b) The
V057 pure liquids against CoolProp 8.0.0, report-only (bands: [P84] Table 2). (c) [PCS24] Table 10.7 measured
viscosities of the Tables 10.4 to 10.6 fluids, single-phase points, report-only (Westvik 1997 out-of-sample; the
others possibly in-sample). No printed numerical example of the mixture model exists in the sources in hand.

**V059. Thermal conductivity, Chung and Pedersen CS** (M5-3a, **built, D146**; report-only until M5-3b). The V055
gases and the V057 pure liquids against CoolProp 8.0.0 (`validation/reference/coolprop_conductivity.py`), Chung per
fluid against [C88] Table V's AAD (the D146 Q7 point set) and Pedersen CS on all points, both report-only (D146 split;
M5-3b sets the blocking gas and liquid limits). The Pedersen methane reference against [HMH75] Table 3: 95 to 160 K
blocking at HMH75's 5 % (pass), 165 to 190 K report-only (no critical term). Mixtures, report-only: Roder and Friend
1985 Table II zero-density values; Christensen and Fredenslund 1979 CO2 + methane (possibly in-sample for CS). NBSIR
85-3024 mixture tables: M5-3b. H2S: refused, a polar component (Chung's polar beta not in the engine, D153 Q-D12), an identity check.
*D167 (2026-12-23):* with the engine's density the mean error falls for n-hexane (10.0 to 4.7 %) and n-heptane (7.2 to 4.2 %) and rises for n-decane (7.6 to
14.0 %) and toluene (7.2 to 12.1 %). The rise is the conductivity method's own error, no longer hidden by a wrong density: with the reference density it is
10.9 to 14.8 % for n-decane and 10.8 to 11.0 % for toluene.

**V060. Macleod-Sugden / Weinaug-Katz surface tension** (M5-4, built, D145). Report-only. (a) Weinaug-Katz 1943
Table I (`validation/literature/weinaug-katz-1943/`), at the paper's own compositions and densities, 47 points against
the observed values, and the AAD above 50 F against the paper's 0.05 dyn/cm (target
`transport.surface_tension_binary`). The paper's printed calculations are not reproducible (D145 Q1), so there is no
1e-3 implementation check from it. (b) C1 to C10 and CO2 at saturation, Tr 0.5 to 0.95 (PR pressure, COSTALD liquid,
EOS vapour) against CoolProp 8.0.0 (target `transport.surface_tension_pure`); blocking at the reference's stated
uncertainty times 2 once read. (c) Stegemeier et al. 1962 methane / n-decane, Table 1 (smoothed), 52 points at 100 to
190 F, through the engine's own flash (target `transport.surface_tension_flash`): report-only, the paper states no
uncertainty; AAD and bias per isotherm (D145 follow-up).

**V061. Transport consistency** (M5-1 to M5-4; the gas-viscosity part built, D143; the conductivity part built, D146:
Chung and Pedersen CS identities blocking, the vapour / liquid conductivity jump report-only). Tier: identity, blocking. For random compositions as section 12 of
THERMO-DESIGN: pure-component limit (1e-9 relative, with the 12.7 extrapolation); component-order invariance
(1e-12); dilute-gas limit of Chung equal to [C84] at 1 Pa (1e-6); LBC and Pedersen CS gas and liquid values meet
at a mixture critical point (1e-6 relative); Pedersen CS on methane equals the methane reference correlation
(1e-12); surface tension tends to zero as the two phases' densities meet; every value positive and finite.

**V062. Distillation-curve interconversion** (M5A-1, built, D151). Tier exact, blocking at 0.10 C (Q-C8: the book
truncates as often as it rounds; worst 0.09 C). Riazi (2005)'s own calculated columns: Table 3.8 (D86 to TBP, both
methods), Table 3.10 (D2887 to TBP, Daubert direct and Riazi-Daubert via D86), Example 3.4 D86(50) = 166.3 C (the
Table 3.5 misprint, Q-C1), Table 3.12 (D2887 to D86, both methods), Table 3.13 (D1160 to TBP at 10 and 760 mmHg),
Eq. 3.35 at the printed parameters of Table 3.14 sets A-D (target `assay.interconvert`, `assay.riazi_curve`).
V062b, report-only: the same tables' measured columns (API data the methods were fitted on, not out of sample) and
the Eq. 3.36 regression at the printed integer To.

**V063. Working curve and end extrapolation** (M5A-1, built, D151). Blocking: the working curve reproduces every
point of eleven published curves (Tables 3.6, 3.8, 3.10, 3.12, 3.13, 3.14) to 1e-9 K and never falls on a 0.01 %
grid, as given and with the Eq. 3.35 ends option; the six degenerate leave-one-out fits are refused. Report-only:
the leave-one-out deviations of the ends option (worst 58.5 K low, 45.1 K high: the reason the ends are not adopted
by default, Q-C11), Table 3.14 fits on 10/30/50, 30/50/70 and 30-70 % (not blind, Q-C12), and Daubert 1994 against
Riazi-Daubert 1986 on Tables 3.6 and 3.8 (Q-A3).

**V064. Cutting identities** (M5A-2, built, D154). Tier identity, blocking. Synthetic TBP curves (crude, kerosene,
residue; volume, mass and mole bases; light ends in and beside the curve), cut into 2, 5, 10, 25 and 50 pseudo-
components: fractions sum to 1 on every basis (1e-12); the cuts and light ends reproduce the bulk SG (Q-A9, 1e-12);
equal TBP widths (1e-8 K); every cut Tb inside its range (Q-A8); N cuts asked, N given; the first cut starts at the
light ends' share (3.6); VABP the same for every N (the cut Tb are volume averages). MeABP's change with N is an
output without a check.

**V065. Pedersen plus-fraction split** (M5A-3, built, D152). Tier: consistency, blocking. The Table 5.4 condensate
split from C20+ to C80 with SRK (`characterisation.fluid`) against [PCS24] Table 5.8 (pp. 139-140): mol %, M,
density, Tc, Pc, omega, C7 to C80. Tolerance one unit of the last printed digit (D152 Q-B2: the book's own table is
inconsistent at the half-digit level); the misprints of `validation/fluids/README.md` are excluded with their
reasons. SCN molar masses by Table 2.3 to C45, Eq. 5.22 above (Q-B1).

**V066. Equal-weight lumping** (M5A-3, built, D152). Tier: consistency, blocking. The same fluid lumped into three
groups against [PCS24] Table 5.9 (p. 141): mol %, wt %, M, Tc, Pc, omega of every component and group; an SCN joins
the group in which its cumulative weight starts (Q-B3).

**V067. Mixing and weaving** (M5A-3, built, D152). Tier: consistency and identity, blocking. The gas of Table 5.11
(C10+) and the oil of Table 3.6 (C20+), each characterised and lumped, and their 50/50 weave, against [PCS24] Table
5.12 (p. 145). Identities (`characterisation.blend_identities`): the weave equals the two characterised fluids
scaled; a fluid mixed with itself equals the fluid; the SCN moles of a mix are conserved; mixed and weaved blends
have the same molar mass. Table 5.12 is a weave; the book prints no mixed example (Eqs. 5.41-5.43).

**V068. Characterised fluids in use** (M5A-4, built, D156). The gas condensate of [PCS24] Table 5.4 through
`characterizeFluid` (SRK and PR, C80 and three groups) and the Hondo Monterey crude of [R05] Table 4.3 through
`assay` (PR), each as flowsheet hypotheticals. Blocking identities (`fluids.identities`): PT -> PH -> PS round
trips (T within 1e-8 K, phase fractions 1e-10); every envelope point a saturation point (incipient tm 1e-9) with
no negative trial on the stable side; Hondo's envelope critical point against Heidemann-Khalil (V026 tolerance);
the Q-A17 basis identity on assay cuts (duty and split identical on the formation and IdealGas298 bases). The
characterised fluids take Pedersen et al.'s k_ij (D156, option (a)): the Table 5.4 envelopes close (blocking; PR
C80 since D159); points the tracer flags as
three-phase are counted (`n_three_phase`), not tested. Under the engine's D63 k_ij the dew line stayed open to 1 GPa
(D156 Q-H1). Transport (`fluids.transport`): every property, phase and method counted
as computed, warned or refused with its reason (blocking counts, D156 Q-H3); no value non-finite or non-positive.
Lumped against unlumped (`fluids.lumping`, the V067 fluids; D156 Q-H2): on flash-refined saturation temperatures, the cold or
bubble branch within 1.5 x the measured max per fluid (blocking, accuracy; points flagged three-phase counted, not
tested; each tested point bracketed by the stability test), the hot dew branch a regression lock on the measured lumping
effect (not an accuracy claim), and each hot dew point bracketed (blocking).

**V070. PNA, Riazi and Daubert 1986** (M5A-4, built, D156). Table I's 84 light fractions transcribed from the page
images (`validation/literature/riazi-daubert-1986/`). Eqs. 15-16 reproduce Table III's averages within 0.05 vol %
(blocking; consistency on the paper's own fitting bank, not out-of-sample validation, D156 Q-G10); maxima to the
printed digit except A max (known failure: the paper's maxima leave out rows, D156 Q-H5). [R05] Example 3.16
through the engine's PNA route (exact to the printed digits). The 1980 bank: report-only. PNA above M 200 stays
refused.

**V071. A stream's distillation curves** (M5A-5, built, D157). Closed curves (synthetic crude on the three bases and
with light ends, synthetic kerosene, [R05] Table 3.14 gas-oil D86, Table 4.3 Arabian Light and Hondo) cut into 5, 10, 20
and 40 pseudo-components and rebuilt from the composition (`assay.stream_round_trip`). Blocking: interior error
at most 0.5 of the cut's TBP width and end cuts at most 1.0 (criteria ruled before any run, not proven bounds;
measured 0.17 and 0.17); the interior error falls at every step; every cut's Tb returned (1e-9 K); the curve never falls;
volume, mass and mole curves agree at the same place; component order changes no bit; D86 inside the propagated band (a
loose check: 9 % of it is used; measured at most 1.6 K on the kerosene, 3.2 K on the gas oil, 7.5 K on Arabian Light and 14.0 K on the synthetic crude,
each locked at 1.5 times that value: a regression lock, not an accuracy claim). Inversions of D86,
D2887 and D1160 on Tables 3.6, 3.8, 3.10, 3.13, 3.14 (1e-9 K, blocking); one- and two-compound plateaus (exact,
blocking). Open crudes of Table 4.3 below their residue, at the same bands (blocking; added after the closed curves
had run, so not blind; measured 0.22 and 0.17). Report-only: measured TBP to D86 (AAD 8.4 K Table 3.6, 2.8 K Table 3.8) and D2887
(2.9 K, Table 3.10); Arabian Light and Hondo at printed boundaries withheld from the cuts (within 10.8 and 6.1 K); grid
points left out at end-span limits of 50, 100 and 150 K. Gap warning (`assay.stream_gap`, blocking): given, naming both
neighbours, for a naphtha blended with a residue; absent when the range between them is filled.

**V072. The envelope across its critical point** (D159). Tier: identity; target `fluids.critical_step`. Five characterised
fluids: Table 5.4 PR C80 and the V067 gas PR unlumped (stepped across after a stall), the V067 gas SRK unlumped (no
critical point), Table 5.4 SRK and PR in three groups (ordinary crossings).
- Every line comes back to p_min by the normal rule; every point, on both sides, solves the equations within 1e-10
  (evaluated again in the case); every point off its lowest-Gibbs root is flagged.
- Stepped critical points against the traced crossing: 2.0e-5 K, 9.6 Pa (C80: 176.12357 K, 2654.823 kPa) and 3.3e-6 K,
  1.2 Pa (gas: 183.76485 K, 1616.164 kPa, metastable); limits 0.05 K and 0.5 kPa, V026's.
- `critical_step` halved and doubled: the same critical point within 1e-6 K and 0.1 Pa.
- The stability limit, scanned at 181 volumes without the envelope, has the same critical points, and none for the gas
  SRK, whose largest |ln K| never falls below 7.0.
- Tangent plane distance of the incipient phase, both phases on the line's root, 0.01 and 0.1 K either side of the line at
  two points on each side of the crossing: positive outside, negative inside, 16 of 16.
- Ordinary crossings against Heidemann-Khalil (D161): 4.0e-5 K, 10.0 Pa (SRK) and 2.7e-6 K, 0.9 Pa (PR; 2.02 kPa with
  the interpolation used before).

**V077. Viscosity and conductivity of dense fluids** (D171). Target `transport.dense_fluid`, generator `validation/tools/make_cases_d171.py`; every state goes through the API, PR and SRK.
- Blocking, limits fixed before any result: carbon dioxide and ethane, 12 states each on both sides of the critical temperature, against CoolProp 8.0.0: viscosity 9.19 % (the limit of
  V056), conductivity 8.93 % (that of V059's Pedersen part); 31 points of Lee et al. 1966 denser than the EOS critical volume: viscosity 9.19 %. Results: carbon dioxide 5.8 and 5.1 %, conductivity
  4.7 and 5.4 %; ethane 0.9 and 1.4 %, 3.0 and 3.5 %; Lee 1.9 and 2.2 % (2.5 and 2.2 before D169 part 2).
- Reported: carbon dioxide with 5 % nitrogen, methane + n-hexane from 440 to 500 K, a rich gas; 20 states.

**A density that is replaced is a failure** (D173). When a density method fails, the engine reports the EOS volume with a warning; the harness counts these and fails every check of the
case, unless its file says `"expectsDensityFallback": true`, and then fails it when there is none.

**V075. Densities of dense phases** (D167).
- Target `density.hysys`: HYSYS's densities on 573 points of R18, PR, with its constants as inputs. Blocking, 0.05 %: `costaldHysys` everywhere and the
  default up to Tr_m 0.95 (largest difference 0.040 %). Reported: the default above 0.95 (RMS 2.4 to 4.5 % by set, largest 8.4 %; D167 says why).
- Target `density.mixture`: 69 measured points of 12 systems (methane, ethane, CO2 and H2S with propane to n-eicosane) and 17 densities of methane + n-decane at
  its bubble pressure (derived from measured isotherms, 39 to 189 bar of extrapolation), PR and SRK, against the default; data and sources in
  `validation/literature/mixture-density/`. Blocking: the RMS error at most 1.5 times the one measured when the method was built (0.4 to 7.4 %), a
  regression lock and not an accuracy claim. With D169 part 2 also ten mixtures with ethanol, methanol,
  amines or propylene glycol (60 points), hydrogen and helium. Reported: bias, largest error, and the same of `costaldHysys`.

**V073. Heavy-oil liquid viscosity** (D162, built). `validation/cases/m5/V073-*`, targets
`transport.heavy_oil_viscosity` and `transport.heavy_oil_stabilised`, generator
`validation/reference/v073_heavy_oil_cases.py`; transcriptions in `validation/literature/` (`lindeloff-2004`,
`ronningsen-1993`, `pedersen-2024`, `riazi-2005`, `eccc-2021`). Every case scores both published forms by name, so no accuracy output depends on
the default; `default_gives_a_value` says where the default (Lindeloff 2004 from API 20 up) answers. Accuracy checks are report-only and their misses are shown; the regression locks (viscosity, T0, weight, Mn) are
blocking and claim no accuracy. Blocking unit tests: the equations by hand, continuity, warnings, refusals, and [R93]
Table V's statistics from its Table I.

| evidence, RMS factor (bias) | fluids | form of 2024 | form of 2004 |
|---|---|---|---|
| [R93] Table I, the base equation's own data: consistency only | 34 | 1.40 (1.12) | 1.23 (0.89) |
| [R93] oils 36 to 38 | 3 | 1.40 (1.15) | 1.22 (0.88) |
| seven crudes of [R05] Table 4.3, oils of PCS24 Tables 10.6, 11.17 | 9 | 2.70 (1.52) | 3.22 (0.82) |
| three residues of [R05] Table 4.3 with Mn below 533 | 3 | 9.2 (8.7) | 3.0 (2.8) |
| ten residues above 533, where the engine refuses (the correlation alone) | 10 | 36 (10) | 14 (1.5) |
| ADIOS crudes at 30 C and above, API 20 and above (statistics only, D162) | 138 | 2.60 (1.36) | 2.26 (0.87) |
| the same, API below 20 | 16 | 5.6 (0.29) | 11.1 (0.12) |
| Lindeloff et al. 2004, eight oils, 129 points: development data | 8 | 1.59 | 2.35 |

- Weak points: Kuwait, Fereidoon, Boscan and three residues are one cut of estimated molar mass; Brent's two printed values
  contradict each other (the 30 C one is not compared); [R93] oil 35 is left out (its printed MW contradicts its figures).
- Hondo at 300 K and 350 K beside HYSYS (report-only): form of 2024 224 and 24.6, of 2004 84 and 13, HYSYS 44.2 and 11.3 mPa s.
  HYSYS is no measurement, and there is none at 300 K; at 60 F the crude was measured at 969 mPa s (412 and 141).

**V074. Density of phases with pseudo-components** (D164). Blocking: an assay's liquid at 60 F and 1 atm has the SG it was
given (1e-6; PR, PR78, SRK). Blocking locks at 1.5 times the first measured error, no accuracy claim: five jet fuels of
NISTIR 6659, 270 to 470 K and to 40 MPa (AAD 0.5 to 0.7 %, max 1.6 %); the [PCS24] Table 3.13 live oil (AAD 0.8 % PR and
SRK) and Table 3.9 gas condensate (3.1 % PR, 0.8 % SRK); a naphtha of the API TDB 1966 at 183 and 260 C (max 2.7 %); 53
Canadian crudes from their density at 15 C against 0 C (RMS 1.9 kg/m3). **Known limit**, smaller since D167 (4.3 % PR, 3.9 % SRK at most): density steps when
a pseudo-component goes from a trace to nothing, by up to 7.3 % (PR) and 7.5 % (SRK) up to Tr 0.89 (before D164: 10.5 and
19.6 %), and 8.5 and 20.2 % at Tr 0.92 to 1.05 (before: 3.3 and 8.7 %); warned below 10 mass % of pseudo-components.

**V076. Petroleum liquid viscosity cut by cut** (D166, built). `validation/cases/m5/V076-*`, target `transport.petroleum_viscosity`, generator
`validation/reference/v076_petroleum_cases.py`: the oils of V073, five live reservoir fluids and two jet fuels through the default method and `pedersenCsTwu1985`; accuracy report-only, locks blocking. Unit tests, blocking:
[T85]'s worked example, Brent's residue from its cuts, pure liquids against [R05] Table 8.2 (average 2.4 %, limit 6.8 %), no rise with T or dissolved gas,
no fall with pressure, the hand-overs by composition without a step, warnings. The scores on ADIOS are in D166, by `validation/reference/v076_cut_scoring.py`.

**V085 to V093. Ethylene, diethylene, triethylene and propylene glycol** (D180, built). `validation/cases/m5/V085-*` to `V093-*`, target `flash.glycols` (new: each measured quantity through the package a user gets by default), generator
`validation/tools/make_cases_d180.py`, data `validation/literature/glycols/`. A limit fixed before scoring that is met blocks; a failed one stays as a check that fails without blocking, with a second, blocking check that the error does not grow.
V085 vapour pressure and heat of vaporisation (failed: ethylene glycol 19.7 %, triethylene glycol below 1 kPa 78 %); V086 ethylene glycol + water; V087 diethylene glycol + water, one paper; V088 water in two natural gases dried by triethylene glycol, measured (the main test of drying: 8.2 and 11.2 %, the second above the limit of 10; with 1 mass % water 18 and 29 % too dry), and triethylene glycol + water (failed: bubble temperature 1.76 K, water activity
0.024); V089 propylene glycol + water; V090 density, pure to 1000 bar and with water (all limits met); V091 liquid heat capacity (failed: ethylene glycol with water 5.5 %, triethylene glycol 10.5 and 10.0 %); V092 gases in glycols, and water in methane above aqueous ethylene glycol (failed: 11.5 %, limit 10); V093 viscosity.
V086 to V089 also hold 864 states each in which the pair must be one liquid. V094 is kept for diethanolamine. In `crates/flash/tests/glycols.rs`: diethylene glycol's alpha, enthalpy, entropy and Cp across Tc, the warnings, the k_ij.

**V100 to V102, and V031 through `solve`. The contract of a solve** (D191, built). `validation/cases/m6/`, targets `api.*`, generator `validation/reference/m6_1a_cases.py`.
- V100: three recorded results and four flowsheets of the app through the contract's types and back: nothing lost, numbers to 1e-14. Blocking.
- V101 (a): 136 fields, one at a time: a message, `invalid`, or a number that moves; blocking. (b): benchmark 17; its water density **fails**: 1007.33 against 997.0 kg/m3, +1.04 %, limit 0.5 %. The value follows HYSYS (1007.307, section 8); not blocking until the owner decides.
  (c): the stream keys on 17 states, one to three phases, free water, 20 components, pure fluids, steam: a number or a reason, phases against overall 1e-12, every bubble and dew point checked by PT flashes beside it; blocking.
- V102 (a): benchmark 18, all four references pass: boiling point 447.225 K (447.3, limit 1 K), 733.28 kg/m3 at 60 F (733.3, 1 %), vapour fraction 3.6e-5 and liquid density 1.1 kg/m3 from database n-decane (0.015, 10). (b): five hypotheticals that lack different values: 32 estimates named, no bit moves when they are typed in. Blocking.
- V031 through `solve`, against HYSYS, limit 0.5 % fixed beforehand: stream -0.08 %, vapour -0.03 %, liquid **-0.76 %: fails**. About 0.6 of it is the liquid fraction of the flash with database constants (0.0539 against 0.0542, V024 run 2). Not blocking.

**V103, V104. The fluid interface** (D192, built). `validation/cases/m6/`, targets `fluid.*` (`crates/validation/src/m6/fluid.rs`), generator `validation/reference/m6_1b_cases.py`. V103 is IF97, V104 the cubic packages. All blocking.
- (a) Nine requests with feeds by all five specifications and valves; every number of their results as **main 283bdee** gave it, stored as hexadecimal bits: none may move, in no bit. A refusal is recorded too: P-VF of a three-phase fluid, and the valve on a fluid without a heat capacity.
- (b) States through `Fluid` and by the functions of `fs-flash` and IF97 themselves: the same bits, and a refusal in the same words.
- (c) The valve: component flows (exact), enthalpy (2e-7, docs/M6-DESIGN.md 5.3), no pressure drop (1e-6 K), two in series against one, zero flow, and dT/dP over a small drop against the Joule-Thomson coefficient of the equation (0.1 %). Limits fixed before the first run.

**V220, V221. The equation of state a request gets** (D233, built). `validation/cases/m6/`, generator `validation/reference/d233_cases.py`, targets `api.solve` and `api.equilibrium` (new: the phases that `solve` reports, judged by fugacities, Gibbs energy and a new phase of each pure compound). Blocking.
- V220: boiling points of diethylene glycol, pure (limit 2.5 K) and with water (2 K), against measurement: they need its alpha constant (D180).
- V221: three streams of gas, oil and liquid water: they need the trial phase of pure water (THERMO-DESIGN 7.2 item 4).
- V222 (D234): (a) to (c) an oil in triethylene glycol, in methanol, and with gas over ethylene glycol; (d) n-hexane in ethylene glycol against measurement, report only.
- V223 (D234): five streams of glycol or water with crude oil whose flash ended in an error; cuts in `validation/reference/d234_crudes.json`.

**V081 to V084. Viscosity of solvents and their solutions** (D179, built). `validation/cases/m5/V081-*` to `V084-*`, target `transport.solution_viscosity` (new: the method on a phase of the measured composition, without a flash), generator
`validation/tools/make_cases_d179.py`; 320 measured points in `validation/literature/solution-viscosity`, evenly spaced parts of the points of D179 and **part of its fit: regression checks, not independent tests**. Blocking: every point has a value; the mean error (limit 5 % for
five solvents with water and pure sulfolane, 10 % for monoethanolamine with carbon dioxide and for two solvents with water, to which nothing was fitted); the share of points beyond 10 or 20 % (limit 10 %); cold aqueous methanol against Melinder's correlation as CoolProp 8.0.0 has it (10 %);
five solutions without a tested method have no value. **Failed, not blocking:** monoethanolamine has 7 of 48 points beyond 10 % (limit 4.8). Unit tests, blocking, on x86_64 and wasm32: independent values, both ends exact, order and zero amounts, one solvent split in two, the joints, the ends
of the ranges, traces, acid gas, falling with temperature on the whole range, the same bits. Through the API: `crates/api/tests/solvents_traces.rs`.

**V080. Tensions with nitrogen; water against gas and oil** (D178, built). `validation/cases/m5/V080-*`, targets `transport.water_tension` (new, through `api.solve`), `transport.surface_tension_pure` and `_flash`; generator
`validation/tools/make_cases_d178.py`; 96 measured points of NIST ThermoML in `validation/literature/tension-thermoml`, evenly spaced parts of the points scored in D178. Blocking: the mean error against water of methane, hydrocarbon liquids, carbon dioxide,
nitrogen and hydrogen, and carbon dioxide + nitrogen (limit 10 %, fixed before scoring); at most 5 % of points beyond 20 %; pure nitrogen within 10 % of CoolProp; regression locks for methane, ethane and n-decane with nitrogen; the conductivity of n-hexane and n-decane with carbon dioxide (nine points of Kian and Scurto 2017, limit 5 %). **Failed, not blocking:** carbon dioxide has 2 of
20 points beyond 20 % (limit 1; on all 460 points 8 %, limit 5).

**V079. Solvents and traces** (D177, built). `validation/cases/m5/V079-*`, target `transport.dense_fluid`, generator `validation/tools/make_cases_d177.py`, which also writes two parts of V062 (the API's D86 example with ends; the D1160 0 % point
against the API's chart). Counts of the states that have a viscosity and a conductivity, blocking: gases and liquids with traces of H2S, water, He, CO2 and N2, the same above the limits, and methanol, monoethanolamine and their solutions, which have a viscosity since D179. No accuracy claim.

**V078. Measured viscosities of an assay** (D176, built). `validation/cases/m5a/V078-*`, target `assay.measured_viscosity`, generator `validation/reference/v078_measured_viscosity_cases.py`: Canadian crudes with viscosities at 0 and 15 C, each point
from the other through `assay` and `solve`. Blocking: used points returned to 1e-9, viscosity falling from 250 to 700 K; accuracy below API 20 (1.16, limit 1.68). **Failed, not blocking:** accuracy for API 20 and above (1.78, limit 1.29; worst 3.27, limit 2), where 0 C is near the wax; EC00647 is report-only (11). Tests:
`crates/api/tests/measured_viscosity.rs` (streams, blends, dilution, range, contradictions, JSON text).

**V064, blend part** (M5A-4, D156). `fluids.blend` on Arabian Light and Hondo Monterey ([R05] Table 4.3): a blend
of one is the assay; a blend with itself is the assay within 1e-12; the two on the volume, mass and mole bases
conserve fractions (1e-13), bulk SG and MW (round-off) with cuts rising inside their slices.

**V069. Published crude assays** (M5A-2, built, D154). [R05] Table 4.3 (pp. 157-159), transcribed to
`validation/literature/riazi-2005/riazi-2005-table-4.3-crude-assays.csv`. Six of seven crudes; Pennington is
excluded: its printed yields sum to 100.0 % with no yield for 300-340 F, so no rising curve passes through them.
Each crude's TBP is rebuilt from the cumulative volume yields of its non-overlapping ranges, started at the
printed first temperature (Arabian Light, Hondo 68 F; Boscan 82 F) or at the heaviest light end (Brent, Kuwait,
Fereidoon; D154 Q-E2 (a)), and cut at the table's own boundaries. Open crudes end in a residue lump at its printed
SG (D154 Q-E1 (a)); Kuwait's residue is 680 F+ (gas oil plus the VEFV 1000 F+ residuum, SG by volume): the VEFV cut
point is an EFV temperature and never enters the TBP curve. Arabian Light and Hondo close at 1500 F.
- Blocking: fractions sum to 1 and the bulk SG is reproduced (1e-12); the table's own overlapping sums (Brent
  350 C+, by volume and by mass; Arabian Light and Hondo 650-1500 F) within the printed rounding.
- Report-only, with a check: the residue Tb rule (the cuts' Watson K at a range's printed SG) against the range's
  volume-average Tb on the measured curve, for the ranges closed at 1500 F: Arabian Light +19.0 to +45.2 K, Hondo
  -3.3 to +12.7 K, inside the warning's -14 to +54 K band.
- Report-only, outputs without a check (hash-carried): each range's one-Kw SG against the printed SG (Brent
  -1.9 to +2.6 %, Arabian Light -1.5 to +0.2 %, Hondo -0.7 to +0.4 %, Boscan -1.2 to -0.4 %; the first cut of a
  curve started at a light end is worst: Kuwait +6.1 %, Fereidoon +6.3 %); the one Kw against Fereidoon's printed
  Kw per range (-0.66 to +0.32: Kw falls from 12.72 to 11.74 across the cuts, one Kw cannot follow it); the closure
  of the printed yields (Brent -3.4 % without its light ends, which are printed by mass only; Fereidoon +4.05 %,
  a data inconsistency); the curve's bulk SG against the whole crude's (+0.6 to +1.1 %: the light ends are in the
  whole crude, and no light-end composition is printed); the residue Tb (894 to 910 K); the one Kw solved for the
  cuts (11.40 to 12.06) and the bulk Kw by MeABP (11.09 to 11.60: MeABP lies below the volume-average Tb of a
  wide-boiling crude).
- No assay prints both light ends and an IBP temperature, so the Q-E2 start rule has no published comparison here.

**Stored test fluid (D69).** Pedersen et al. (2024) Table 5.4, North Sea gas condensate:
`validation/fluids/pedersen-2024-table-5.4.csv` (mol %; M and density at 15 C for C7 to C20+; sum 100.000, tested).
Used now by `crates/thermo/tests/c7plus.rs`, where every check is an identity, not a reference value. Pedersen Eqs.
5.1 to 5.5 run on each C7+ fraction and must give Tc and omega rising and Pc falling with M; the owner's C7 values
(not published) catch coding slips. The Eq. 5.6 and 5.9 shifts must reproduce the densities at 15 C and, by Eq. 5.7,
at 80 C to 1e-13. The temperature-dependent shift must stay consistent with S, v, Cp, Cv, the Joule-Thomson
coefficient and the speed of sound. The split itself is V065 (D152); a phase-behaviour case on this fluid is V068 (M5A-4).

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

### 8.3 What these values say about HYSYS's basis (first analysis, 4-figure data)

Superseded in part by section 8.5 (batch 1, 8 figures): the enthalpy conclusion and the water alpha function
were confirmed; hypothesis H1 about the entropy (1 psia) was wrong and is replaced there.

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
### 8.4 Received 2026-11-13: batch 1 (HYSYS_REQUESTS R0 to R6)

Aspen HYSYS V15 (41.0.0.842), Peng-Robinson, Package Type HYSYS, HYSYS Databanks, default options, displayed to 8
significant figures. Raw files exactly as received: `validation/hysys/2026-11-13-batch1/raw/` (checksums in that
folder's README). Every value, traced to its file and row: `validation/hysys/2026-11-13-batch1/points.csv`, made by
`validation/reference/hysys_normalise.py`. The tables below are generated from that file. Values are test
references and test inputs only, never engine constants (DECISIONS D21, D25).


#### R0. Settings

| Setting | HYSYS |
|---|---|
| HYSYS version | Aspen HYSYS V15 (41.0.0.842) |
| Fluid package name (as shown) | Basis-1: Peng-Robinson (Package Type: HYSYS; Component List - 1 [HYSYS Databanks]) |
| Enthalpy method option | Property Package EOS |
| Density method option (COSTALD or EOS density) | Costald (Order Liquid Phases by Selected Density Method: on; Smooth Liquid Density: on; Pressure Correction: Chueh-Prausnitz Eq.) |
| Peng-Robinson options shown (e.g. HYSYS / Standard, volume translation) | Peng-Robinson Options: HYSYS; EOS Solution Methods: Cubic EOS Analytical Method; Phase Identification: Default; Dense Phase Tuning: Default (factor 1.0); Modify Tc, Pc for H2, He: Modify Tc, Pc for H2, He; Viscosity: HYSYS Viscosity; Surface Tension: HYSYS Method; Thermal Conductivity: API 12A3.2-1 Method; kij unavailable from library: Estimate HC-HC / Set Non HC-HC to 0.0 |
| Number format used for this batch (significant figures) | 8 significant figures (as displayed) |

#### R1. Component constants (case inputs for V024 run 1; enthalpy and Gibbs coefficients for task H-1)

Gibbs free energy: `G = a + bT + cT^2 + dT^3 + eT^4`, G in kJ/kgmole, T in K, valid 25 to 426.85 C. Antoine: `ln(P/kPa) = a + b/(T + c) + d ln T + e T^f`, T in K. Enthalpy: mass ideal-gas enthalpy from 0 K, `H = a + bT + cT^2 + dT^3 + eT^4 + fT^5`, kJ/kg, T in K.

| Property | Unit | Methane | Ethane | Propane | H2O | Nitrogen | CO2 |
|---|---|---|---|---|---|---|---|
| Molecular weight | kg/kgmole | 16.042900 | 30.069901 | 44.097000 | 18.015100 | 28.013000 | 44.009701 |
| Critical temperature | C | -82.450995 | 32.278009 | 96.748010 | 374.14901 | -146.95600 | 30.950006 |
| Critical pressure | kPa | 4640.6802 | 4883.8501 | 4256.6602 | 22120.000 | 3394.3701 | 7370.0000 |
| Acentricity | - | 1.1498400e-002 | 9.8600000e-002 | 0.15240000 | 0.34400001 | 3.9999802e-002 | 0.23894000 |
| Heat of formation (25 C) | kJ/kgmole | -74900.000 | -84738.000 | -103890.00 | -241814.00 | 0.00000000 | -393790.00 |
| Ideal gas enthalpy coefficient a | as shown | -1.29800e+01 | -1.76750e+00 | 3.94889e+01 | -5.72960e+00 | 2.88863e+00 | 1.25255e-09 |
| Ideal gas enthalpy coefficient b | as shown | 2.36459e+00 | 1.14290e+00 | 3.95000e-01 | 1.91450e+00 | 9.82747e-01 | 6.18139e-01 |
| Ideal gas enthalpy coefficient c | as shown | -2.13247e-03 | -3.23600e-04 | 2.11409e-03 | -3.95740e-04 | 9.71424e-05 | 4.84485e-04 |
| Ideal gas enthalpy coefficient d | as shown | 5.66180e-06 | 4.24310e-06 | 3.96486e-07 | 8.76206e-07 | -4.15795e-10 | -1.49353e-07 |
| Ideal gas enthalpy coefficient e | as shown | -3.72476e-09 | -3.39316e-09 | -6.67176e-10 | -4.95055e-10 | -3.65548e-12 | 2.29050e-11 |
| Ideal gas enthalpy coefficient f | as shown | 8.60896e-13 | 8.82096e-13 | 1.67936e-13 | 1.03846e-13 | 4.05013e-16 | -1.37045e-15 |
| Entropy coefficient g (if shown) | as shown | 1.00000e+00 | 1.00000e+00 | 1.00000e+00 | 1.00000e+00 | 1.00000e+00 | 1.00000e+00 |
| Units of the enthalpy correlation (H and T) | text | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 | Mass vapour enthalpy, ideal gas @ 0 K: H = a + bT + cT^2 + dT^3 + eT^4 + fT^5, H in kJ/kg, T in K; g = entropy coeff (default 1.0); h, i, j shown as 0 |
| Correlation minimum temperature | C | -270.00 | -270.00 | -270.00 | -270.00 | -270.00 | -270.00 |
| Correlation maximum temperature | C | 5000.00 | 5000.00 | 5000.00 | 5000.00 | 5000.00 | 5000.00 |
| Normal boiling point | C | -161.52500 | -88.599997 | -42.101996 | 99.998010 | -195.80020 | -78.551993 |
| Critical volume | m3/kgmole | 9.8999903e-002 | 0.14800000 | 0.20000000 | 5.7100002e-002 | 9.0000004e-002 | 9.3900003e-002 |
| Heat of combustion (25 C) | kJ/kgmole | -802703.00 | -1428510.0 | -2044970.0 | 0.00000000 | 0.00000000 | 0.00000000 |
| Enthalpy Basis Offset | kJ/kgmole | -84928.625 | -96704.162 | -119360.05 | -251712.49 | -8529.7038 | -403629.91 |
| COSTALD (SRK) acentricity | - | 0.00740 | 0.09830 | 0.15320 | -0.65442 | 0.03580 | 0.23725 |
| COSTALD volume | m3/kgmole | 0.09939 | 0.14575 | 0.20008 | 0.04357 | 0.09015 | 0.09383 |
| Rackett parameter Zra | - | 0.28927 | 0.28085 | 0.27657 | 0.24317 | 0.28997 | 0.27256 |
| Cavett heat of vap coeff A | - | 0.29370 | 0.28334 | 0.27834 | 0.26572 | 0.28964 | 0.26969 |
| PRSV kappa | - | -0.01927 | 0.01343 | 0.03163 | -0.07670 | 0.00886 | 0.14300 |
| Radius of gyration | Angstrom | 1.11800 | 1.82597 | 2.43096 | 0.61500 | 0.54710 | 1.03998 |
| Dipole moment | Debye | 0.00000 | 0.00000 | 0.00000 | 1.79999 | 0.00000 | 0.00000 |
| Antoine a | - | 3.13500e+01 | 4.40103e+01 | 5.23785e+01 | 6.59278e+01 | 3.54113e+01 | 1.33620e+02 |
| Antoine b | - | -1.30752e+03 | -2.56882e+03 | -3.49055e+03 | -7.22753e+03 | -9.66243e+02 | -4.73500e+03 |
| Antoine c | - | 0 | 0 | 0 | 0 | 0 | 0 |
| Antoine d | - | -3.26134e+00 | -4.97635e+00 | -6.10875e+00 | -7.17695e+00 | -4.31849e+00 | -2.12670e+01 |
| Antoine e | - | 2.94180e-05 | 1.46447e-05 | 1.11869e-05 | 4.03130e-06 | 7.93190e-05 | 4.09080e-02 |
| Antoine f | - | 2.00000e+00 | 2.00000e+00 | 2.00000e+00 | 2.00000e+00 | 2.00000e+00 | 1.00000e+00 |
| Antoine Tmin | C | -182.15 | -140.15 | -128.15 | 1.85 | -211.15 | -57.15 |
| Antoine Tmax | C | -82.75 | 32.25 | 96.65 | 374.15 | -146.96 | 30.95 |
| Gibbs coeff. a | as shown | -7.71956e+04 | -8.57870e+04 | -1.05500e+05 | -2.41216e+05 | 0 | -3.93438e+05 |
| Gibbs coeff. b | as shown | 8.77375e+01 | 1.68580e+02 | 2.64750e+02 | 4.34086e+01 | 0 | -3.46148e+00 |
| Gibbs coeff. c | as shown | 8.59466e-03 | 2.68530e-02 | 3.24998e-02 | 4.95833e-03 | 0 | 1.02245e-03 |
| Gibbs coeff. d | as shown | 0 | 0 | 0 | 0 | 0 | 0 |
| Gibbs coeff. e | as shown | 0 | 0 | 0 | 0 | 0 | 0 |

#### R2. Peng-Robinson k_ij as displayed (HYSYS notes some defaults are temperature dependent, e.g. CO2-H2O)

| Pair | k_ij |
|---|---|
| Methane / Ethane | 0.00224 |
| Methane / Propane | 0.00683 |
| Methane / H2O | 0.50000 |
| Methane / Nitrogen | 0.03600 |
| Methane / CO2 | 0.10000 |
| Ethane / Propane | 0.00126 |
| Ethane / H2O | 0.50000 |
| Ethane / Nitrogen | 0.05000 |
| Ethane / CO2 | 0.12980 |
| Propane / H2O | 0.50000 |
| Propane / Nitrogen | 0.08000 |
| Propane / CO2 | 0.13500 |
| H2O / Nitrogen | -0.31560 |
| H2O / CO2 | 0.04450 |
| Nitrogen / CO2 | -0.02000 |

#### R3. Ideal-gas limit, 1.000 kPa (requested points; full 5 C sweeps in the raw files)

| Component | T, C | P, kPa | State | Molar enthalpy, kJ/kgmole | Molar entropy, kJ/kgmole-C | Molar heat capacity (Cp), kJ/kgmole-C |
|---|---|---|---|---|---|---|
| Methane | -100 | 1.0 | pure, vapour | -79174.547 | 203.40334 | 33.081594 |
| Methane | 25 | 1.0 | pure, vapour | -74900.18 | 221.91638 | 35.969537 |
| Methane | 100 | 1.0 | pure, vapour | -72084.377 | 230.32684 | 39.265987 |
| Methane | 300 | 1.0 | pure, vapour | -63125.268 | 249.37606 | 50.682506 |
| Ethane | 25 | 1.0 | pure, vapour | -84738.58 | 233.74415 | 52.824118 |
| Ethane | 100 | 1.0 | pure, vapour | -80445.656 | 246.55013 | 61.769623 |
| Ethane | 300 | 1.0 | pure, vapour | -65604.049 | 278.01832 | 86.422485 |
| Propane | 25 | 1.0 | pure, vapour | -103891.1 | 200.29206 | 74.849876 |
| Propane | 100 | 1.0 | pure, vapour | -97747.53 | 218.61337 | 88.90219 |
| Propane | 300 | 1.0 | pure, vapour | -76436.24 | 263.81502 | 123.35234 |
| H2O | 25 | 1.0 | pure, vapour | -241814.93 | 212.07969 | 33.580861 |
| H2O | 100 | 1.0 | pure, vapour | -239278.4 | 219.6663 | 34.093446 |
| H2O | 300 | 1.0 | pure, vapour | -232264.88 | 234.68437 | 36.167465 |
| Nitrogen | 25 | 1.0 | pure, vapour | -0.076827677 | 186.48342 | 29.139386 |
| Nitrogen | 100 | 1.0 | pure, vapour | 2200.2713 | 193.06473 | 29.535824 |
| Nitrogen | 300 | 1.0 | pure, vapour | 8211.2371 | 205.94748 | 30.566688 |
| CO2 | 25 | 1.0 | pure, vapour | -393790.41 | 210.87975 | 38.272246 |
| CO2 | 100 | 1.0 | pure, vapour | -390832.49 | 219.71955 | 40.576052 |
| CO2 | 300 | 1.0 | pure, vapour | -382166.2 | 238.23438 | 45.895002 |

#### R4. Methane, 25 C, pressure term of the entropy

| Component | T, C | P, kPa | State | Molar enthalpy, kJ/kgmole | Molar entropy, kJ/kgmole-C |
|---|---|---|---|---|---|
| Methane | 25 | 6.895 | pure, vapour | -74901.242 | 205.86064 |
| Methane | 25 | 100.0 | pure, vapour | -74918.019 | 183.58583 |
| Methane | 25 | 1000 | pure, vapour | -75080.670 | 164.05950 |

#### R5. Water, Peng-Robinson saturation (requested points; full 5 C sweeps, 25 to 300 C, in the raw files)

| Component | T, C | State | Saturation pressure, kPa | Molar enthalpy, kJ/kgmole | Molar entropy, kJ/kgmole-C | Mass density, kg/m3 |
|---|---|---|---|---|---|---|
| H2O | 25 | vapour fraction = 0 | 3.1101333 | -286220.68 | 53.710759 | 1007.307 |
| H2O | 60 | vapour fraction = 0 | 19.828671 | -283498.86 | 62.340719 | 980.39511 |
| H2O | 100 | vapour fraction = 0 | 101.47427 | -280356.56 | 71.241707 | 947.88556 |
| H2O | 150 | vapour fraction = 0 | 476.04388 | -276320.97 | 81.365151 | 903.71725 |
| H2O | 190 | vapour fraction = 0 | 1248.6467 | -272940.05 | 88.954421 | 864.42322 |
| H2O | 200 | vapour fraction = 0 | 1544.2814 | -272064.23 | 90.809372 | 853.87662 |
| H2O | 250 | vapour fraction = 0 | 3912.9783 | -267416.92 | 100.01195 | 795.03769 |
| H2O | 300 | vapour fraction = 0 | 8697.7446 | -262339.97 | 108.7812 | 719.66188 |
| H2O | 100 | vapour fraction = 1 | 101.47427 | -239348.07 | 181.13984 | 0.59435539 |
| H2O | 250 | vapour fraction = 1 | 3912.9783 | -235927.76 | 160.2034 | 18.973361 |

#### R6. Ideal liquid density, with the critical constants HYSYS showed on the same tab

Units: kg/m3; kg/kgmole; C; C; kPa; m3/kgmole; -. Critical constants of the six R1 components are in the R1 table.

| Component | Ideal Liq Density | Molecular weight | Normal boiling point | Critical temperature | Critical pressure | Critical volume | Acentricity |
|---|---|---|---|---|---|---|---|
| Methane | 299.39401 | - | - | - | - | - | - |
| Ethane | 355.68301 | - | - | - | - | - | - |
| Ethylene | 383.22601 | 28.053801 | -103.75100 | 9.2090088 | 5031.7900 | 0.12894000 | 8.5000001e-002 |
| Acetylene | 417.05301 | 26.038000 | -83.799994 | 35.170007 | 6139.1001 | 0.11296000 | 0.18727000 |
| Nitrogen | 806.37402 | - | - | - | - | - | - |
| Oxygen | 1137.6801 | 32.000000 | -182.95040 | -118.38000 | 5080.0200 | 7.3200002e-002 | 1.8999901e-002 |
| Argon | 1370.1801 | 39.948002 | -185.85060 | -122.44300 | 4863.6001 | 7.4900001e-002 | -4.0000002e-003 |
| Hydrogen | 69.859100 | 2.0160000 | -252.59520 | -239.71030 | 1315.5000 | 5.1500000e-002 | -0.12009000 |
| Helium | 124.06400 | 4.0029802 | -268.94001 | -267.96000 | 226.96800 | 5.7300001e-002 | -0.39003199 |
| Carbon monoxide | 799.38800 | 28.010900 | -191.45040 | -140.20099 | 3498.7500 | 8.9299902e-002 | 9.3000002e-002 |
| CO2 | 825.33502 | - | - | - | - | - | - |
| H2S | 788.40802 | 34.080898 | -59.651999 | 100.45001 | 9007.7900 | 9.7999901e-002 | 8.1000000e-002 |
| Nitrous oxide | 816.88000 | 44.013000 | -88.450995 | 36.450006 | 7240.0000 | 9.7400002e-002 | 0.16500001 |
| Propane | 506.67801 | - | - | - | - | - | - |
| n-Butane | 583.22302 | 58.124001 | -0.50198975 | 152.04901 | 3796.6201 | 0.25499001 | 0.20100001 |
| n-Hexane | 662.66400 | 86.177902 | 68.730005 | 234.74801 | 3031.6201 | 0.36800000 | 0.30070001 |
| Benzene | 882.19000 | 78.110001 | 80.089014 | 288.94802 | 4924.3901 | 0.25999001 | 0.21500000 |
| H2O | 997.98602 | - | - | - | - | - | - |

#### Sweep files (part of this batch; values in `points.csv`)

| File | States | Values | Range | SHA-256 |
|---|---|---|---|---|
| R3-CO2-1kPa-sweep.csv | 56 | 168 | 25 to 300 C, step 5 C | 4f38ddf7b474cd58... |
| R3-Ethane-1kPa-sweep.csv | 56 | 168 | 25 to 300 C, step 5 C | 67b3f19b05eecd12... |
| R3-H2O-1kPa-sweep.csv | 56 | 168 | 25 to 300 C, step 5 C | ea52ee438a55e537... |
| R3-Methane-1kPa-sweep.csv | 81 | 243 | -100 to 300 C, step 5 C | d89b1a84eb85845f... |
| R3-Nitrogen-1kPa-sweep.csv | 56 | 168 | 25 to 300 C, step 5 C | 942357ddecb4cb05... |
| R3-Propane-1kPa-sweep.csv | 56 | 168 | 25 to 300 C, step 5 C | e33dd88b5d8db9af... |
| R5-H2O-saturated-liquid-VF0-sweep.csv | 56 | 280 | 25 to 300 C, step 5 C | 47b6e2efee6a88f9... |
| R5-H2O-saturated-vapour-VF1-sweep.csv | 56 | 280 | 25 to 300 C, step 5 C | 0f6c21e3d0f77527... |

#### Checks made on the data when it was recorded (no thermodynamic model involved)

Output of `hysys_normalise.py`, 2026-11-13:

1. All 97 R3 and R5 values of the filled sheet are identical to the same states in the sweep files.
2. Every sweep is on an unbroken 5 C grid. HYSYS's "Maximum" and "Minimum" summary rows are column-wise extremes, not
   states, and are left out of `points.csv`.
3. Pressure term, methane at 25 C: S(1 kPa) - S(6.895 kPa) = 16.05574 against R ln(6.895) = 16.05354
   (owner's check confirmed). At higher pressure the difference grows by the equation-of-state departure, as it
   should: 22.27481 against 22.23598 (6.895 to 100 kPa), 19.52633 against 19.14476 (100 to 1000 kPa).
4. Water saturation pressure from the VF = 0 and VF = 1 sweeps: same to 3.1e-7 relative at every temperature.
5. Owner's enthalpy closure confirmed for all six compounds: ideal-gas mass-enthalpy polynomial at 298.15 K x
   molecular weight + Enthalpy Basis Offset = displayed heat of formation, within 0.004 kJ/kgmole.
6. Water step (owner's observation, located): between 275 and 280 C, and only in that interval, the slopes of
   saturated-liquid enthalpy, entropy and Cp, and of saturated-vapour enthalpy, entropy, Cp and density, change
   abruptly; the liquid density (COSTALD) shows no step. Saturated-liquid entropy falls from 104.69 to 104.62.
   Nothing comparable near 194 C. Observation only, for task H-1: Tr = 0.85 with HYSYS's Tc of water (647.30 K)
   is 277.0 C, inside the interval; THERMO-DESIGN 1.2 assumed the switch at sqrt(Tr) = 0.85 (194 C).
   Saturated-vapour enthalpy has its maximum near 275 C (real water: about 235 C).


### 8.5 Analysis of batch 1 (task H-1, 2026-11-13)

Script: `validation/reference/hysys_batch1_analysis.py` (Peng-Robinson from the reference script with HYSYS's own
constants as inputs). Its printed output: `validation/hysys/2026-11-13-batch1/analysis-output.txt`. These are
results of the reference calculation, not of the engine.

**1. Ideal-gas enthalpy and heat capacity.** For all six compounds and all 361 states at 1 kPa, HYSYS's molar
enthalpy equals `(a + bT + cT^2 + dT^3 + eT^4 + fT^5) x MW + Enthalpy Basis Offset` plus the Peng-Robinson
departure within 0.026 kJ/kgmole (0.0065 without water), and Cp equals the polynomial's derivative within 0.00015
kJ/(kgmole K).

**2. Entropy datum: found.** HYSYS's ideal-gas entropy is

```
s_ig(T, P) = MW [ b ln T + 2 c T + (3/2) d T^2 + (4/3) e T^3 + (5/4) f T^4 + g ]  -  R ln(P / 1 kPa)
```

with the coefficients of its mass-enthalpy polynomial, T in kelvin, and g = 1 kJ/(kg K) (the "entropy coefficient"
HYSYS displays, default 1.0). Evidence: `S - MW (b ln T + ...) - S_departure + R ln(P/kPa)` is constant over each
sweep within 0.00006 and equals the molecular weight to 6 figures for every compound (16.04290, 30.06990,
44.09700, 18.01513, 28.01293, 44.00970). So the datum is the indefinite integral of the Cp polynomial with a
fixed additive constant per unit mass and a reference pressure of 1 kPa. It is not a third-law entropy and has no
physical reference state. Hypothesis H1 of section 8.3 (reference pressure 1 psia) was a coincidence of methane's
molecular weight (16.043) with R ln 6.895 (16.054) and is withdrawn.

| Compound | HYSYS s_ig at 25 C, 1 kPa | at 25 C, 100 kPa | Third-law value at 1 bar (from memory, for scale) |
|---|---|---|---|
| Methane | 221.91680 | 183.62794 | 186.25 |
| Ethane | 233.74541 | 195.45655 | 229.6 |
| Propane | 200.29440 | 162.00554 | 270.3 |
| Water | 212.08158 | 173.79272 | 188.83 |
| Nitrogen | 186.48370 | 148.19484 | 191.61 |
| CO2 | 210.88068 | 172.59182 | 213.79 |

The Gibbs-energy coefficients are the ideal-gas Gibbs energy of formation as a function of temperature (methane at
25 C: -50 272.7 kJ/kgmole). They serve reaction equilibrium and are unrelated to the stream entropy datum.

**3. Gas constant.** The pressure dependence of methane's entropy and enthalpy (R4) is reproduced to 5e-6
kJ/(kgmole K) and 0.0005 kJ/kgmole with R = 8.31432 J/(mol K), and not with 8.314462618 (differences up to 0.001 in
entropy at 1000 kPa). HYSYS's R is therefore 8.31432 within about 0.00002.

**4. Water alpha function: confirmed, switch located.** The square root of alpha backed out of the 56 saturation
pressures:

- for Tr < 0.85 (25 to 275 C): `1.0085677 + 0.82154 (1 - sqrt(Tr))` within 1e-6 at every point;
- for Tr > 0.85 (280 to 300 C): `1 + m (1 - sqrt(Tr))` with m = 0.87865 at all five points. The general
  Peng-Robinson expression gives m = 0.87324 for HYSYS's acentric factor 0.3440; 0.87865 corresponds to an
  acentric factor of 0.3480. Where HYSYS takes it from is not known;
- the switch is at Tr = 0.85 (277.05 C with HYSYS's Tc), not at sqrt(Tr) = 0.85 as section 8.3 and the first
  version of THERMO-DESIGN 1.2 assumed. The two branches do not join: `a` steps down by 0.76 %. That step is what
  the owner saw between 275 and 280 C.

With this function the reference calculation reproduces both water sweeps: saturation pressure within 1.8e-5
relative, liquid enthalpy within 1.8 kJ/kgmole, liquid entropy within 0.006, liquid Cp within 0.008, vapour
enthalpy within 0.022, vapour entropy within 0.00015 kJ/(kgmole K), vapour density within 1.8e-5 relative.
Using the general m above Tr = 0.85 instead would change the saturation pressure by +0.32 % at 280 C and +0.24 % at
300 C.

**5. Case V024 with HYSYS's constants and k_ij: every value inside its tolerance.**

| Property | Reference calculation | HYSYS |
|---|---|---|
| Vapour fraction | 0.945788 | 0.9458 |
| Vapour composition | 0.82951 / 0.13824 / 0.03225 | 0.8295 / 0.1382 / 0.0323 |
| Liquid composition | 0.28523 / 0.35510 / 0.35967 | 0.2852 / 0.3551 / 0.3597 |
| Vapour: MW, molar density, mass density | 18.887, 1.9593, 37.004 | 18.89, 1.959, 37.00 |
| Vapour: H, S, Cp | -80 871.3, 147.936, 48.029 | -80 870, 147.9, 48.03 |
| Liquid: MW, H, S, Cp | 31.114, -104 999.6, 104.598, 86.631 | 31.11, -105 000, 104.6, 86.63 |
| Liquid density, COSTALD saturated, HYSYS's V* and omega_SRK | 471.36 | 471.3 |

This confirms, to HYSYS's display precision: the Peng-Robinson form, constants and m(omega) of THERMO-DESIGN
section 1, the mixing rules, the departure functions, the enthalpy basis, the entropy datum above, and COSTALD
for the liquid density (the pressure correction is below the display precision here).
With the reference-equation constants of section 2 and the same k_ij (run 2) the result is vapour fraction
0.94599, liquid 0.2857 / 0.3550 / 0.3593: the differences from HYSYS (0.0002 and up to 0.0005) are caused by the
critical constants alone.

**6. Case V006 (b): inside tolerance.** Methane vapour at 25 C, 101.3 kPa: H -74 918.3 (HYSYS -74 920), S 183.478
(183.5). Liquid water: H -286 220.8 (-286 200), S 53.704 (53.70).

**7. Water liquid density.** COSTALD saturated with HYSYS's V* (0.04357) and omega_SRK (-0.65442) gives 1007.336,
947.911, 853.909 and 719.703 kg/m3 at 25, 100, 200 and 300 C against HYSYS's 1007.307, 947.886, 853.877 and
719.662: a constant +0.003 to +0.006 %, attributed to HYSYS's "Smooth Liquid Density" option or to parameters
with more digits than displayed.

**8. HYSYS's critical constants against the reference-equation values.**

| Compound | Tc, K (HYSYS / reference) | Pc, kPa | Acentric factor |
|---|---|---|---|
| Methane | 190.699 / 190.564 | 4640.7 / 4599.2 (+0.90 %) | 0.01150 / 0.01142 |
| Ethane | 305.428 / 305.322 | 4883.9 / 4872.2 (+0.24 %) | 0.09860 / 0.0995 |
| Propane | 369.898 / 369.89 | 4256.7 / 4251.2 (+0.13 %) | 0.15240 / 0.1521 |
| Water | 647.299 / 647.096 | 22120.0 / 22064.0 (+0.25 %) | 0.34400 / 0.3443 |
| Nitrogen | 126.194 / 126.192 | 3394.4 / 3395.8 (-0.04 %) | 0.04000 / 0.0372 |
| CO2 | 304.100 / 304.1282 | 7370.0 / 7377.3 (-0.10 %) | 0.23894 / 0.22394 |

HYSYS's values are an older set (methane Pc 0.9 % above the current value; CO2 acentric factor 0.239 against
0.224).

**9. HYSYS's ideal-gas heat capacities (added 2026-11-13, from `data/components_check.md`).** Against the NASA
Glenn fits, HYSYS's Cp at 1 kPa is higher by up to 3.1 % (CO2 at 25 C), 2.1 % (nitrogen at 260 C) and 1.7 %
(propane at 25 C); methane, ethane and water within 0.3 to 0.8 %. Consequence: in V033 run 2 (engine database)
enthalpy changes will differ from HYSYS by up to that fraction; run 1 (HYSYS polynomial as input) stays exact.

### 8.6 Received 2026-11-15: batch 2, R7 and R9 (HYSYS_REQUESTS)

Stored in `validation/hysys/2026-11-15-batch2/` (raw files with checksums, README). R7: component views of 58
library entries (4,240 values: constants, ideal-gas enthalpy polynomial, Antoine, Gibbs coefficients, COSTALD,
Rackett, PRSV). R9: Peng-Robinson k_ij for 16 components, 120 pairs, symmetric, constants. Both are test
references and case inputs only (D25). Not analysed against the database yet.

**Basis check (`data/tools/test_hysys_basis.py`, CI `data-checks`).** Enthalpy Basis Offset = Hf(25 C) - MW x
Hig(298.15 K) holds for the six compounds of batch 1 (largest difference 0.004 kJ/kgmole) and for 56 of 58 entries
of batch 2 (largest 0.006, hydrogen). The other two, R134a (ID 576) and SO2, display another compound's offset
(stale cells, owner's NOTES.md); the rule gives -911166.83 (equal to the displayed offset of the older `1112-F-C2`
entry with the same numbers) and -306776.13, and those are the values to use.

### 8.7 k_ij source plan: parity against R9 (2026-11-15; D63)

`validation/reference/kij_parity.py`, output in `kij_parity_output.txt`. R9 (120 pairs) is the parity test only.

| Pairs | Candidate (open) | Parity with R9 |
|---|---|---|
| 66 hydrocarbon-hydrocarbon | Chueh-Prausnitz from Vc, exponent n = 1 | with HYSYS's Vc: exact (worst 5e-6, display rounding). n = 1.2: worst 0.0085; n = 3: 0.082. With the database's Vc: mean 0.00035, worst 0.0019 (C1-nC7) |
| 66 hydrocarbon-hydrocarbon | PPR78 (unverified table) | at 298 K mean 0.0030, worst 0.015 |
| 39 with N2, CO2, H2S | PPR78 (unverified table) | at 298 K mean 0.025, worst 0.10 (N2-nC6: 0.052 against 0.149) |
| 15 with water | E-PPR78 (unverified table) | at 298 K 1.4 to 1.65 against 0.5: not comparable; water is milestone 4 |

Flash effect (reference script, PR, HYSYS constants), vapour fraction against the R9 result. V024 (233 K, 3 MPa):
Chueh-Prausnitz with database Vc +3.8e-5, PPR78 -1.6e-3, all zero -1.7e-3 (HYSYS shows 0.9458, so only the first is
inside display precision). Rich gas C1 to C10 at 300 K, 5 MPa: +3.0e-4, -1.0e-3, -1.4e-2. At 250 K, 8 MPa: +1.1e-3,
+1.1e-2, -6.6e-2.

**Owner's rulings (D63, 2026-11-15).** Hydrocarbon pairs: Chueh-Prausnitz, default n = 1 for HYSYS parity.
Permanent test (with the k_ij task): every R9 hydrocarbon pair with the Vc of the R9 export, 0.1 % relative with a
1e-6 floor; checked here on all 66 pairs, all pass (64 within 0.05 %; iC4-nC4 and iC5-nC5 differ by under 1e-7
absolute). Pairs with N2, CO2, H2S: Nishiumi et al. 1988, tested against the paper's own tables (groups 1 to 3 and
5 to 14 within 0.002; group 4 within 0.01, every row above the table by up to 0.009, cause unexplained). No HYSYS
parity for those pairs (N2-CO2 -0.016 against -0.020, N2-H2S 0.152 against 0.168, CO2-CH4 0.115 against 0.100).
The PPR78 rows of the table above are superseded: PPR78 is not used.

### 8.8 Flowstead benchmarks through `fs_api::solve` (2026-11-15; D64)

`crates/api/tests/benchmarks.rs`. Black box (VALIDATION 1): compared and printed, not asserted. Inside the
recorded tolerance: benchmark 01 19 of 24, 03 11 of 27. Differences: mass enthalpy everywhere (basis, D16);
density 01 +1.5 % (DWSIM's default volume shift; this engine's default is none, D8); 03 vapour fraction 0.94436
against 0.94604 and the compositions that follow (k_ij zero until D63 is entered). Benchmark 05 needs the PH flash
(M3-6): its feed is solved, the valve and the outlet are reported as not solved.

### 8.9 Received 2026-11-15: batch 2 R8, pure-component grid (case V038; D66)

**Data.** 58 components (every R7 entry), T 25 to 300 C in 5 C steps, P 0.01, 2.01 ... 98.01, 100, 102, 104 kPa:
172,144 points of S, H, Cp, mass density and vapour fraction as HYSYS displayed them (Peng-Robinson, HYSYS basis).
Vapour fraction is 0 or 1 only. Stored in `validation/hysys/2026-11-15-batch2/` (README: what is committed).

**Subset (the selection rule).** The full grid (19 MB) is not committed. `r8-subset.csv` keeps, for every
component, T = 25, 100, 175, 250, 300 C and P = 0.01, 2.01, 50.01, 104 kPa: 20 points each, 1,160 rows, copied
unchanged (`validation/reference/hysys_r8_subset.py`, which checks the full file's SHA-256).

**V038 run 1** (`thermo.hysys_pure_grid`, one case per component): HYSYS's own Tc, Pc, omega, MW, ideal-gas
polynomial and Enthalpy Basis Offset from R7 as inputs (R134a and SO2: the basis-rule offsets, D62).
- Tolerance (owner's rule 1): half a unit of the last displayed digit plus 0.1 unit; plus, for H, Cp and S, what
  half a unit of each displayed input (polynomial coefficient, offset) moves the result by; density: 1.6 units
  (HYSYS's own densities close on the ideal gas at 0.01 kPa only to 1.6 units, owner's check 3) plus the
  gas-constant difference (8.31432 against 8.314462618, D28). S differences: both half units plus 0.1 unit.
- Asserted: vapour H, Cp, density and S differences (between neighbouring subset points, in T at one P and in P at
  one T). Not asserted: any point with a grid neighbour of the other phase (rule 3: 57 points skipped); absolute S
  (rule 4); liquid points (rule 5); the exceptions of D66.
- Result: 3,931 blocking checks, all pass. Absolute S on HYSYS's datum (D28): 900 of 900 vapour points within
  display precision, so the datum formula holds for every R7 compound. Exceptions (D66, 208 checks, reported):
  hydrogen and helium (worst H 0.66 J/mol, density 5e-4); diethylene glycol's entropy differences (up to 0.16
  J/(mol K)); H and Cp of alcohols, glycols and amines at 50 kPa and above (1e-4 to 1e-3); named points.
- A coefficient HYSYS shows as `0.00000e-01` is an exact zero and carries no rounding (a first version gave such
  zeros a rounding of 1e-6, which inflated the tolerances of the glycols and amines; corrected before commit).

**Entropy datum (D31) from these data (owner's question, 2026-11-15).** The datum at 25 C and 1 kPa follows from
R7's polynomial: `MW (b ln T + 2cT + 3/2 dT^2 + 4/3 eT^3 + 5/4 fT^4 + g)` at 298.15 K. That route reproduces the six
8-figure datums of batch 1 already stored in the database exactly (difference below 1e-5 J/(mol K)), and the
display precision of R7's coefficients bounds it to 0.0025 J/(mol K) or better for every R7 compound (median
0.0009). R8's 4-figure S at 0.01 kPa gives the datum only to +/- 0.05 J/(mol K) (half a unit; +/- 0.5 where HYSYS
shows no decimal), which would use the whole display tolerance of a 4-figure entropy, and 10 compounds are liquid
there; it agrees with the polynomial route within that (worst 0.045, 48 compounds). So no 8-figure readout is
needed for the datum.
- Liquid points (reported until HYSYS's liquid method is known): saturated COSTALD density with HYSYS's V* and
  omega_SRK 140 of 163 within display precision (median 9e-5, worst 9 %); Cp 102 of 163 (median 0.4 %, worst
  16 %); H 99 of 163 (median 611 J/mol); S 100 of 163.

**V038 run 2** (`thermo.phase_props`, the engine's database and basis, D31): H and absolute S at the lowest
asserted vapour temperature at 0.01 kPa, 56 compounds, reported (rule 4): H within display precision for 4,
median gap 190 J/mol, worst 900; S for none, median gap 161 J/(mol K), worst 418. Expected: the engine has HYSYS's
heat of formation (D27) and entropy datum (D31) for the batch 1 compounds only; R7 and R8 now give both for the
others (D66).

### 8.10 After the owner's rulings D65 and D66 (2026-11-15; D67)

- V024 run 1: the default COSTALD of the flash's liquid (at its bubble pressure, no correction) 471.357 kg/m3,
  blocking, passes (HYSYS 471.3); the Thomson 1982 option 476.67 reported (the 1.1 % gap of D64, from its
  generalized Ps). Run 2 liquid density 471.03 (was 476.35).
- Chueh-Prausnitz 1969 Tables 3 and 4 (test 2): see D67 item 4 (paper's own deviations reproduced within 0.19 %
  and 0.35 %; 28 of 33 ratios within 1 %, the other five where the paper's own deviations differ by more).
- V038 run 2 with HYSYS's Hf and datum entered (D66 item 4): H 25 of 38, S 28 of 38 within display precision;
  the rest at 100 to 175 C, from the engine's own ideal-gas Cp. Run 2 cases only for compounds the database has.

### 8.11 Received 2026-11-15: batch 3 R11, compressed-liquid density (case V039; D70)

- **Data:** `validation/hysys/2026-11-15-batch3/`.
  - Pure n-heptane (A) and n-butane / n-heptane / n-decane 0.3 / 0.4 / 0.3 (B), 25 C, 0.1 to 50 MPa in 0.1 MPa
    steps, 8 figures.
  - 491 valid points each: HYSYS's 9 failed points per file (-32767) and the summary rows are dropped.
  - HYSYS's settings are in the README there. "Modify Tc, Pc for H2, He" was on, as it was for R8.
- **Case V039** (`validation/reference/hysys_r11_cases.py`, target `thermo.compressed_liquid`):
  - Inputs: HYSYS's R7 constants (Tc, Pc, omega, MW, V*, omega_SRK, Vc) and R9 k_ij.
  - Ps is the engine's own bubble pressure (`flash_t_vf`, vapour fraction 0).
  - Asserted: every point to 0.05 kg/m3, and the ratio rho(50 MPa) / rho(10 MPa) to 5e-5.
  - Reported at 0.1 MPa and every 5 MPa, not asserted: the as-published option and Thomson 1982.
- **Result:** all 982 points and both ratios pass. Engine minus HYSYS at 50 MPa: -0.0197 kg/m3 (A) and -0.0212 (B);
  means -0.0090 and -0.0098; the ratios are low by 2.7e-5. Engine Ps: 6.274 kPa (A), 75.466 kPa (B). The common
  -0.02 kg/m3 residual found in the owner's session is reproduced, and is not tuned. Test `v039_residual_report`
  prints it.
- **Hydrogen and helium in R8** (8.9, D66 finding 1): HYSYS's modified Tc, Pc for H2, He is the likely cause.
  This stays a hypothesis, reported and not asserted, until the candidate open source (Chueh and Prausnitz,
  I&EC Fundam. 6 (1967) 492) is checked. *Closed (D75):* Gunn, Chueh and Prausnitz (1966) reproduce it; V038's
  hydrogen and helium points are asserted (8.12).

### 8.12 Owner's digest of 2026-11-15: test data from the papers (D63 addendum, D75, D76)

| Test | Reference | Tolerance and reason | Result |
|---|---|---|---|
| `kij_papers::gao_1992_table_1` | Gao et al. 1992, Table 1, eq.8 column, 35 systems | 0.001: the paper rounds to 4 decimals and used Reid, Prausnitz and Sherwood (1977) constants; a Zc difference of 0.005 moves k by 0.0007 | all pass; worst +0.00072 (methane / n-heptane) |
| `kij_papers::nishiumi_1988_tables_1_to_8` | Nishiumi et al. 1988, Tables 1 to 8, 150 systems, from the paper's r and dw | 0.002 (groups other than 4); 0.01 for group 4, which is less exact; methane-ethane asserted at 0.994 (printed 0.944, a misprint) | all pass; worst 0.0013 and 0.0090 |
| `kij::chueh_prausnitz_n1_within_0_05_percent` | R9, 66 hydrocarbon pairs | 0.05 % relative; the two near-identical pairs under 1e-7 absolute | 64 + 2 |
| V038 run 1, hydrogen and helium | R8 subset, HYSYS's constants | the R8 rules (display precision) | 91 blocking checks each, all pass with the quantum-gas constants; 4 fail each with plain PR |
| `quantum::hydrogen_residual_enthalpy_sign` | HYSYS's -0.11 J/mol at 25 C, 104 kPa (owner's R8 analysis) | 0.01 J/mol | -0.1118 (plain PR +0.4187) |
| `q12_compounds::saturation_at_tr_0_7_against_the_papers` | each paper's vapour-pressure equation | data: 1e-5 against Pc 10^-(1+omega); model: PR within 5 % (its own error grows with omega) | MDEA +2.68 %, sulfolane +1.13 %, CS2 -0.10 % |
| `data/tools/test_q12_omega.py` | the papers' printed points and omega | the papers' rounding | MDEA 0.62836, sulfolane 0.52344, CS2 0.11732 |
| `amine_density::transcription_is_consistent` | Scholz and Span 2021, 260 rows | rounding of the three printed values | all consistent |
| `amine_density::costald_against_scholz_span_2021` | the same, 293 to 423 K, 5 to 90 MPa | 2 % (COSTALD for polar liquids, Thomson et al. 1982: 2.6 %) | ignored, with its reason: MEA and DEA have no critical constants yet |

### 8.13 Owner's digest v2 (2026-11-15; D77)

| Test | Reference | Tolerance and reason | Result |
|---|---|---|---|
| `test_q12_omega.py` (8 checks) | the papers' printed points and omegas; the database's reference-EOS omega for the method check | the papers' rounding; 0.001 for the method check | all pass |
| `q12_compounds::acentric_factors_of_digest_v2` | each paper's equation, coded again in Rust | 1e-5 (stored to 6 decimals); 0.001 against the plain Antoine extrapolation | all pass; MCP 0.00031, MCH 0.00038 |
| `amine_density::monoethanolamine_against_scholz_span_2021` | Scholz and Span 2021, 140 points | reported, pinned at the measured size | mean -1.73 %, worst -3.52 % since D169 (V* from one density of another paper); before +3.73 and +5.35 % (PR volume) |
| `amine_density::diethanolamine_against_scholz_span_2021` | the same, 120 points | 2 % | ignored: DEA has no critical constants |
| V020 pure-fluid limit (amended, THERMO-DESIGN 12 item 7) | the pure component | 1e-9, after linear extrapolation of the 1e-13 and 2e-13 traces | 6.4e-15 |

### 8.14 Received 2026-11-16: R12 and R13 (D102)

Stored in `validation/hysys/2026-11-16-R12-R13/` (raw CSV unchanged, SHA-256 in its README). Test references only
(D25).
- **R12:** engine at 20,000 kPa (HYSYS's constants, polynomial, `PR1980_HYSYS`) minus HYSYS: -0.62 to -0.45
  kJ/kgmole at 267, 272, 277, 282 and 287 C; slopes match to 0.01. At 277.10 C the difference is -488.74, because the
  engine has switched at 0.85 Tc and HYSYS not yet; R12b is open. PH: engine 282.7645296 C, HYSYS 282.7603005 C. The
  expected values of the request were computed at 20 kPa by error (D102).
- **R13:** the parity cases for M4-3 and M4-4, not used before then. Part 1 water dew T (gases a, s); gas v gives
  the hydrocarbon dew point only. Part 2 water mole fractions (content computed from them with the engine's
  standard conditions). Part 3 hydrate T, all sII, "Ng & Robinson". Parts 1 and 2 are case V048 (M4-3, D111).

### 8.15 Received 2026-11-18: R12b and R12c (case V045; D104)

Stored in `validation/hysys/2026-11-18-R12b-R12c/` (raw CSVs unchanged, SHA-256 in its README). Test references
only (D25).
- **Switch:** HYSYS's water enthalpy at 20 MPa drops by 487.21 kJ/kgmole between 277.10 and 277.11 C (normal steps
  1.011 and 1.069), and nowhere else from 275 to 285 C. `PR1980_HYSYS` now switches at sqrt(Tr) = 0.922, which is
  inside that bracket. The rule is inferred; the shipped default is unchanged.
- **PH (R12c b),** H = -265079 kJ/kgmole: HYSYS returns 274.723739862518 C, VF 0, the state below the switch. The
  engine has two states, 274.7298793 C (lower, D71's primary) and 279.4234888 C, at HYSYS's reported H
  -265079.816120794. Engine - HYSYS on the lower state: +0.0061 K, the offset above over a slope of about 100.

### 8.16 Received 2026-11-18: R14, pure water at 10 kPa (case V046; D106)

Stored in `validation/hysys/2026-11-18-R14/` (raw CSV unchanged, SHA-256 in its README). Engine - HYSYS on all 26182
points: liquid -1.373 to -1.369 kJ/kgmole, vapour -0.000 to +0.001. So the ideal gas and the reference are the same
as HYSYS's, and V045's offset is departure (-0.622, -0.614, -0.454 at 267, 277, 287 C). The engine's saturation
temperature at 10 kPa is 46.0064 C, inside HYSYS's 46.00 to 46.01 C bracket (IAPWS 45.81 C).
