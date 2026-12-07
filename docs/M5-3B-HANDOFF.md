# M5-3b handoff: hydrocarbon thermal-conductivity defaults (D146)

Starting notes for the fresh M5-3b session. M5-3a (D146) merged water (Huber 2012, default), Chung 1988 and Pedersen
CS (explicit choices) and the cases V053, V059 (report-only), V061. An unchosen hydrocarbon conductivity is
`notImplemented`, "default method pending M5-3b (D146)" (`fs_transport::CONDUCTIVITY_PENDING`). Read D146 first.

M5-3b's work, in order:
1. Rice-Teja two-reference corresponding states for liquids (owner ruling A), under the coordinator's rulings R1 to R7
   below. Read the method paper on the page before any equation goes into the repository.
2. NBSIR 85-3024 methane + ethane mixture cases (report-only), by the rule below (written before any data value).
3. R8: the V059 blocking gas and liquid limits from each reference correlation's stated uncertainty.
4. The vapour and liquid defaults, decided on 2 and 3 (owner ruling B, Pedersen CS vapour, is set aside until then).
   Remove `Pending` as the default in `fs-transport` and the API when the defaults are set.

Binding rules (as M5-3a): values only from page images, never the text layer; cite page and table; never copy text or
papers into the repository; no fit without out-of-sample and consistency tests; no tuning to HYSYS (D25); math through
`fs_numerics::math` (D3); modelling and limit choices go to the coordinator with numbers and a recommendation.

## Papers (owner-supplied, `D:\flowstead\support\papers\M5\`; never committed)
- `teja1981-ces-conductivity.pdf`: the method. Corrected citation (coordinator): Teja, A. S.; Rice, P., Chem. Eng.
  Sci. 36 (1981) 417-422 (not Rice and Teja 1982).
- `teja1981-iecf-viscosity.pdf`: Teja and Rice, Ind. Eng. Chem. Fundam. 20 (1981) 77 (mixture rules).
- `marsh2002-propane-conductivity.pdf`: propane conductivity, Marsh, Perkins and Ramires, J. Chem. Eng. Data 47 (2002) 932.
- `lemmon2009-propane-eos.pdf`: propane EOS, Lemmon, McLinden and Wagner, J. Chem. Eng. Data 54 (2009) 3141.
- `huber2004-dodecane-transport.pdf`: n-dodecane conductivity, Huber, Laesecke and Perkins, Energy Fuels 18 (2004) 968.
- `lemmon2004-dodecane-eos.pdf`: n-dodecane EOS, Lemmon and Huber, Energy Fuels 18 (2004) 960.
- `nbsir85-3024.pdf`: Roder and Friend, NBSIR 85-3024 (1985), methane + ethane conductivity, 48 pages.
- Not in hand (needed for R8 gas limits): the stated uncertainties of Friend et al. JPCRD 1989 (methane), Friend et al.
  JPCRD 1991 (ethane), Perkins et al. JCED 2002 (n-butane), Lemmon and Jacobsen IJT 2004 (N2), Huber et al. JPCRD
  2016 (CO2); for the liquids, Assael et al. JPCRD 2013 (n-hexane, n-heptane), Huber and Perkins FPE 2005 (n-decane),
  Assael et al. JPCRD 2012 (toluene). Ask the coordinator for them.

## Coordinator rulings R1 to R7 (Rice-Teja design)
- **R1.** References propane and n-dodecane (omega 0.152 and 0.574 in the database) bracket the V059 liquids (toluene
  0.266 to n-decane 0.488), which stay out-of-sample. Accepted with a check that every mapped state is inside both
  references' triple point and correlation range.
- **R2.** State matching (10 and 50 MPa liquids): as the paper prescribes.
- **R3.** Build both reference equations of state (propane, n-dodecane) as transcribed, verified against each paper's
  own check tables; not the engine's cubic density.
- **R4.** psi_ij = 1 for every pair.
- **R5.** The reference correlations' critical enhancement kept as published.
- **R6.** Blocking at the published AAD for the fluid or its class; if the paper gives only a pooled figure, bring it to
  the coordinator. Each reference correlation and EOS checked at half a unit against its own check values; report-only
  where a reference leaves its stated range.
- **R7.** Toluene tested out-of-sample like the alkanes; the paper's stated scope decides.
- **R8.** A report-only gas table first (done, below); the blocking limits then from each reference correlation's
  stated uncertainty (coordinator's direction; confirm on receipt of the papers).

## R1 mapping (reduced temperature only; the pressure mapping follows R2)
| test liquid, 280 to 400 K | propane | n-dodecane |
|---|---|---|
| n-hexane | 203.9 to 291.4 K | 362.9 to 518.4 K |
| n-heptane | 191.4 to 273.4 K | 340.5 to 486.4 K |
| n-decane | 167.7 to 239.5 K | 298.3 to 426.2 K |
| toluene | 175.0 to 250.0 K | 311.4 to 444.9 K |

All above both triple points (85.5 K, 263.6 K) and below both Tc. The correlations' own ranges are still to check.

## R8 gas table (V059 points against CoolProp 8.0.0, AAD % (max %); engine, report-only)
| gas | n all | Chung | Pedersen CS | n crit < 1 % | Chung | CS | [C88] Table V (Chung) | CoolProp source |
|---|---|---|---|---|---|---|---|---|
| methane | 88 | 3.18 (9.4) | 1.99 (7.2) | 88 | 3.18 | 1.99 | 2.90 | Friend 1989 |
| ethane | 75 | 2.87 (12.1) | 3.39 (11.5) | 58 | 2.47 | 3.49 | 4.23 | Friend 1991 |
| propane | 59 | 3.10 (16.2) | 3.53 (10.9) | 44 | 2.54 | 2.79 | 4.30 | Marsh 2002 |
| n-butane | 40 | 2.00 (11.3) | 4.53 (12.8) | 32 | 1.59 | 3.78 | 4.12 | Perkins 2002 |
| N2 | 88 | 2.50 (11.1) | 6.43 (9.5) | 88 | 2.50 | 6.43 | 7.30 | Lemmon 2004 |
| CO2 | 82 | 5.17 (21.5) | 5.48 (13.0) | 60 | 2.96 | 6.08 | 5.49 | Huber 2016 |

Liquids (V059, Pedersen CS, all 15 points): n-hexane 12.15, n-heptane 10.93, n-decane 13.83, toluene 12.09 %.

## NBSIR 85-3024 (from the page images; no data value transcribed yet)
- Tables 1 to 3: 70/30 x_CH4 = 0.68526, 899 points (report p. 2); 50/50 x = 0.50217, 932 points (p. 15); 35/65
  x = 0.34588, 645 points (p. 28). 140 to 330 K, 0.1 to 70 MPa, 0 to 24 mol/L (abstract, p. 1).
- Columns: run/point, P (MPa), T (K), density (mol/L, the report's EOS, its ref. [14]), power, experimental lambda
  (W/(m K)), STAT, adjusted lambda at the nominal isotherm, deviation %.
- Critical-term functions printed with each table. Form: AMPL = C1/(T + C2) + C3 + C4 T (T raised to TC if below);
  X1 = C5 (rho - RHOC), or C6 (rho - RHOC) above RHOC; CR = AMPL exp(-X1^2).
  - CR7030 (p. 2): TC 239.779, RHOC 8.75; C = 0.2766677E+00, -0.2240000E+03, 0.1827450E-01, -0.5571235E-04,
    -0.2212507E+00, 0.2119179E+00; zero for T >= 363.590.
  - CR5050 (p. 15): TC 262.919, RHOC 8.68; C = 0.2953032E+00, -0.2425000E+03, 0.3256997E-01, -0.9394503E-04,
    -0.2243679E+00, 0.2357194E+00; zero for T >= 371.129.
  - CR3565 (p. 28): TC 278.910, RHOC 8.06; C = 0.6371161E-01, -0.2729000E+03, 0.6649022E-01, **-0.17534?7E-03
    (one digit unconfirmed: re-read on a zoomed image)**, -0.2242510E+00, 0.2417181E+00; zero for T >= 382.509.
- **Selection rule (written before any data value was read; the coordinator ruled the cases report-only):**
  1. Per mixture and per printed isotherm block ("Adjusted thermal conductivity at a nominal temperature of T K"), the
     first printed row of the lowest-pressure replicate group, the highest-pressure group, and the group at the median
     of the block's group pressures (lower median for an even count). A replicate group is consecutive rows whose
     pressures agree within 1 %. Only the pressure column enters the selection.
  2. Per row: P, T, density and the experimental lambda as printed (not the adjusted value); each case cites page,
     table and run-point.
  3. Both methods take the printed density (C88 p. 677). The Pedersen CS methane root is the densest if the printed
     density exceeds that mixture's RHOC, the lightest otherwise.
  4. A point counts only if the report's own CR(rho, T) is below 1 % of the printed lambda; AAD on all and counted points.
  5. Report-only; Chung and Pedersen CS side by side (AAD, bias, n).
  - Confirm on the pages that the report has no pure-component runs (p. 1 says the pure surfaces are refs [10-12]).

## Where the M5-3a code is
- `crates/transport/src/thermal_conductivity.rs` (Chung, Pedersen CS, `methane_cp0`), `water_iapws.rs`,
  `liquid_viscosity.rs` (`methane::density_root`, `Root`), `lib.rs` (`Conductivity`, `LiquidConductivity`, `Pending`).
- `crates/api/src/lib.rs` (`transport_config`), `crates/api/tests/transport.rs`.
- `crates/validation/src/conductivity.rs`; cases by `validation/tools/make_cases_m5.py`; CoolProp reference
  `validation/reference/coolprop_conductivity.py` and `validation/reference/coolprop-8.0.0-conductivity.csv`.
