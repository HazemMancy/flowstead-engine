# HYSYS R18: densities of dense phases (2026-12-23)

Aspen HYSYS V15, Peng-Robinson, run by the M5 coordinator on the owner's licensed copy with the owner's approval. Test references only, never engine
constants or engine data (docs/DECISIONS.md D25). Cases V075 (`density.hysys`), generator `validation/tools/make_cases_d167.py`.

- `constants.csv`: the constants HYSYS used, inputs of the cases.
- `densities.csv`: the density of the single phase or, in `saturated`, of the liquid at HYSYS's bubble pressure. States HYSYS split are left out.
  - `compressed`: the 307 states of Regueira et al. 2016 for n-decane and methane + n-decane (278 to 463 K, 1 to 1400 bar).
  - `saturated`: 26 liquids of methane + n-decane.
  - `light`: 0.3 of nitrogen, CO2 or methane to n-pentane in n-decane, 200 to 450 K, 600 bar.
  - `blend`: methane, n-heptane, ethane + propane and methane + n-decane at 300 bar, Tr_m 0.80 to 1.11.
- k_ij: methane + n-decane 0.04360872507 (read from HYSYS), ethane + propane 0.00126 (batch 1, R2). In `light` every point is below Tr_m 0.95, where the density
  does not depend on the k_ij: zero in the case.
