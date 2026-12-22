# HYSYS R17b (run 2026-12-15): the Table 5.4 gas condensate, three groups, Peng-Robinson

Aspen HYSYS V15, run by the M5 coordinator through COM on the owner's local installation (owner's approval).
**Report-only: test reference (docs/DECISIONS.md D25), never a data source (D110); nothing is fitted to it.** Request:
docs/HYSYS_REQUESTS.md R17b; input `../R17-inputs/r17b-table-5.4-pr-3-groups.json` (the k_ij of D156 option (a)). All
78 k_ij were written and read back to 4e-9. The `.hsc` file is not committed. R17a is still pending.

- `raw/sat_out.json`: HYSYS P-VF flashes (K, MPa) and the vapour fraction at 300 K, 10 MPa, as received.
- `raw/env_out.json`: HYSYS's envelope utility, as received (HYSYS internal units: C and kPa).
- `raw/kijdiff.json`: HYSYS's own k_ij before they were overwritten, the values written, and the pairs that differ.
- `engine-vs-hysys.txt`, `engine-bubble-brackets.txt`, `hysys-bubble-brackets.txt`: the engine's side, 2026-12-15.

The engine's fluid here is built from the input file's constants as hypotheticals (Tc, Pc, omega as given), with the
same k_ij; the ten defined compounds use the engine's own constants. **PR76** is m(omega) of 1976 for every component;
**PR78** the standard 1978 m(omega) for omega > 0.49, on the given omega. This PR78 is not the engine's PR78 for
characterised fluids, which back-solves omega so that m stays Pedersen's (D152 Q-B10). Differences are engine - HYSYS.

## Dew temperatures (VF = 1)

| P, MPa | HYSYS, K | engine PR76, K | difference, K | engine PR78, K | difference, K |
|---|---|---|---|---|---|
| 0.5 | 582.06 | 575.95 | -6.11 | 582.06 | 0.00 |
| 1 | 601.66 | 595.81 | -5.85 | 601.65 | -0.01 |
| 2 | 620.80 | 615.20 | -5.60 | 620.78 | -0.02 |
| 3.237 | 632.57 | 627.09 | -5.48 | 632.53 | -0.04 |
| 5 | 640.68 | 635.23 | -5.46 | 640.61 | -0.07 |
| 7.5 | 644.31 | 638.75 | -5.57 | 644.21 | -0.10 |
| 10 | 643.18 | 637.39 | -5.79 | 643.05 | -0.13 |
| 12.5 | 639.20 | 633.11 | -6.09 | 639.04 | -0.17 |
| 15 | 633.26 | 626.79 | -6.47 | 633.06 | -0.20 |
| 17.5 | 625.81 | 618.88 | -6.93 | 625.58 | -0.23 |
| 20 | 617.12 | 609.66 | -7.46 | 616.86 | -0.26 |
| 22.5 | 607.33 | 599.25 | -8.07 | 607.04 | -0.29 |
| 25 | 596.51 | 587.71 | -8.80 | 596.20 | -0.31 |
| 27.5 | 584.70 | 575.01 | -9.68 | 584.35 | -0.35 |
| 30 | 571.81 | 561.07 | -10.74 | 571.45 | -0.37 |
| 35 | 542.36 | 528.55 | -13.81 | 541.97 | -0.39 |
| 40 | 505.84 | 485.77 | -20.07 | 505.48 | -0.36 |

HYSYS gives none at 50, 100 and 1000 MPa; neither does the engine. With PR78 the dew line agrees within 0.39 K at every
pressure; with PR76 it is 5.5 to 20.1 K below. The gap is HYSYS's m(omega): its "Peng-Robinson" uses the 1978 form for
C12-C18 (omega 0.679) and C19-C80 (omega 1.057). The book's PR characterisation is PR76 (D156), so the engine's pairing
stands.

Vapour fraction at 300 K, 10 MPa: HYSYS 0.806855; engine PR76 0.805022 (-0.001833), PR78 0.807510 (+0.000655).

## Bubble temperatures (VF = 0)

| P, MPa | HYSYS, K | engine PR76, K | difference, K | engine PR78, K | difference, K |
|---|---|---|---|---|---|
| 0.5 | 137.95 | 138.07 | +0.12 | 137.97 | +0.02 |
| 1 | 152.32 | 152.48 | +0.16 | 152.35 | +0.03 |
| 2 | 169.54 | 169.75 | +0.21 | 165.29 | -4.25 |
| 3.237 | 183.94 | none |  | 167.76 | -16.18 |
| 5 | 198.35 | none |  | 171.37 | -26.98 |
| 7.5 | 210.52 | 185.62 | -24.90 | 176.69 | -33.83 |
| 10 | 216.96 | 191.54 | -25.41 | 182.26 | -34.69 |
| 12.5 | 223.00 | 197.78 | -25.22 | 188.11 | -34.89 |
| 15 | 228.92 | 204.36 | -24.56 | 194.26 | -34.66 |
| 17.5 | 234.70 | 211.34 | -23.36 | 200.76 | -33.94 |
| 22.5 | 245.51 | 226.72 | -18.80 | 214.97 | -30.55 |
| 25 | 250.52 | 235.29 | -15.23 | 222.81 | -27.71 |
| 27.5 | 255.38 | 244.59 | -10.79 | 231.26 | -24.13 |
| 30 | 260.31 | 254.81 | -5.50 | 240.43 | -19.88 |
| 35 | 271.28 | 279.10 | +7.82 | 261.67 | -9.60 |

HYSYS failed at 20 MPa and gave none at 40 MPa and above. The engine has a cold point at 40 MPa with both forms, and at
20 MPa with PR76 (218.76 K); with PR78 at 20 MPa its VF = 0 flash returned only the hot point (616.86 K), and the cold
one, 207.64 K, came from its VF = 1 flash. Where the engine finds more than one saturation point, the one nearest
HYSYS's is shown. At 1000 MPa the engine's VF = 0 flash returned 1.1e5 K (PR76) and 6.2e4 K (PR78): not physical, an
engine follow-up (a saturation flash should refuse such a temperature).

With PR78 the two agree within 0.03 K at 0.5 and 1 MPa. From 2 to 35 MPa HYSYS's VF = 0 points lie inside the engine's
PR78 two-phase region: the feed is unstable on both sides, 0.05 K below and above (tm -7e-4 to -5.6e-2), and a PT flash
1 K away splits it with a vapour fraction of 0.12 to 0.55. By the engine's stability test they are not stable
saturation points of this fluid. The engine's own points pass the +-0.05 K test, but by small margins in the
dense region (from 2 MPa up, tm on the stable side is only 1.6e-8 to 2.7e-6). HYSYS's own stability was not examined.

## HYSYS's envelope utility

Cricondenbar 4.556 MPa, cricondentherm 644.39 K, no critical point. HYSYS's own flashes have dew points up to 40 MPa,
so the utility's trace is truncated. Recorded as HYSYS's behaviour, not compared.
This three-group fluid's line closes in the engine (critical point 230.63 K, 23.67 MPa), so R17b does not test the open
dew line of D156 Q-H1.

| File | Bytes | SHA-256 |
|---|---|---|
| `raw/sat_out.json` | 2294 | `e865aa2d7541ccb6928520851897b0ce7f2a03b743458652bc1f4ea8373d039d` |
| `raw/env_out.json` | 5310 | `288f25270282916bbb25dde772b07cf50cdbe36e061985ec191311447e2a2ecc` |
| `raw/kijdiff.json` | 9721 | `530ee9e717240422e07c69314a0857ad9730dd7f8434dc11e3302a18aa54f1ce` |
