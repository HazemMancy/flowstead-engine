# Flowstead Engine: thermodynamics and flash design

This document is the specification for `fs-thermo` and `fs-flash`. It gives every equation and algorithm with its
literature source, so it can be implemented without re-deriving anything. Where a number is given to many digits it
was checked by two independent calculations (`validation/reference/cubic_reference.py` and a second
Peng-Robinson implementation; see `docs/VALIDATION.md`).

Symbols: `T` K, `P` Pa, `v` molar volume m3/mol, `V` total volume m3, `n_i` mole numbers, `n` total moles,
`x_i` mole fractions of a phase, `z_i` feed mole fractions, `R = 8.314462618 J/(mol K)`, `C` number of components.
"ln" is the natural logarithm. All functions through `fs-numerics::math` (ARCHITECTURE section 8).

References are listed in section 14 and cited as [PR76], [MM07] and so on.

Two kinds of content, treated differently:

- Equations of sections 1 to 3 and 6 to 8 were derived and cross-checked numerically for this document
  (the check values come from two independent implementations that agree to 12 digits). Implement them as written.
- Correlation constants quoted from the literature (COSTALD coefficients in 4.4, volume-shift coefficients in 4.3,
  the Wilson constant, the phase-label criterion in 4.5; the water alpha constants in 1.2 are confirmed against
  HYSYS but not yet against the paper) were written from the published sources without the
  paper open in this session. Before any of them enters `data/` or code, the implementer checks it against the
  cited paper and records the table or equation number in the source note. A mismatch is reported to the owner
  and fixed here first. The same applies to the pseudo-component correlations of `crates/components/src/hypo.rs`
  (Riazi-Daubert 1980 and 1987, Kesler-Lee 1976, Lee-Kesler 1975, Twu 1984, Edmister 1958; task M1-10, D43):
  they entered code before the check, so task M2-7 covers them. Checked 2026-11-14 (D47): Kesler-Lee 1976 (MW,
  Tc, Pc, omega), the Lee-Kesler and Edmister omega forms and Riazi-Daubert 1980 (Pc, Vc), against two secondary
  sources; Riazi-Daubert 1987, Twu 1984 and Lee-Kesler 1975 remain for M2-7 (originals now available).
  All checked 2026-11-14 (M2-7, D53): the list is `data/LITERATURE_CONSTANTS.md`; two differences are with the
  owner (the range of the water alpha, the Riazi-Daubert 1987 molar-mass constants).
  Checked 2026-11-14 (D50): the phase-label criterion of 4.5 against [VO11]; its formula was incomplete and is
  corrected. Checked 2026-11-14 (D49): the COSTALD constants of 4.4 against [HT79] Table 2 and [T82] Table 1, the SRK shift and
  the Yamada-Gunn Z_RA of 4.3 against [P82]. Not yet checked: the PR shift constants of [PCS14].

---

## 1. The cubic equation of state

### 1.1 General form

One form covers Peng-Robinson and Soave-Redlich-Kwong [MM07 ch. 3]:

```
P = R T / (v - b)  -  a(T) / ((v + d1 b)(v + d2 b))
```

| Model | d1 | d2 | Omega_a | Omega_b |
|---|---|---|---|---|
| PR, PR78 [PR76] | 1 + sqrt(2) | 1 - sqrt(2) | 0.45723552892138218 | 0.077796073903888455 |
| SRK [S72] | 1 | 0 | 0.42748023354034140 | 0.086640349964957721 |

The Omega values are the exact solutions of the critical-point conditions to full double precision, not the rounded
0.45724 / 0.07780 and 0.42748 / 0.08664. Decision D7: use the exact values; the difference from the rounded ones is
below 1e-5 relative and is below every validation tolerance.

### 1.2 Pure-component parameters

```
a_ci = Omega_a R^2 Tc_i^2 / Pc_i
b_i  = Omega_b R Tc_i / Pc_i
alpha_i(T) = [1 + m_i (1 - sqrt(T / Tc_i))]^2
a_i(T) = a_ci alpha_i(T)
```

`m_i` as a function of the acentric factor `w`:

| Model | m(w) | Source |
|---|---|---|
| PR | 0.37464 + 1.54226 w - 0.26992 w^2 | [PR76] |
| PR78 | as PR for w <= 0.49; 0.379642 + 1.48503 w - 0.164423 w^2 + 0.016666 w^3 for w > 0.49 | [PR78]; coefficients verified from Pedersen et al. (2024) Eq. 4.42 and Whitson and Brulé Eq. 4.22 (D54); limit 0.49 as printed on p. 108 (D69) |
| SRK | 0.480 + 1.574 w - 0.176 w^2 | [S72] |

Diethylene glycol alone has one more constant k1 (D180; `alpha_k1`, 0.2721 PR, 0.2534 PR78, 0.2000 SRK), our fit to its vapour pressures:

```
sqrt(alpha) = 1 + m (1 - sqrt(Tr)) + k1 f(Tr),   f = (1 - Tr)(0.7 - Tr)                          for Tr <= 1
                                                f = u (0.3 + (1 + 0.3 g) u) exp(-g u), u = Tr - 1  for Tr > 1,  g = 4
```

The first line has the form of Stryjek and Vera 1986: f is zero at Tr = 0.7, so the acentric factor keeps its definition. The second is ours: value, slope and second
derivative join at Tc, so H, S and Cp have no step there, and f dies out. g is a choice, not from a source.

Water in Peng-Robinson (decisions D22, D29). For water the alpha function is the water-specific one of Peng and
Robinson [PR80], as HYSYS's Peng-Robinson uses it (established from 56 HYSYS saturation points, VALIDATION 8.5):

```
sqrt(alpha_w) = A + B (1 - sqrt(Tr)),   A = 1.0085677,  B = 0.82154        for Tr < 0.85
sqrt(alpha_w) = 1 + m_hi (1 - sqrt(Tr))                                    for Tr >= 0.85
```

The switch is on `Tr` (0.85 Tc = 550.0 K for Tc = 647.096 K), not on `sqrt(Tr)`. With `s = A + B (1 - sqrt(Tr))`:
`a = a_c s^2`, `da/dT = -a_c B s / sqrt(T Tc)`, `d2a/dT2 = a_c B (A + B) / (2 T sqrt(T Tc))` (the general formulas
below with `m -> B` and `1 + m -> A + B`).

`m_hi`: by default the general `m(omega)` of the table above. HYSYS behaves as if `m_hi = 0.87865` (its acentric
factor 0.3440 would give 0.87324); the difference is +0.24 to +0.32 % in saturation pressure between 280 and
300 C. `WaterAlpha` therefore carries `{ a, b, tr_switch, m_hi: Option<f64> }`; validation cases that compare with
HYSYS pass 0.87865, and the shipped default is the general m(omega) (D31).

HYSYS's switch is not at `Tr = 0.85` (R12b, R12c; D104): its water enthalpy at 20 MPa drops between 277.10 and
277.11 C, Tr 0.8500708 to 0.8500863 with its Tc 647.29901 K. `sqrt(Tr) = 0.922` (Tr 0.850084, 277.1085 C) falls in
that bracket, so `PR1980_HYSYS` switches there (`HYSYS_SQRT_TR_SWITCH`). The rule is inferred from HYSYS, not
documented by it. HYSYS parity only: the shipped default `PR1980` keeps `Tr = 0.85`, since no HYSYS-derived value is
an engine constant (D25).

The two branches do not join at `Tr = 0.85`: `sqrt(alpha)` drops from 1.07269 to about 1.0686 and `a` by about
0.8 %. This is as HYSYS behaves (its saturated-liquid entropy falls between 275 and 280 C). Consequences the
implementation must handle, because a discontinuous `a(T)` breaks the assumptions of section 8.5:
- water properties are not continuous in T at 0.85 Tc: enthalpy and entropy of a water-rich phase jump there;
- a PH or PS flash whose solution lies at the jump has no exact solution: the solver must detect a bracket that
  closes on `T = 0.85 Tc_w` with a residual that does not vanish, return the temperature of the jump with the
  side that is closer in the specified property, and attach a note saying so (never report "not converged" and
  never iterate forever);
- derivatives with respect to T are one-sided at the switch; never difference across it.
- **Corrected (owner's ruling on D71):** the two bullets above assumed an upward jump. With `PR1980` and
  `PR1980_HYSYS` the enthalpy and entropy jump **down** at the switch (water liquid at 20 MPa: -389 J/mol,
  -0.95 J/(mol K); vapour at 1 MPa: -3.7 J/mol). A value inside the jump then has two solutions, one on each side
  of the switch, up to about 4 K apart for the liquid. The PH / PS flash returns the state **below** the switch as
  primary (D11's lower-temperature rule), keeps the other as `EnergyFlash::alternative` (T, vapour fraction), and
  adds a note naming the switch, both temperatures and the gap; never two primary answers. The "no exact
  solution, closer side" handling stays for an upward jump. HYSYS check: R12.
`WaterAlpha::Soave` gives the plain general form (continuous). The constants A and B are confirmed against HYSYS
to 1e-6 in `sqrt(alpha)`; they agree with Peng and Robinson (1980) Eq. 6 (D53). The paper applies the
form for `sqrt(Tr) < 0.85` (Tr < 0.7225), where the two branches nearly join; the switch at Tr = 0.85 here is
HYSYS's behaviour, derived from the owner's HYSYS runs and kept as the default; `WaterAlpha::PR1980_PAPER` gives the
paper's switch (D54).
SRK keeps the Soave form for water until a HYSYS SRK value says otherwise.

For every other compound the Soave alpha form is used at all temperatures, including above the critical temperature (the original papers do
the same). Alternative alpha functions for hydrogen and helium (Twu, Boston-Mathias) are out of scope until a
validation case shows the need; then a new decision.

Temperature derivatives of `a_i` (exact):

```
s_i      = 1 + m_i (1 - sqrt(T/Tc_i))
a_i      = a_ci s_i^2
da_i/dT  = - a_ci m_i s_i / sqrt(T Tc_i)
d2a_i/dT2 = a_ci m_i (1 + m_i) / (2 T sqrt(T Tc_i))
```

`s_i` can become negative at very high reduced temperature (`sqrt(Tr) > 1 + 1/m`); `a_i = a_ci s_i^2` stays
positive and the formulas above remain valid. `sqrt(a_i)` in the mixing rule is then `sqrt(a_ci) |s_i|`.

### 1.3 Mixing rules (van der Waals one-fluid)

```
a_ij = (1 - k_ij) sqrt(a_i a_j),   k_ij = k_ji,   k_ii = 0
a    = sum_i sum_j x_i x_j a_ij
b    = sum_i x_i b_i
k_ij(T) = k0_ij + k1_ij T + k2_ij / T        (k1 = k2 = 0 unless the table gives them)
```

Temperature derivatives of `a_ij` (with `r = sqrt(a_i a_j)`, primes = d/dT):

```
r'  = (a_i a_j' + a_j a_i') / (2 r)
r'' = (2 a_i' a_j' + a_i a_j'' + a_j a_i'') / (2 r)  -  (a_i a_j' + a_j a_i')^2 / (4 r^3)
a_ij'  = (1 - k_ij) r'  - k_ij' r
a_ij'' = (1 - k_ij) r'' - 2 k_ij' r' - k_ij'' r
k_ij' = k1 - k2 / T^2,   k_ij'' = 2 k2 / T^3
```

### 1.4 Dimensionless form and the cubic in Z

```
A = a P / (R T)^2,   B = b P / (R T),   Z = P v / (R T)
u = d1 + d2,   w = d1 d2              (PR: u = 2, w = -1;  SRK: u = 1, w = 0)

Z^3 + c2 Z^2 + c1 Z + c0 = 0
c2 = (u - 1) B - 1
c1 = A + w B^2 - u B (B + 1)
c0 = -(A B + w B^2 (B + 1))
```

PR: `Z^3 - (1 - B) Z^2 + (A - 3B^2 - 2B) Z - (A B - B^2 - B^3) = 0`.
SRK: `Z^3 - Z^2 + (A - B - B^2) Z - A B = 0`.

### 1.5 Solving the cubic (`fs-numerics::cubic_real_roots`)

1. Depressed cubic: `p = c1 - c2^2/3`, `q = 2 c2^3/27 - c2 c1/3 + c0`, `D = q^2/4 + p^3/27`.
2. `D > 0`: one real root `t = cbrt(-q/2 + sqrt(D)) + cbrt(-q/2 - sqrt(D))`.
   `D <= 0`: three real roots `t_k = 2 sqrt(-p/3) cos(theta/3 - 2 pi k/3)`, `k = 0, 1, 2`,
   `theta = acos(clamp(3q / (p * 2 sqrt(-p/3)), -1, 1))`. If `p = 0` then `t = cbrt(-q)` (triple root).
3. `Z = t - c2/3`.
4. Polish every root with Newton on the original polynomial `f(Z) = ((Z + c2) Z + c1) Z + c0`,
   `f'(Z) = (3Z + 2 c2) Z + c1`: at most 8 steps, stop when `|dZ| < 1e-15 max(1, |Z|)` or `f'(Z) = 0`.
   Polishing removes the cancellation error of the closed form, which is severe for liquid roots at low pressure
   (`Z ~ 1e-4`).
5. If step 2 gave one real root, divide it out and check the remaining quadratic: a discriminant within
   `64 eps (b^2 + 4|c|)` of zero is a double root (lost to rounding otherwise; D32); a positive one gives two more
   roots, each polished.
6. Discard roots with `Z <= B` (not physical: `v <= b`). Sort ascending.

At least one root with `Z > B` always exists for `A > 0`, `B > 0` because `f(B) < 0` and `f -> +inf`. If the
closed form loses it to rounding (possible only when a root sits within about 1e-12 of `B`), fall back to
bisection on `[B (1 + 1e-14), max(2, 2B + 2)]`. If that also fails return `ThermoError::NoRoot`.

### 1.6 Root selection

- `RootChoice::Vapour`: the largest root. `RootChoice::Liquid`: the smallest root.
  If only one root exists both return it. The flash decides what the phase is; the EOS only reports `n_roots`.
- `RootChoice::MinGibbs`: when there are three roots, evaluate the reduced residual Gibbs energy of the largest
  and the smallest (the middle root is mechanically unstable and never used):

```
g(Z) = Z - 1 - ln(Z - B) - A / ((d1 - d2) B) * ln((Z + d1 B) / (Z + d2 B))
```

  and return the root with the lower `g`. On an exact tie return the larger root (deterministic rule).
  `g = sum_i x_i ln(phi_i)` is the residual Gibbs energy over `RT` at fixed composition, so the comparison is
  valid for mixtures.

Stability analysis and single-phase property evaluation use `MinGibbs`. Inside a two-phase iteration the vapour
phase uses `Vapour` and the liquid phase `Liquid`.

### 1.7 Cubic-plus-association (CPA; kernel only, D182)

`fs_thermo::cpa::CpaEos` is the engine's SRK plus hydrogen bonds between sites, `F = F_SRK + sum_i n_i sum_A (ln X_Ai - X_Ai / 2 + 1/2)`, in the
simplified form `g = 1 / (1 - 1.9 eta)`, `eta = b rho / 4` (Kontogeorgis et al. 1999). Volume and composition enter the bonds only through the
moles of the sites and `u = g / V = 1 / (V - 0.475 B)`. The term is the stationary value of `Q(X) = sum m_A (ln X_A - X_A + 1) - u W(X)`,
`W = 1/2 sum sum m_A m_B X_A X_B E_AB(T)`, so its first derivatives are those of `Q` at fixed `X`, and the second ones (and the third ones of the
parameter of 4.5) need only the first derivatives of `X`, from one Cholesky factor (after Michelsen and Hendriks 2001). They are added to the
`Helmholtz` struct of section 3, and everything of 3.5 and 3.6 follows. Site fractions: closed form for one compound with equal sites, else three
damped substitutions and then second-order ascent of `Q`; not converged is an error. Volume: the unknown is `q = b / (v - b)`, in which the
repulsion is linear and `P` bends first down, then up. Newton starts from a lower bound of every root (`b P / (R T)`) and from an upper bound, and each side
finds its root or a slope that is not positive, which means that phase has none. Nothing is kept between calls. When nothing in the mixture can bond,
the SRK code alone runs, to the last bit; an absent compound that would bond to a present one gets the value of a trace. Parameters come from the
caller, or from the database by `cpa::pairs::from_database` (D185): the pure constants of `[cpa]` in the compound files and the pairs of
`cpa/pairs.rs`. A compound or a pair of an associating compound without data is an error, never a default. No package uses the model yet.

---

## 2. Fugacity coefficients

Closed form [PR76; MM07 ch. 3], with `L = ln((Z + d1 B) / (Z + d2 B)) / (d1 - d2)`:

```
ln(phi_i) = (b_i / b)(Z - 1) - ln(Z - B) - (A / B) (2 sum_j x_j a_ij / a - b_i / b) L
```

For SRK `d1 - d2 = 1` and `L = ln(1 + B/Z)`. For PR `d1 - d2 = 2 sqrt(2)`.

Numerical note (amended 2026-11-14, D46): evaluate the logarithm as `ln_1p((d1 - d2) B / (Z + d2 B))`. Written as
`ln((Z + d1 B) / (Z + d2 B))` it loses a relative `eps / B` when `B` is small (5e-12 at `B = 4e-5`, found by
comparing with section 3). With `ln_1p` no series is needed for the ideal-gas limit (`L / B -> 1 / Z`,
`ln(phi_i) -> 0`); the series first given here for `B < 1e-10` is dropped.

Check values (PR, methane, Tc 190.564 K, Pc 4.5992 MPa, w 0.01142, 300 K, 5 MPa): `Z = 0.9018278227`,
`ln(phi) = -0.1038378299`.

---

## 3. Analytical derivatives through the reduced residual Helmholtz function

All derivatives used by the Newton flash, the state-function flashes and the envelope come from one function,
the reduced residual Helmholtz energy `F(T, V, n) = A^r(T, V, n) / (R T)` [MM07 ch. 2 and 3]. This is the only
route allowed: do not differentiate the closed form of section 2 by hand.

### 3.1 F for the general cubic

```
B = sum_i n_i b_i                         (extensive co-volume, m3)
D = sum_i sum_j n_i n_j a_ij(T)           (extensive energy parameter)
g = ln(1 - B/V)
f = ln((V + d1 B) / (V + d2 B)) / (R B (d1 - d2))

F = -n g - D f / T
```

(In this section `B` and `D` are the extensive quantities above, not the dimensionless `A`, `B` of section 1.4.)

### 3.2 Partial derivatives of F with respect to (n, T, V, B, D)

```
g_V  = B / (V (V - B))            g_B  = -1 / (V - B)
g_VV = -1/(V - B)^2 + 1/V^2       g_BV = 1/(V - B)^2          g_BB = -1/(V - B)^2

f_V  = -1 / (R (V + d1 B)(V + d2 B))
f_B  = -(f + V f_V) / B
f_VV = [ -1/(V + d1 B)^2 + 1/(V + d2 B)^2 ] / (R B (d1 - d2))
f_BV = -(2 f_V + V f_VV) / B
f_BB = -(2 f_B + V f_BV) / B

F_n  = -g
F_T  = D f / T^2
F_V  = -n g_V - D f_V / T
F_B  = -n g_B - D f_B / T
F_D  = -f / T

F_nV = -g_V          F_nB = -g_B
F_TT = -2 F_T / T    F_BT = D f_B / T^2     F_DT = f / T^2      F_TV = D f_V / T^2
F_BV = -n g_BV - D f_BV / T
F_BB = -n g_BB - D f_BB / T
F_BD = -f_B / T      F_DV = -f_V / T
F_VV = -n g_VV - D f_VV / T
F_nn = F_nT = F_nD = F_DD = 0
```

(`f` is homogeneous of degree -1 in `(V, B)`; the relations for `f_B`, `f_BV`, `f_BB` follow from Euler's theorem.)

Numerical form (added 2026-11-14 by task M2-3, D46). The expressions above are exact but three of them subtract
nearly equal numbers when `eps = B/V` is small (a gas at low pressure): `f_B` loses a relative `eps^-1`, `f_BB`
`eps^-2`, and `f_VV` as written `eps^-1`. Implement instead, with `p1 = V + d1 B`, `p2 = V + d2 B`, `u = d1 + d2`,
`w = d1 d2`:

```
g    = ln_1p(-eps)
f_VV = (p1 + p2) / (R p1^2 p2^2)
f_BV = (u V + 2 w B) / (R p1^2 p2^2)
f    = phi(eps) / (R V),   f_B = phi'(eps) / (R V^2),   f_BB = phi''(eps) / (R V^3)
phi(eps) = ln((1 + d1 eps) / (1 + d2 eps)) / ((d1 - d2) eps)
         = sum_k (-1)^k s_k eps^k / (k + 1),   s_0 = 1, s_1 = u, s_k = u s_(k-1) - w s_(k-2)
```

For `eps < 0.02` use the series (24 terms; `|d1 eps| < 0.05`) for `phi`, `phi'`, `phi''`; above it the closed
forms `phi' = -(phi - 1/q) / eps`, `phi'' = -(2 phi' + (u + 2 w eps) / q^2) / eps`, `q = (1 + d1 eps)(1 + d2 eps)`
(the Euler relations in these variables; at `eps = 0.02` they lose 1e-14 and 3e-13). The two join to 1e-11.

### 3.3 Composition and temperature derivatives of B and D

```
B_i  = b_i                        B_ij = 0
D_i  = 2 sum_j n_j a_ij           D_ij = 2 a_ij
D_T  = sum_i sum_j n_i n_j a_ij'  D_TT = sum_i sum_j n_i n_j a_ij''
D_iT = 2 sum_j n_j a_ij'
```

### 3.4 Total derivatives of F(T, V, n)

```
dF/dn_i        = F_n + F_B B_i + F_D D_i
dF/dT          = F_T + F_D D_T
dF/dV          = F_V
d2F/dn_i dn_j  = F_nB (B_i + B_j) + F_BD (B_i D_j + B_j D_i) + F_BB B_i B_j + F_D D_ij
d2F/dn_i dT    = (F_BT + F_BD D_T) B_i + F_DT D_i + F_D D_iT
d2F/dn_i dV    = F_nV + F_BV B_i + F_DV D_i
d2F/dT2        = F_TT + 2 F_DT D_T + F_D D_TT
d2F/dT dV      = F_TV + F_DV D_T
d2F/dV2        = F_VV
```

### 3.5 Pressure, fugacity coefficients and their derivatives [MM07 ch. 2, Table 6]

```
P            = -R T dF/dV + n R T / V
dP/dV        = -R T d2F/dV2 - n R T / V^2                        (T, n constant)
dP/dT        = -R T d2F/dT dV + P / T                            (V, n constant)
dP/dn_i      = -R T d2F/dn_i dV + R T / V                        (T, V constant)
Vbar_i       = -(dP/dn_i) / (dP/dV)                              partial molar volume

ln(phi_i)            = dF/dn_i - ln(Z),     Z = P V / (n R T)
d ln(phi_i)/dT |P,n  = d2F/dn_i dT + 1/T - Vbar_i (dP/dT) / (R T)
d ln(phi_i)/dP |T,n  = Vbar_i / (R T) - 1/P
d ln(phi_i)/dn_j |T,P = d2F/dn_i dn_j + 1/n + (dP/dn_i)(dP/dn_j) / (R T dP/dV)
```

The last matrix is symmetric and satisfies `sum_i n_i d ln(phi_i)/dn_j = 0` (Gibbs-Duhem). Both are tested.

Usage: at given `(T, P, x)` solve the cubic for `Z`, set `n = 1`, `V = Z R T / P`, then evaluate the above.

### 3.6 Residual properties [MM07 ch. 2]

Residual = real fluid minus ideal gas. First at the same `(T, V, n)`:

```
S^r(T,V,n) = -R (T dF/dT + F)
Cv^r       = -R T^2 d2F/dT2 - 2 R T dF/dT
```

then at the same `(T, P, n)`, which is what the engine reports and uses:

```
H^r(T,P) = -R T^2 dF/dT + P V - n R T
S^r(T,P) = S^r(T,V,n) + n R ln(Z)
G^r(T,P) = R T sum_i n_i ln(phi_i)  =  H^r - T S^r
Cp^r     = Cv^r - T (dP/dT)^2 / (dP/dV) - n R
```

Closed forms for one mole, for the unit tests (with `L` of section 2, `a' = da/dT`, `a'' = d2a/dT2` of the mixture):

```
H^r  = R T (Z - 1) + (T a' - a) L / b
S^r  = R ln(Z - B) + a' L / b
Cv^r = T a'' L / b
dP/dT|v = R/(v - b) - a' / ((v + d1 b)(v + d2 b))
dP/dv|T = -R T/(v - b)^2 + a (2v + (d1 + d2) b) / ((v + d1 b)(v + d2 b))^2
```

(here `B` is the dimensionless one of section 1.4.)

Check values (PR, methane as above, 300 K, 5 MPa): `H^r = -902.357957 J/mol`, `S^r = -2.14450410 J/(mol K)`,
`Cp^r = 5.66931949`, `Cv^r = 0.59911316 J/(mol K)`.

---

## 4. Derived single-phase properties

For one mole of a phase with ideal-gas heat capacity `Cp0` (section 6):

```
Cp = Cp0 + Cp^r
Cv = Cp0 - R + Cv^r
speed of sound:   w^2 = -(v^2 / M) (Cp / Cv) (dP/dv)|T            M in kg/mol
Joule-Thomson:    mu_JT = (T (dv/dT)|P - v) / Cp,   (dv/dT)|P = -(dP/dT)|v / (dP/dv)|T
isothermal compressibility:  kappa_T = -1 / (v (dP/dv)|T)
isobaric expansivity:        beta_P  = (dv/dT)|P / v
```

### 4.1 Where a property is reported

| Property | Vapour | Liquid | Two or three phases (overall) |
|---|---|---|---|
| Z | yes | no ("Z is reported for a vapour phase only") | no |
| Speed of sound | yes | yes | no: `NotApplicable`, reason "single-phase property" (a homogeneous-equilibrium value may be added later as a separately named property) |
| Joule-Thomson coefficient | yes | yes | no |
| Cp, Cv | yes | yes | overall Cp as the mole-weighted phase value only, named as such; the effective heat capacity including phase change is a different quantity and is not reported under the same key |
| Density, H, S | yes | yes | yes (mixture rules, section 4.2) |

### 4.2 Overall properties of a multiphase stream

With phase mole fractions `beta_k`, molar volumes `v_k`, molar masses `M_k`:
`h = sum beta_k h_k`, `s = sum beta_k s_k`, `v = sum beta_k v_k`, `M = sum beta_k M_k`, `rho = M / v`.

### 4.3 Volume translation [P82]

Optional, off by default (decision D8; HYSYS's PR has none and reports liquid density from COSTALD).

```
v_t = v - c,   c = sum_i x_i c_i                 (c_i constant, independent of T)
```

Applied consistently, a constant shift changes: `v`, density; `ln(phi_i)` by `-c_i P / (R T)` for every phase
(so K-values and all phase equilibria are unchanged); `H` and `G` by `-c P`; nothing else (`S`, `U`, `Cp`, `Cv`
unchanged; speed of sound changes through `v`). The engine applies the shift after the equilibrium calculation,
to `v`, `rho`, `H`, `G` and the speed of sound.

`c_i` from the database when given with a source, else estimated and recorded as estimated:

```
SRK [P82]:  c_i = 0.40768 (R Tc_i / Pc_i) (0.29441 - Z_RA,i)
PR  [PCS14]: c_i = 0.50033 (R Tc_i / Pc_i) (0.25969 - Z_RA,i)
Z_RA,i = Rackett compressibility; if missing, Z_RA = 0.29056 - 0.08775 w_i   [YG73]
```

As built (D49, D51): the SRK line and Z_RA checked against [P82] Eq. 8 and p. 11; the PR line is Eq. 4.49 of
Pedersen, Christensen and Shaikh, 3rd ed., CRC Press, 2024 (section 4.5; SRK: Eq. 4.46; Z_RA: Eq. 4.47), stated
there for nonhydrocarbons and hydrocarbons lighter than C7. This is the default when a shift is on. Alternative
for PR: Jhaveri and Youngren (1988), `c_i = s_i b_i`, Table 1 (C1 to n-C6) and `s = 1 - d / M^e` (Eq. 18,
Table 2) for heavier hydrocarbons; no values for nonhydrocarbons. The method is stated in the notes of each
result. A shift also changes the Joule-Thomson coefficient, through `H`.

C7+ (D69; Pedersen et al. 2024, section 5.1.2): for a component given its density at 15 C, `c_i = V_i^EOS(288.15 K,
1 atm) - M_i / rho_i` (Eq. 5.6, sign as required by Eq. 4.44 and the text on p. 130; the printed sign is inconsistent; D69), so the shifted EOS
reproduces `rho_i` at 15 C. Option, temperature dependent (Eq. 5.9): `c_i = c0_i + c1_i (T - 288.15)`, `c1_i` from
the density Eq. 5.7 gives at 353.15 K. With `dc/dT` nonzero, `S` gains `P dc/dT`, `H` gains `-P (c - T dc/dT)`,
`(dP/dT)_v` gains `(dP/dv)_T dc/dT` (so `Cv`, speed of sound, Joule-Thomson follow); `Cp` is unchanged (linear
`c`); `ln phi_i` moves by `-c_i(T) P / (R T)`, so K-values are unchanged. Off by default (D8).

### 4.4 Liquid density method

`LiquidDensityMethod::Costald` (default, decision D8) replaces the liquid phase molar volume by COSTALD
[HT79; T82]:

```
V_s / V* = V_R0 [1 - w_SRK V_Rd]
V_R0 = 1 + a (1 - Tr)^(1/3) + b (1 - Tr)^(2/3) + c (1 - Tr) + d (1 - Tr)^(4/3)     0.25 < Tr < 0.95
V_Rd = (e + f Tr + g Tr^2 + h Tr^3) / (Tr - 1.00001)                                0.25 < Tr < 1.0
a = -1.52816, b = 1.43907, c = -0.81446, d = 0.190454, e = -0.296123, f = 0.386914, g = -0.0427258, h = -0.0480645
```

Mixtures [HT79]: `Tcm = sum_i sum_j x_i x_j V*_ij Tc_ij / V*m`, `V*_ij Tc_ij = sqrt(V*_i Tc_i V*_j Tc_j)`,
`V*m = (1/4) [sum x_i V*_i + 3 (sum x_i V*_i^(2/3)) (sum x_i V*_i^(1/3))]`, `w_m = sum x_i w_SRK,i`.
Compressed liquid (Thomson et al. [T82]): `V = V_s [1 - C ln((B + P)/(B + P_s))]` with the paper's generalized
`B(Tr, w)` and `C(w)`; `P_s` from the paper's generalized vapour pressure for the mixture. The implementer copies
the remaining coefficients from [T82] into `data/` with the citation. As built (D49), in
`crates/thermo/src/density.rs` with the citation: [T82] Eq. 6 `B/Pc = -1 + a tau^(1/3) + b tau^(2/3) + d tau +
e tau^(4/3)`, `tau = 1 - Tr`, `e = exp(f + g w + h w^2)`, `C = j + k w`, a = -9.070217, b = 62.45326,
d = -135.1102, f = 4.79594, g = 0.250047, h = 1.14188, j = 0.0861488, k = 0.0344483; `Pcm = (0.291 - 0.080 w_m)
R Tcm / V*m`; `P_s` by [T82] Eqs. 19 to 23. Pure components use the same mixture formulas (continuous pure limit).
V* and omega_SRK: [HT79] Table 6 from the database (D51; 39 compounds); without them Eq. 26 (Table 8) and the
database omega, as estimates with a note. Hydrogen and helium: none (EOS volume). Polar compounds: a warning note.

As built since D65 and D70: the default pressure correction is not [T82] but Chueh-Prausnitz 1969 (Eqs. 5, 6,
n = 9), `rho = rho_s [1 + 9 beta_s (P - Ps)]^(1/9)`. Eq. 6 is evaluated at `Tcm` with V*m for vc and w_m (SRK) for
omega, and Ps is the liquid's bubble pressure. This is HYSYS parity identified from R11 (the paper itself uses vc
and the Pitzer omega). A liquid of a two-phase flash is at Ps and is not corrected. Options: the paper as
published (`CostaldCp69Published`, Kay averages of Tc, Vc, omega for a mixture); [T82] as above
(`CostaldThomson1982`).

`LiquidDensityMethod::Rackett` (D51): pure `v = (R Tc / Pc) Z_RA^(1 + (1 - Tr)^(2/7))`; mixtures (Spencer and
Danner, J. Chem. Eng. Data 18 (1973) 230, Eqs. 10, 11): `v = R (sum x_i Tc_i / Pc_i) Z_RAm^(1 + (1 - Tr)^(2/7))`,
`Z_RAm = sum x_i Z_RA,i`, `Tr = T / Tcm`, `Tcm = sum_i sum_j phi_i phi_j Tc_ij` with `phi_i = x_i Vc_i / sum x_j
Vc_j`, `Tc_ij = sqrt(Tc_i Tc_j)(1 - k_ij)`, `1 - k_ij = [sqrt(Vc_i^(1/3) Vc_j^(1/3)) / ((Vc_i^(1/3) +
Vc_j^(1/3))/2)]^3` (Chueh-Prausnitz, Eqs. 13 to 16). The same blend between `Tr_m` 0.90 and 0.95 applies.

Outside the valid range (`Tr_m >= 0.95`) COSTALD is not extrapolated: the liquid volume falls back to the EOS
(translated if a shift is on) and a note says so. To avoid a jump, blend linearly in `Tr_m` between 0.90 and 0.95
(decision D9; revisit when validated against data near the critical point).

**Water with ethylene, diethylene, triethylene or propylene glycol** (D180, `water_added`): `v = (1 - w) v_mix + w (x_w v_w + (1 - x_w) v_rest)`, `v_mix` the rule above for the whole liquid, `v_w` and `v_rest` the same rule for the water and for everything else on their own,
w the share of the glycols in everything but water, times a fade from 1 to 0 between reduced temperatures of 0.90 and 0.95 of either part. Default method only. No step where the water, the glycol or the rest goes to nothing.

**Phases with pseudo-components** (D164, `pseudo_density.rs`): Tc, Pc and omega of each pseudo-component, for density
only, from its boiling point and SG (Kesler-Lee, Lee-Kesler with the Watson-K omega above Tb/Tc 0.8; not the EOS's set, D165), whatever its EOS or the user gives; V* solved from its own density at
its datum and 1 atm, or its vapour pressure there if higher (no V* from Tr 0.98 on, D173); one factor on their V* so that at 60 F they add their own volumes; the pressure effect of [T82];
above `Tr_m` 0.90 the stretch `v = v_c - (v_c - v_EOS) (v_c - V_90) / (v_c - v_EOS,90)`, with `V_90` COSTALD's and
`v_EOS,90` the EOS volume at `0.90 Tcm` and the same pressure, and `v_c` the EOS critical volume (3.951 b PR, 3.847 b SRK).
It applies to every phase with `v_EOS < v_c` whatever its label, except aqueous ones; the blend below is not used there. Hydrogen,
helium, methanol and ethanol take their constants from [HT79] Table 6; monoethanolamine, methyl diethanolamine, propylene glycol, R134a and the glycols of D180 a V* solved from one density (D169); a user's component without constants adds `x_i` times
its EOS partial molar volume to COSTALD of the rest, up to half of the phase (above, the EOS volume; a warning from a quarter on).

**The default since D167** replaces the blend and the bubble pressure above for every phase of at most half water. Its
constants are those of D164, above; a user's component without any sends the phase to the EOS volume (D169). It applies by state: to a phase with `v_EOS < v_c`, `v_c = b Zc / Omega_b` (3.951 b PR, 3.847 b SRK), whatever its label.

```
Tr_m <= 0.95:  v = V_s(Tr_m) [1 + 9 beta_s (P - P_s)]^(-1/9)   for P > P_s, else V_s
               P_s = sum x_i min(Psat_i(T), 5 Pc_i), Psat_i by [T82] Eqs. 19 to 23 with Tc_i, Pc_i        beta_s: Eq. 6 with V*, w_SRK at max(Tr_m, 0.34)
Tr_m >  0.95:  v = v_c - (v_c - v_EOS(T)) (v_c - v_95) / (v_c - e_95)         v_95 the formula above, e_95 the EOS volume, both at Tr_m 0.95
```

A volume translation applies to every EOS volume here except in the test `v_EOS < v_c`. If `e_95` or `v_95` is not below `v_c` the EOS volume stands (not
met on any fluid scanned). Up to `Tr_m` 0.95 this is HYSYS's rule (D167); `costaldHysys` is HYSYS's above it too: `v = (1 - f) v(T) + f v_EOS`, `f = (Tr_m - 0.95) / 0.05`,
and `v_EOS` from `Tr_m` 1.0.

COSTALD changes only the reported liquid volume and density (and what depends on density: volume flow, velocities).
It does not change fugacities, enthalpy or entropy.

### 4.5 Vapour or liquid label of a single phase

Needed because the contract reports a vapour fraction and phase keys. The density of a mostly aqueous phase, the reported Z and the
transport methods are chosen by it (D163); h, s, u and the equilibrium itself do not depend on it.

1. Three real roots at `(T, P, x)`: the selected root tells: largest -> vapour, smallest -> liquid.
2. One real root: use the criterion of Venkatarathnam and Oellrich [VO11]:

```
Pi = v [ (d2P/dv dT) / (dP/dT)|v  -  (d2P/dv2)|T / (dP/dv)|T ]      Pi > 1 -> liquid,  Pi <= 1 -> vapour
d2P/dv dT = -R/(v - b)^2 + a' (2v + (d1 + d2) b) / ((v + d1 b)(v + d2 b))^2
d2P/dv2   = 2 R T/(v - b)^3 - 2 a g6 (g2^2 + g6 + g3^2),  g2 = 1/(v + d1 b), g3 = 1/(v + d2 b), g6 = g2 g3
```

Corrected 2026-11-14 (D50) against [VO11] Eq. 17 and Appendix A (Eqs. A.6 to A.15): the first version of this
section had only the first term. Criterion (Eqs. 15, 16) and `d2P/dv dT` (A.2) were right. [VO11] Sec. 4: a hot
gas can have Pi > 1 (PR nitrogen 700 K, 14.5 MPa: 1.031); as the paper prescribes, a single-root state with
Pi > 1 is a vapour when Pi <= 1 on the same isobar at a lower temperature (searched down to the Kay
pseudo-critical temperature, 32 geometric steps; below it no search). [VO11] Sec. 5.5 (real water below 320 K has
Pi < 1) does not arise with the cubic: PR water at 300 K has Pi 15.6.

Option for HYSYS parity only (D58): `LabelConvention::HysysStyle` replaces rule 2. A single-root state is liquid
when `Z < 0.3` and `P kappa_T < 0.1`, else vapour. This is HYSYS's documented convention as quoted in [VO11]
p. 226. It is not a physical criterion: dense CO2 at 320 K, 10 MPa (Z 0.39) becomes vapour. Rules 1 and 3 are
unchanged.

3. A phase from a converged two-phase flash keeps the label the flash gave it (the one with the larger `v / b` is the
   vapour, D163; Pedersen et al. (2024) p. 194 tell a gas from a liquid by `V / b`), whatever rule 2 would say.

4. A dense fluid that rule 2 calls a liquid is a gas above its critical temperature (D170). Expand it at constant `T` from
   its volume to its limit of stability, where the scaled Hessian of section 10 stops being positive definite. The sign
   of Heidemann and Khalil's cubic form there tells which way the new phase lies: looser, it boils and is a liquid;
   tighter, it condenses and is a gas; no limit, a gas. The form is 0 at a critical point, so the name changes exactly at
   the critical temperature, which need not be found. A cold liquid can drop a heavy second liquid before it boils, so
   below the mole-fraction average of the critical temperatures an exact critical temperature below `T` is required as
   well: the nearest one, solved from where the fluid begins to boil on cooling. A fluid without one keeps rule 2.

   A model without F(T, V, n), as Lee-Kesler-Plocker, is expanded by falling pressure (D231). With one root rule 2 is left
   out. `delta_ij + sqrt(z_i z_j) d(ln phi_i)/dn_j` at `T, P` stops being positive definite at the same limit, and the cubic
   form, its derivative along the eigenvector, has the same sign. A branch that ends with only a looser root left, or that
   is still dense at no pressure (Z < 0.001), is a liquid's. A search that fails is an error or says so; a flash or a
   stream then goes on with a name and a warning.

Of several phases only the first of the flash, the one with the largest `v / b`, can be the vapour: it is, if it is a gas by
rules 1, 2 or 4 (D163). A state at a given vapour fraction needs such a phase; a split into two liquids is refused.

A fluid above its cricondenbar and cricondentherm gets a label from rule 2 and a note "supercritical / dense phase:
the vapour or liquid label is a convention here". As built (D50): for a pure component (Tc, Pc); for mixtures the
note waits for the phase envelope (M3-5).

---

## 5. Units of the thermodynamic interface

`ThermoModel::eval` returns the untranslated `Z` and `v` and `ln(phi)`. `phase_props` applies section 4.3 or 4.4
and adds the ideal-gas part. Flash algorithms only ever see `eval` and `eval_with_derivs`.

---

## 6. Ideal gas and the enthalpy and entropy basis

### 6.1 Heat capacity forms

Three forms, each with analytic integrals (`CpIdealGas` in ARCHITECTURE 4.3).

Polynomial, `cp/R = a0 + a1 T + a2 T^2 + a3 T^3 + a4 T^4` [PPO01 App. A]:

```
int cp dT   = R [a0 T + a1 T^2/2 + a2 T^3/3 + a3 T^4/4 + a4 T^5/5]
int cp/T dT = R [a0 ln T + a1 T + a2 T^2/2 + a3 T^3/3 + a4 T^4/4]
```

Planck-Einstein, `cp/R = c0 + sum_k v_k (u_k/T)^2 e^(u_k/T) / (e^(u_k/T) - 1)^2` (ideal parts of the reference
equations of state, e.g. [SW91], [SW96]):

```
int cp dT   = R [c0 T + sum_k v_k u_k / (e^(u_k/T) - 1)]
int cp/T dT = R [c0 ln T + sum_k v_k ( (u_k/T) / (e^(u_k/T) - 1) + (u_k/T) - ln(e^(u_k/T) - 1) )]
```

(evaluate `1/(e^x - 1)` as `e^(-x) / (1 - e^(-x))` for `x > 30` to avoid overflow.)

Aly-Lee, `cp = A + B ((C/T)/sinh(C/T))^2 + D ((E/T)/cosh(E/T))^2` [AL81]:

```
int cp dT   = A T + B C coth(C/T) - D E tanh(E/T)
int cp/T dT = A ln T + B [ (C/T) coth(C/T) - ln(sinh(C/T)) ] - D [ (E/T) tanh(E/T) - ln(cosh(E/T)) ]
```

Outside `t_min..t_max` the value is still computed (the forms extrapolate smoothly) but the result carries a note
"ideal-gas heat capacity of <compound> used outside its fitted range (<range>)".

### 6.2 Basis (decision D10; owner's rule: HYSYS's basis)

`EnthalpyBasis::Formation` (default):

```
h_ig,i(T)  = Hf_i(ideal gas, 298.15 K) + int_298.15^T cp_i dT
s_ig,i(T, P_ref) = S_i(ideal gas, 298.15 K, P_ref) + int_298.15^T cp_i/T dT

h_ig(T, x)    = sum_i x_i h_ig,i(T)
s_ig(T, P, x) = sum_i x_i s_ig,i(T, P_ref) - R ln(P / P_ref) - R sum_i x_i ln(x_i)        (0 ln 0 = 0)

h(T, P, x) = h_ig(T, x) + H^r(T, P, x)
s(T, P, x) = s_ig(T, P, x) + S^r(T, P, x)
```

Entropy datum (decisions D23, D28). `s_ig,i(298.15 K, P_ref)` is data, one value per compound, selected by
`EntropyDatum`:

- `ThirdLaw`: absolute (third-law) ideal-gas entropy at 298.15 K and `P_ref` = 1 bar from the literature.
- `HysysCompatible`: HYSYS's datum, established in VALIDATION 8.5. HYSYS computes

```
s_ig,i(T, P) = M_i [ b ln T + 2 c T + (3/2) d T^2 + (4/3) e T^3 + (5/4) f T^4 + g ]  -  R ln(P / 1 kPa)
```

  from the coefficients of its own ideal-gas mass-enthalpy polynomial (kJ/kg, T in K) with g = 1 kJ/(kg K).
  In this engine that is one number per compound, `s_ig,i(298.15 K, 1 kPa)` (methane 221.91680, ethane 233.74541,
  propane 200.29440, water 212.08158, nitrogen 186.48370, CO2 210.88068 kJ/(kgmole K)), with `P_ref` = 1 kPa and
  the temperature dependence from the engine's own Cp. It has no physical reference state. It is the default
  (D31); a compound without a HYSYS datum falls back to `ThirdLaw` with a warning.

Gas constant: HYSYS uses R = 8.31432 J/(mol K) (VALIDATION 8.5); this engine keeps the CODATA value. The
difference (1.7e-5 relative) is allowed for in the tolerances of the HYSYS cases and is not configurable.

Entropy differences, isentropic calculations and every flash are the same under both, because the datum cancels at
fixed composition. Chemical equilibrium never uses this entropy: reactors work from Gibbs energies of formation
(`Hf`, `Gf` at 298.15 K, ideal gas), so a datum that is not third-law cannot corrupt an equilibrium constant.

Heats of formation: HYSYS's values are reproduced to its display precision by this basis (VALIDATION 8.3); which
tabulation supplies them is decision D24.

`EnthalpyBasis::IdealGas298`: the same with `Hf_i = 0` and `S_i = 0` (for comparison with the Flowstead
benchmarks' recorded values, which are on that basis).

A compound without `Hf` or `S` data makes the formation basis unavailable for that flowsheet: the solve still
runs, enthalpy and entropy are reported on `IdealGas298`, and a warning names the compound. Nothing is silently
set to zero (state changes and duties are unaffected by the basis unless there is a reaction; a reactor with a
compound lacking `Hf` is an error).

---

## 6A. Lee-Kesler-Plocker (D183)

`crates/thermo/src/lkp/`, not yet used by a flash or a package. A property is q = q0 + (omega_M / 0.3978)(qr - q0) of the simple and the reference fluid
of [LK75] (Eq. 3 to 16) at Tr = T / T_cM, Pr = P / p_cM, both fluids on the same side of the two-phase region. Mixing [PKP78]: v_cM = sum sum x_j x_k v_cjk,
T_cM = v_cM^-0.25 sum sum x_j x_k v_cjk^0.25 T_cjk, T_cjk = sqrt(T_cj T_ck) K_jk, v_cjk = (v_cj^(1/3) + v_ck^(1/3))^3 / 8, omega_M = sum x_j omega_j,
p_cM = z_cM R T_cM / v_cM, z_c = 0.2905 - 0.085 omega, also for v_cj. With f(a, b, omega) = ln phi of the mixture, a = ln Tr, b = ln Pr: f_a = -(H - H*) / RT,
f_b = Z - 1, f_aa = (H - H*) / RT - (Cp - Cp*) / R, and f_ab, f_bb from the slopes of Z. Then ln phi_i = f - f_a tau_i - f_b pi_i + f_omega (omega_i - omega_M),
where tau_i = n d ln T_cM / dn_i and pi_i = n d ln p_cM / dn_i; the derivatives by T, P and n_j follow by the chain rule. Hydrogen and helium have
T_c(T), p_c(T) of [GCP66], so tau and pi depend on T and H, Cp contain those slopes. There is no F(T, V, n), hence no critical point by [HK80].

**K_jk** (D230): fitted by the engine to measured bubble points for 16 pairs (`lkp::FITTED`, each with its DOIs and the value it replaces), else Table I of [PKP78],
else its Figures 10 to 13, else for hydrogen sulfide carbon dioxide's. The acentric factor of hydrogen and helium stays 0 as [GCP66] says, although 0 is what makes
pure hydrogen's Z 1.4 % high at 125 K and 150 atm: a value of -0.046 cures that and worsens hydrogen's bubble points.

## 6B. GERG-2008 (D184)

`crates/thermo/src/gerg/`, not yet used by a package. [KW12], Eq. 8 to 17, with mole numbers n and N = sum n_i: F(T, V, n) = sum n_i a_i(delta, tau) + (1/N) sum_(i<j) n_i n_j F_ij a_ij(delta, tau),
delta = W / (N V), tau = S / (N^2 T), W = N^2 / rho_r = sum n_i^2 / rho_ci + sum_(i<j) 2 beta_v gamma_v v_ij n_i n_j (n_i + n_j) / (beta_v^2 n_i + n_j), S = N^2 T_r likewise with Tc_i and sqrt(Tc_i Tc_j).
A term is n delta^d tau^t g(delta), g = 1, exp(-delta^c) or exp[-eta (delta - 1/2)^2 - beta (delta - 1/2)]. With u = ln delta, v = ln tau, G(u, v, n) = F: F_i = G_u u_i + G_v v_i + G_i, u_i = W_i / W - 1/N, v_i = S_i / S - 2/N;
F_V = -G_u / V, F_T = -G_v / T, and the second derivatives by the same rule. Z = 1 + G_u; dP/drho = R T (1 + G_u + G_uu) for one mole. R = 8.314472 J/(mol K) inside the model. Density roots count on two branches only: from zero density up, and from a dense
liquid down, each to the first dP/drho = 0; between them the pressure of such equations swings on false branches (docs/PACKAGES-DESIGN.md 4.3). When neither branch reaches P, the only rising root between them, if there is one, starts the flash (D184).

---

## 7. Phase stability analysis

Source: Michelsen [M82a]; [MM07 ch. 9 and 10].

### 7.1 Tangent plane distance

A feed `z` at `(T, P)` is stable if and only if, for every trial composition `w`,

```
TPD(w) = sum_i w_i [ln w_i + ln phi_i(w) - d_i] >= 0,      d_i = ln z_i + ln phi_i(z)
```

Unconstrained form with mole numbers `W_i > 0`:

```
tm(W) = 1 + sum_i W_i [ln W_i + ln phi_i(W) - d_i - 1]
```

Stationary points satisfy `ln W_i + ln phi_i(W) - d_i = 0`, and there `tm = 1 - sum_i W_i`. The feed is unstable
if any stationary point has `tm < 0` (`sum W_i > 1`).

`ln phi_i(z)` for `d_i` uses `RootChoice::MinGibbs`. Trial phases use `MinGibbs` as well.
Components with `z_i = 0` are removed before the analysis and restored afterwards with zero amounts.
Components with `z_i < 1e-100` are treated as absent.
An absent component changes no bit of any result (D169): it is no unknown of a flash, saturation point or envelope, and
neither its constants nor missing ones matter.

### 7.2 Initial trial compositions

Wilson K-values [W69]: `K_i = (Pc_i / P) exp[5.373 (1 + w_i)(1 - Tc_i / T)]`.

Trials, always in this order (determinism):

1. vapour-like: `W_i = z_i K_i`
2. liquid-like: `W_i = z_i / K_i`
3. ideal-gas-like: `ln W_i = d_i` (useful when the feed is liquid)
4. for the two-phase test of a hydrocarbon system: stop here.
   For multiphase work (section 9) also one pure-component trial for each of: water, CO2, H2S, methanol, glycols,
   the heaviest component (largest Tc) and the lightest (smallest Tc), if present with `z_i > 1e-12`:
   `W_i = 0.999` for that component and `0.001 z_j / (1 - z_i)` for the others. Of the components left, the two with the lowest
   `d_i = ln phi_i(pure) - ln x_i - ln phi_i(x)`, `x` the reference phase, if below 8 (D234): an oil in a glycol.
5. when a previous equilibrium is known (warm start or second pass of a multiphase flash): each existing phase
   composition, and `W_i = z_i K_i^(1/3)`, `z_i / K_i^(1/3)` using the current K-values.

### 7.3 Iteration for one trial

Successive substitution: `ln W_i <- d_i - ln phi_i(W / sum W)`.

- Do up to 4 successive-substitution steps, then switch to the second-order method.
- Second-order method in `alpha_i = 2 sqrt(W_i)` [M82a; MM07 ch. 10]:

```
gradient: g_i = sqrt(W_i) [ln W_i + ln phi_i(W) - d_i]
Hessian:  H_ij = delta_ij + sqrt(W_i W_j) (d ln phi_i / d W_j) + (1/2) delta_ij [ln W_i + ln phi_i - d_i]
```

  where `d ln phi_i / d W_j` is `d ln(phi_i)/d n_j` of section 3.5 evaluated with mole numbers `W`.
  Step: solve `(H + lambda I) d = -g` with `fs-numerics::modified_cholesky_solve` inside a trust region
  (Hebden / More: initial radius 1.0 in `alpha`; shrink by 4 if `tm` did not decrease and retry; expand by 2 after
  a step whose actual reduction is more than 0.75 of the predicted one). Keep `alpha_i > 0` by cutting the step so
  that no `alpha_i` falls below 10 % of its value.
- Converged when `max_i |ln W_i + ln phi_i(W) - d_i| < 1e-10`. Iteration limit 100 (successive substitution plus
  Newton); reaching the limit is reported, and the trial counts as "not converged" (a not-converged trial with
  `tm < -1e-6` still counts as proof of instability, because any `W` with negative `tm` proves it).

### 7.4 Trivial solution

A trial converging to `W = z` (`tm = 0`) says nothing. Detect early with Michelsen's test [M82a]: with

```
beta = sum_i (W_i - z_i) [ln W_i + ln phi_i(W) - d_i],     r = 2 tm / beta
```

if `tm < 1e-3` and `|r - 1| < 0.2`, the trial is heading to the trivial solution: abandon it. After convergence,
a stationary point with `sum_i (W_i/sum W - z_i)^2 < 1e-10` is the trivial one.

### 7.5 Verdict

- `Unstable` if any trial has `tm < -1e-9` (the tolerance is absolute on a quantity of order 1; near a phase
  boundary `tm` crosses zero linearly, so 1e-9 in `tm` is far below any reported precision in T or P).
  All distinct negative stationary points are returned, most negative first.
- `Stable` otherwise.

Check value: PR, kij = 0, C1/C2/C3 0.80/0.15/0.05 at 233.15 K, 3.0 MPa: the liquid-like trial converges to
`W = (0.2663435930, 0.3808830565, 0.5576051166)`, `tm = -0.2048317662`: unstable. At 300 K, 3.0 MPa the feed has a
single cubic root (`Z = 0.9029077521`) and every trial is trivial or positive: stable. SRK at the same state
(reference script, 2026-11-15): `W = (0.2586313652, 0.3836443972, 0.5782261562)`, `tm = -0.2205019185`; at
300 K stable, `Z = 0.9191000740`.

### 7.6 As built (task M3-2, D59)

`fs_flash::stability(model, T, P, z, &StabilityOptions)` returns the verdict, the feed's evaluation and a
report of every trial. `fs_flash::tm(model, T, P, z, W)` evaluates `tm` for any `W`: any negative value is a proof
of instability. Points where the code makes the design precise, or departs from it:

1. Trust region: the step solves `(H + lambda I) d = -g` with the smallest `lambda >= 0` that keeps `|d| <=
   radius` (More and Sorensen 1983), by `fs_numerics::trust_region_step`. That replaces "modified Cholesky inside
   a trust region", which gives no radius control. Radius 1, shrink by 4 on rejection, double after a ratio above
   0.75, as written in 7.3.
2. Michelsen's early trivial-solution test (7.4) is applied only while `tm >= 0`. With `tm < 0` near the feed, the
   trial is leaving the feed along a direction of negative curvature: that is instability in the making, and
   abandoning it would miss a narrow unstable region.
   It is also skipped while the trial is on the other root of the cubic (its Z more than a factor 2 from the
   feed's), which cannot reach the trivial solution: next to the bubble point of a near-azeotrope the vapour
   stationary point is within 0.01 in mole fraction of the feed with `tm` near 0, and the ratio test fired on the
   way there (D109).
3. At the end of the Newton iteration `tm` changes by less than its own rounding. An unshifted, uncut Newton
   step whose predicted reduction is below `1e-12 max(1, |tm|)` is therefore accepted when it lowers the
   residual, not `tm`.
4. Wilson `ln K` is limited to +-100, so that no trial amount overflows. Starting amounts are kept in
   `[1e-300, 1e300]`. A component missing from a supplied trial starts at 1e-30.
5. Trials with negative `tm` whose `W` agree to 1e-6 relative are reported once.

---

## 8. Two-phase flashes

### 8.1 Rachford-Rice

For given `K_i` and feed `z_i`, the vapour fraction `beta` solves [RR52]

```
f(beta) = sum_i z_i (K_i - 1) / (1 + beta (K_i - 1)) = 0
x_i = z_i / (1 + beta (K_i - 1)),   y_i = K_i x_i
```

`f` is monotonically decreasing between its asymptotes. Solve as follows (negative flash allowed [WM89]):

1. Window `beta_min = 1 / (1 - K_max)`, `beta_max = 1 / (1 - K_min)`. A root exists in the window when
   `K_max > 1 > K_min`. If all `K_i > 1` or all `K_i < 1` there is no two-phase solution for these K-values:
   report that to the caller (the caller decides: single phase or new K-values).
2. Tighter bounds (Leibovici and Neoschil [LN92]): `beta_min = max over i with K_i > 1 of (K_i z_i - 1)/(K_i - 1)`
   (if larger than the window minimum), `beta_max = min over i with K_i < 1 of (1 - z_i)/(1 - K_i)`.
3. Newton from the bracket midpoint (or from the previous iteration's `beta`), keeping a bracket: after each
   evaluation replace the bound on the side of the sign of `f`; if a Newton step leaves the bracket, bisect.
4. When `beta > 0.5` solve for the liquid fraction `1 - beta` instead (rewrite with `K_i' = 1/K_i`), so the small
   phase amount is computed directly and does not lose digits.
5. Converged when `|f| < 1e-15` or the bracket width is below `1e-15 max(1, |beta|)`. Limit 100 iterations.

Inside `flash_pt` the result is physical only for `0 <= beta <= 1`; values outside are kept during iteration
(negative flash) and resolved in section 8.2 step 6.

As built (task M3-1, D60): `fs_flash::rachford_rice(z, K, &RachfordRiceOptions) -> RachfordRice { TwoPhase(sol),
AllAboveOne, AllBelowOne }`. Points where the code makes the design precise or departs from it:

1. The form is chosen by the sign of `f(0.5)` (`f(0.5) > 0`: root above 0.5, liquid form). The liquid form's
   `c_i = 1/K_i - 1` is computed as `(1 - K_i) / K_i`; for `K` near 1, `1/K - 1` loses digits.
2. Newton runs on `h(u) = (1 + u c_max)(1 + u c_min) g(u)`, which has the root and sign of `g` but not its two
   bounding poles (both factors are positive inside the window). Derived here, not taken from a paper.
3. Converged also when the Newton step is below `1e-15 max(1, |u|)`, tested before the bracket test. A step
   under one ulp leaves `u` unchanged, and the strict bracket test would otherwise answer it with bisection.
   When `|f| < 1e-15`, one last Newton step is taken.
4. The residual target `|f| < 1e-15` cannot be met where `|f'| ulp(beta)` exceeds it (steep `f`). Then the step
   criterion ends the iteration, with `beta` at the f64 floor of the exact root. In 155 880 random roots inside
   [0, 1], 575 (0.37 %) end that way, the largest residual being 1.6e-13.
5. Both `beta` and the liquid fraction are returned. The smaller one is the unknown that was solved for, not
   `1 - ` the other.

### 8.2 PT flash

Sources: Michelsen [M82b]; [MM07 ch. 10].

Step 0. Validate input (`T > 0`, `P > 0`, `z_i >= 0`, `|sum z - 1| < 1e-6`, then normalise). One component:
go to section 8.6.

Step 1. Wilson K-values (or warm-start K-values if supplied). Rachford-Rice.

Step 2. If Rachford-Rice has a root, do 3 successive-substitution steps:

```
x, y from Rachford-Rice (normalised)
ln K_i <- ln phi_i^L(x) - ln phi_i^V(y)           liquid: RootChoice::Liquid, vapour: RootChoice::Vapour
```

then compute the Gibbs energy change of the split relative to the single-phase feed:

```
dG/RT = (1 - beta) sum_i x_i [ln x_i + ln phi_i^L(x) - d_i] + beta sum_i y_i [ln y_i + ln phi_i^V(y) - d_i]
```

If `0 < beta < 1` and `dG/RT < -1e-12`, a two-phase state with lower Gibbs energy exists: the feed is unstable;
go to step 4 with the current K-values.

Step 3. Otherwise run the stability analysis of section 7.
`Stable` -> single phase: evaluate with `MinGibbs`, label by section 4.5, done.
`Unstable` -> initial K-values from the most negative trial: if the trial is lighter than the feed
(`sum_i W_i M_i / sum W < M_feed`) `K_i = W_i / (z_i sum W)`, else `K_i = z_i sum W / W_i`.

Step 4. Accelerated successive substitution. Repeat: Rachford-Rice, fugacities, new `ln K`. After every 5
plain steps apply one dominant-eigenvalue extrapolation [CN75; M82b]:

```
dk  = ln K^(k) - ln K^(k-1),   dk1 = ln K^(k-1) - ln K^(k-2)
lambda = (dk . dk) / (dk . dk1)
if 0 < lambda < 1 (and |lambda - previous lambda| < 0.05 or it is the first estimate):
    ln K <- ln K^(k) + dk * lambda / (1 - lambda)
```

Accept the extrapolated point only if the Gibbs energy of the two-phase system did not increase; otherwise
discard it and continue with plain steps.

Step 5. Switch to Newton when either the largest `|d ln K_i|` of a step is below 1e-3, or 15 successive
substitution steps have been taken without convergence, or `lambda > 0.95` (slow convergence: near-critical).

Newton minimises the Gibbs energy with the vapour mole numbers `v_i` as variables (`l_i = z_i - v_i`,
`beta = sum v_i`) [MM07 ch. 10]:

```
gradient: g_i = ln(y_i phi_i^V) - ln(x_i phi_i^L)
Hessian:  H_ij = (1/beta) (delta_ij / y_i - 1) + (1/(1 - beta)) (delta_ij / x_i - 1)
               + (1/beta) Phi^V_ij + (1/(1 - beta)) Phi^L_ij
          Phi_ij = n_total * d ln(phi_i)/d n_j of that phase (section 3.5, per mole of phase)
step:     (H + lambda I) dv = -g       modified Cholesky + trust region, as section 7.3
```

The step must keep `0 < v_i < z_i`: cut the step length so that no `v_i` moves more than 90 % of the distance to
its bound. Accept a step only if the Gibbs energy decreases (it is a minimisation: every accepted
iterate has lower `G` than the one before, which is what makes Newton safe here).
As built (D109): when that cut is below 0.1, a successive-substitution step from the current phases is taken
instead if it lowers `G`. A trace component (n-eicosane at 1e-50 in an aqueous phase, equilibrium 1e-103) otherwise
cuts every step to a few per cent and shrinks only tenfold per iteration. An unshifted, uncut step whose predicted
decrease of G is below 1e-12 max(1, |dG|) is accepted when it lowers the fugacity residual, as in 7.6 item 3 (D109).

As built (D234): where the bound that cuts the step is not that of a trace, those substitution steps crawl. After 50
iterations without an answer a second round of 50 follows; in it 8 substitution steps in a row are followed by a Newton
step whose trust radius is half the cut step. In step 4 an extrapolated `ln K` whose K is zero or infinite is dropped.

Convergence: `max_i |g_i| < 1e-10`. Limit 50 Newton iterations in each of the two rounds. If the limit is reached return
`FlashError::NotConverged` with the residual; never return the last iterate as an answer.

Step 6. Resolve the result.
- `0 < beta < 1` and phases distinct -> two phases. The phase with the larger `v / b` is the vapour (D163).
- A phase amount reaching zero during iteration (`beta <= 0` or `>= 1` in three consecutive iterations, or a
  Newton step pinned at the bound): the two-phase solution does not exist at these conditions (negative-flash
  region). Evaluate the feed as single phase. Because step 3 or step 2 had found instability this should not
  happen; if it does, run the stability analysis once more from the single-phase state. If it still says unstable,
  return `NotConverged` with the diagnostics (this is a bug to investigate, not a state to paper over).
- Trivial solution: if at any point `sum_i (ln K_i)^2 < 1e-8`, the two phases have merged. Go back to step 3
  (full stability analysis). `Stable` -> single phase. `Unstable` -> restart step 4 from the stability K-values with
  the Newton method from the start (near-critical case).

Step 7 (when `FlashOptions::max_phases >= 3`). Test the stability of the converged state for a further phase:
section 9.

As built (task M3-3, D61): `fs_flash::flash_pt(model, T, P, z, &FlashOptions) -> PtFlash { beta, phases (vapour
first), diagnostics { route, iteration counts, residual, dg, stability }, notes }`. Points where the code makes
the design precise or departs from it:

1. **Both phases at their lower-Gibbs root**, not "liquid: smallest root, vapour: largest root". The Gibbs
   surface a flash minimises is the lower of the two roots at every composition; forcing the largest root on the
   second phase gives a false equilibrium for a liquid-liquid split, and it disagrees with the stability analysis
   (which uses the lower root). The labels come afterwards, from the larger v / b (step 6).
2. Step 3: the trial is "lighter than the feed" when its molar volume is larger. The model interface has no
   molar masses, and density is what the test is for.
3. Newton carries the mole numbers of both phases, `l_i` and `v_i`, and updates both by the step. `l_i = z_i - v_i`
   loses the digits of a component that sits almost wholly in one phase (n-decane at 1e-8 in a nitrogen-rich
   phase left the fugacity residual at 1e-9).
4. Newton works in scaled variables `v_i / sqrt(l_i v_i / z_i)` (unit diagonal of the ideal part of the Hessian,
   [MM07 ch. 10]); trust-region step as in 7.6.
5. The decrease of `G` that accepts a step: for a predicted decrease above 1e-9, the difference of the two values;
   below it, `-(g_old + g_new) . dv / 2` (trapezoidal rule on the gradients). The difference of two Gibbs
   energies is below their rounding for a small step: a split of 1e-7 of the feed changes `G/RT` by 1e-15.
6. Last resort (step 6, "Newton from the start"): Newton starts from a small amount of the unstable trial phase
   itself, halved until `G` is below the feed's (such an amount exists: the slope at zero amount is the tangent
   plane distance). From there `G` only decreases, so the iteration cannot return to the single phase.
7. A converged split whose Gibbs energy is not below the feed's is discarded and the stability analysis decides.
8. If the stability analysis says unstable but no two-phase state of lower `G` can be resolved, the result is one
   phase with a note saying so (the feed is at a boundary or critical point to within rounding). Not seen in
   70 000 random flashes or on the near-critical grid.
9. `z` must sum to one within 1e-6; zero-fraction components are carried with zero amounts in both phases.

### 8.3 Near-critical region

Near a critical point successive substitution converges at a rate approaching 1 and the Hessian of step 5
approaches singularity. What the design does about it:

- the `lambda > 0.95` switch sends the calculation to the trust-region Newton method early;
- the stability analysis uses the second-order method, so a correct "stable or unstable" verdict does not depend
  on successive substitution converging;
- the trust region (not a bare Newton step) guarantees a decrease of `G` even with a nearly singular Hessian;
- the Gibbs-energy acceptance tests stop the iteration from sliding to the trivial solution unnoticed;
- convergence is on the gradient norm (1e-10), not on the change of K, so slow drift is not mistaken for
  convergence.

Validation cases V025 and V026 exercise this. The expected behaviour at a state within 0.01 K and 1 kPa of a
mixture critical point is: either a converged two-phase result with distinct phases or a single phase, the same
answer on every run, never an error for a valid input.

### 8.4 Flashes at fixed vapour fraction (bubble point, dew point, quality)

Specification: `beta` and either `T` or `P`. Unknowns `X = (ln K_1 .. ln K_C, ln T, ln P)`, equations [M80]:

```
F_i     = ln K_i + ln phi_i^V(y) - ln phi_i^L(x) = 0          i = 1..C
F_(C+1) = sum_i (y_i - x_i) = sum_i z_i (K_i - 1) / (1 - beta + beta K_i) = 0
F_(C+2) = X_spec - S = 0                                       (ln T or ln P fixed at its given value)
with  x_i = z_i / (1 - beta + beta K_i),   y_i = K_i x_i        (not normalised)
```

Jacobian from section 3.5 (chain rule through `x`, `y`; `dx_i/d ln K_i = -beta x_i y_i / z_i`,
`dy_i/d ln K_i = (1 - beta) x_i y_i / z_i`; temperature and pressure columns
`T (d ln phi^V_i/dT - d ln phi^L_i/dT)` and `P (d ln phi^V_i/dP - d ln phi^L_i/dP)`). Full Newton with
`lu_solve`; limit each step to `|d ln T| <= 0.1`, `|d ln P| <= 0.5`, `|d ln K_i| <= 1`. Convergence
`max |F| < 1e-10`.

Initial estimate, in order of preference:

1. a warm start (previous solution for this stream);
2. Wilson: solve `sum z_i (K_i - 1)/(1 - beta + beta K_i) = 0` for the unknown `T` or `P` with Wilson K-values
   (1-D, Brent); then 2 successive-substitution steps on K at that T, P;
3. if Newton from (2) fails (no convergence in 30 iterations, or it converges to the trivial solution
   `sum (ln K_i)^2 < 1e-8`): trace the quality line `beta` from low pressure with the envelope tracer of
   section 10 until the specified `T` or `P` is crossed, and take the crossing(s). This always finds the solution
   if one exists and also finds all of them.

Multiple solutions. At a pressure between the critical pressure and the cricondenbar there are two dew
temperatures; at a temperature between the critical temperature and the cricondentherm two dew pressures
(retrograde condensation). Rule (decision D11):

- `flash_p_vf`: `primary` is the solution with the highest temperature for `beta >= 0.5` and the lowest for
  `beta < 0.5` (the normal dew and bubble points);
- `flash_t_vf`: `primary` is the solution with the lowest pressure for `beta >= 0.5` (normal dew point) and the
  highest pressure for `beta < 0.5` (bubble point);
- when the Newton route (1 or 2) converged and the state lies above 0.8 of the cricondenbar or cricondentherm
  estimate, the tracer of (3) is run to find the other solutions; they are returned in `others` and the result
  carries a note "a second dew point exists at ...".

Every converged saturation point is verified with a stability test of the bulk phase (it must be stable or have
`|tm| < 1e-7`: on the boundary); otherwise the point is a false saturation point inside a three-phase region and
the result says so.

A solution counts only if its two phases can be told apart (D168). Beside a critical point `F` falls as the cube of
`ln K` and is within its tolerance with or without a second phase. The Newton step there, `J^-1 F`, is the error left in
`ln K`: it must be at most 1 % of the largest `|ln K|` (`SaturationOptions::resolved`), and so must the step after it.
Otherwise the iteration goes on, and a collapsed solution shrinks to the trivial one. If nothing is found and the traced
line says that the phases at the given `P` or `T` must be too alike to resolve, the error is `FlashError::NearCritical`,
with the critical point.

A solution above the temperature where the alpha function of the present component with the highest Tc reaches zero,
`Tc (1 + 1/m)^2`, is not reported (D160): past it alpha rises again and the EOS can split any fluid, with distinct
phases that pass the stability test. If no other solution exists, `FlashError::NoPhysicalSaturation`.

No solution: above the cricondenbar (for `flash_p_vf`) or cricondentherm (`flash_t_vf`) no two-phase state exists.
Return `FlashError::SpecNotReachable` with the reason "no dew point at 9.0 MPa: the cricondenbar of this fluid is
7.4 MPa" (numbers from the tracer).

Product rule on envelope edges (trace components). A bubble or dew point is mathematically exact but physically
fragile: 1 ppm of n-decane moves the dew temperature of the lean gas of case V029 from 219.98 K to 236.03 K, and
100 ppm moves it to 286.10 K, while the liquid formed 5 K below those dew points is only 2e-6 to 4e-5 of the
stream. Therefore: unit operations never take a latent heat, a relieving temperature or a "first liquid"
composition from `beta = 0` or `beta = 1` exactly. Where a boiling range or latent heat is needed (relief sizing,
reboiler and condenser curves) they use finite vaporisation steps (default: between 5 % and 95 % vaporised for a
curve; the first 10 % vaporised for fire-case latent heat, API 521) and report which definition was used.
The dew and bubble points themselves are still reported, as what they are.

*As built (M3-4, D68):* route 3 is a scan of the free variable with the PT flash until the tracer of M3-5
exists; every candidate is checked against the PT flash (interior vapour fraction) or the stability of the bulk
phase (saturation points) and rejected if metastable; pure fluids follow 8.6; close pairs of solutions near a
cricondenbar or cricondentherm can be missed by the scan (D68 item 4).
*As built (M3-5, D74):* route 3 is now the tracer of section 10: the line of the given vapour fraction from low
pressure to its critical point, every crossing of the given P or T polished by Newton from the interpolated state.
The scan of D68 runs only when the trace fails, does not close, or a crossing does not converge (with a note), or
when `SaturationOptions::force_scan` asks for it. The scan's limit was wider than D68 recorded: it also misses
upper dew points between the cricondentherm and the critical point (10 points over the V018, V023 and V025
envelopes), which the traced route finds.

### 8.5 PH and PS flashes

Source: Michelsen [M87]; [MM07 ch. 14]. Specification `P` and `H_spec` (or `S_spec`), unknown `T` and the phase
split.

Stage A, always used, robust: one-dimensional solve in `T` with a nested PT flash.

```
r(T) = h(T, P, z) - H_spec        (h = overall molar enthalpy of the PT-flash result, section 4.2)
```

`h(T)` at constant `P` is monotonically increasing, continuous for mixtures and discontinuous only for a pure
fluid (or an azeotrope) at its saturation temperature.

1. Initial `T`: the guess if given; else 298.15 K.
2. Bracket: step geometrically (`T * 1.15`, `T / 1.15`) from the initial `T` until `r` changes sign.
   Limits `T_min = 20 K`, `T_max = 3000 K`; if `r` has no sign change inside them return `SpecNotReachable`
   ("the specified enthalpy is below that of the fluid at 20 K" or above 3000 K).
3. `safeguarded_newton` on the bracket with the derivative `dh/dT|P`: for a single phase `Cp`; for two phases the
   finite difference of the last two flashes (secant). Each nested flash is warm-started from the previous one.
4. Converged when `|r| < 1e-7 max(1, |H_spec|)` J/mol **and** the bracket is narrower than 1e-7 K, or when
   `|r| < 1e-9 max(1, |H_spec|)`.
5. Narrow-boiling and pure fluids: if the bracket becomes narrower than 1e-6 K while `|r|` is still above the
   tolerance and the two ends have different phase states, the enthalpy jump lies inside the bracket. Then switch
   variables: solve for the vapour fraction with a fixed-vapour-fraction flash at `P` (section 8.4, or section 8.6
   for a pure fluid): find `beta` in `[beta(T_lo), beta(T_hi)]` such that `h(P, beta) = H_spec` (Brent on `beta`).
   The reported temperature is the one that flash returns.

Stage B, optional accelerator (implemented after Stage A is validated): Michelsen's direct method [M87], Newton on
`(ln K, T)` maximising `Q = (G - H_spec) / T` (PH) with the same acceptance safeguards; fall back to Stage A on
any failure. Results of A and B must agree to the convergence tolerance; a test asserts it.

PS is identical with `s(T, P, z)` (monotonically increasing in `T`) and tolerance `1e-9 max(1, |S_spec|)` J/(mol K).

Round-trip requirement (validation V027): for any `(T, P, z)`, `flash_ph(P, h(T,P,z))` returns `T` within 1e-6 K
and the same phase fractions within 1e-8, including two-phase pure fluids, where the returned temperature is the
saturation temperature and the vapour fraction follows from the lever rule.

As built (M3-6, D71): Stage A in `crates/flash/src/ph.rs` (`flash_ph`, `flash_ps`, `EnergyFlash`). Two departures.
(1) Convergence: the T solve runs to a bracket of 1e-9 K and is accepted at `|r| < 1e-7 max(1, |H_spec|)`; the
`1e-9 max(1, |H_spec|)` alternative alone allows 2.5e-6 K on the formation basis (|H| ~ 1e5 J/mol), above V027's
1e-6 K. (2) Step 5 for a pure fluid uses the lever rule at the saturation state (8.6) instead of Brent on beta;
mixtures use Brent on beta with `flash_p_vf`. The water alpha jump of 1.2 is downward with the shipped alphas, so
a value inside it has two solutions: the one below the switch is primary, the other is `alternative` (1.2, D71).
Stage B is not built.

### 8.6 Pure fluids

For one component (or `max z_i > 1 - 1e-12`) the two-phase region is a line. `flash_pt`: compute the saturation
pressure at `T` if `T < Tc`; the fluid is liquid if `P > P_sat (1 + 1e-12)`, vapour if `P < P_sat (1 - 1e-12)`,
and exactly at `P_sat` the vapour fraction is undetermined: return the phase with `MinGibbs` and a note. For PH,
PS, TV, UV the vapour fraction is determined by the lever rule on the specified property.

Saturation pressure at `T < Tc`: solve `ln phi^L(T, P) = ln phi^V(T, P)` for `P` by successive substitution
`P <- P exp(ln phi^L - ln phi^V)` from the Wilson estimate, switching to Newton
(`d(ln phi^L - ln phi^V)/dP = (Z^L - Z^V)/P`) after 3 steps; convergence `|ln phi^L - ln phi^V| < 1e-12`.
If the cubic has a single root at the current `P`, move `P` toward the three-root interval (bisect between the
spinodal pressures: the local extrema of the isotherm, from `dP/dv = 0`).

Check values (PR, propane, Tc 369.89 K, Pc 4.2512 MPa, w 0.1521, 300 K): `P_sat = 997429.80 Pa`,
`Z^L = 0.0346656705`, `Z^V = 0.8152489356`, `H^r,V - H^r,L = 14760.229 J/mol`.

As built (task M3-3, D61): `fs_flash::pure_saturation(model, T, i)`: Newton in `ln P` from the Wilson estimate
inside a bracket, from the first step (no successive-substitution phase). Where the cubic has one root, the side
is decided by the root's volume against the model's critical volume (`v` at `Tc`, `Pc`): smaller is liquid-like,
the pressure is too high. This replaces the spinodal bisection, which needs the covolume. Converges from
`Tr = 0.3` to `Tr = 0.999999` in under 20 iterations (test).

### 8.7 TV and UV flashes

Source: Michelsen [M99]; [MM07 ch. 14]. Needed for vessels (depressuring, dynamics) from milestone 8; specified
here so the interface is fixed.

- TV: unknown `P`. Nested: `r(P) = v(T, P, z) - V_spec`, where `v` is the overall molar volume of the PT flash
  (monotonically decreasing in `P`; a jump for a pure fluid at saturation, handled as in 8.5 step 5 with the
  vapour fraction as the variable). Bracket in `ln P` from the ideal-gas estimate `P = R T / V_spec`, then
  `brent`. Tolerance `|r| < 1e-10 V_spec`.
- UV: unknowns `T` and `P`. Nested two-level: outer `brent` on `T` for `u(T, V_spec) = U_spec`
  (`u` increasing in `T` at constant `V`, `du/dT = Cv` effective), inner TV flash. A direct Newton version
  [M99] may replace it later under the same tests.

As built (M3-10, D85): `crates/flash/src/tv.rs`. TV as above with Brent in ln P (steps of x4 from R T / V inside
1e-6 to 1e10 Pa, ln P to 1e-13); where v(P) is too steep to resolve, Brent on the vapour fraction with
`flash_t_vf`, bracketed by the PT flashes either side of the converged pressure. A pure fluid inside its saturated
volumes: the lever rule at P_sat(T). UV: Brent in T (steps of x1.15 inside 20 to 3000 K, T to 1e-9 K, accepted at
1e-7 max(1, |U|)), the inner TV warm-started at the last pressure. The volume is the EOS's (with the volume shift),
not COSTALD's. Limit: v(P) must be single-valued, which a vapour-liquid-liquid region breaks until the three-phase
flash (section 9).

---

## 9. Three-phase and free-water flash (milestone 4; summary now, full detail at the start of M4)

Sources: Michelsen [M82a; M82b; M94]; [MM07 ch. 11]; Peng and Robinson [PR76b] for water-hydrocarbon systems.

Strategy: stability-driven phase addition.

1. Two-phase result from section 8.2 (or a single phase).
2. Stability test of the current state for an additional phase: `d_i = ln x_i + ln phi_i(x)` of any one existing
   phase (all phases of an equilibrium state share the same tangent plane), with the full trial list of section 7.2
   including the pure-component trials and the existing phase compositions. A stationary point that coincides with
   an existing phase is ignored.
3. `Unstable` -> add the new phase with composition `W / sum W` and a small amount, then solve the three-phase split:
   successive substitution with the multiphase Rachford-Rice of Michelsen [M94]: with reference to fugacity
   coefficients, minimise the convex function

```
Q(beta) = sum_k beta_k - sum_i z_i ln E_i,      E_i = sum_k beta_k / phi_ik,     beta_k >= 0
x_ik = z_i / (E_i phi_ik)
```

   by Newton with an active-set treatment of `beta_k = 0`; then second-order minimisation of `G` in the mole
   numbers of all phases but one (generalisation of section 8.2 step 5) with the same trust-region safeguards.
4. A phase whose amount goes to zero is removed; the reduced state is solved and tested again.
5. Repeat step 2 until stable. Maximum 3 fluid phases.

As built (M4-1, D100): `flash_pt` with `FlashOptions::max_phases` (3 by default). The trials of 7.2 items 4 and 5 are
flagged by `EosConfig::multiphase_trial`. Q is minimised by Newton with an active set, 30 successive-substitution
steps at most. The Newton on G makes each component's dependent amount the one in the phase that holds most of it
(never a trace as the remainder of large amounts). A phase is removed at zero amount or on merging. A new state
replaces the old only if it lowers G by more than 1e-12 RT. Phases come out by decreasing v / b (D163).

Phase labelling (owner's ruling L2, D91, amended by D163; one rule for one, two and three phases):
- Only the first phase, the loosest packed, can be the vapour. It is, if it is a gas by section 4.5 rules 1, 2 (the
  package's convention) or 4, as a single phase is. The others are liquids.
- Liquid-like phases are `liquid1`, the hydrocarbon-rich one, and `liquid2`, the aqueous one (water mole fraction
  above 0.5; if neither, the denser).
- Another phase that is vapour-like by itself is reported as a liquid, with a note naming both densities. Never refused.
- `vapourFraction` is the vapour phase's fraction, 0 for a liquid-liquid split, and every phase's fraction is
  reported. The contract keys are `vapour`, `liquid1`, `liquid2`.
- As built for two phases (D91): the label is applied where results are reported (`stream_props`, `solve`). The
  flash keeps its internal split (8.2 step 6, the larger v / b as vapour) for K-values and warm starts, and each phase's
  properties (Z reported, liquid density method) still follow that split.
- Owner's ruling (D99), built in M4-1: a relabelled phase gets the properties of its new label. Liquid: the liquid
  density method, Z not reported. Vapour: Z reported. Every case and test whose numbers change is listed; a changed
  validation case or benchmark is shown to the owner before the determinism hash is updated.

Free-water mode (`WaterHandling::FreeWater`; owner's ruling F2, D93; built in M4-2). Rigorous is the default.
- **The model:** the aqueous phase is pure water, and its fugacity is that of pure liquid water from the same EOS at
  `T`, `P`: `f_w = x_w phi_w P` of the liquid root of pure water (section 1.6), `x_w = 1`. Water distributes
  between the vapour and the hydrocarbon liquid by the EOS. The aqueous phase's amount closes the water balance.
  The rest is the ordinary two-phase problem for the non-aqueous phases, with water's fugacity fixed.
- **Every result carries the note** "free-water mode: aqueous phase taken as pure water; dissolved gas not
  computed". The dissolved-gas content of the aqueous phase (every non-water mole fraction there) is reported as
  not calculated, never 0.
- **Refused, with the reason and a pointer to the rigorous flash**, when the feed holds a hydrophilic compound,
  because the aqueous phase is not pure there. The hydrophilic set:
  - in the database: methanol, ethanol, propylene glycol, ethylene glycol, diethylene glycol, triethylene glycol (D180),
    monoethanolamine, methyl diethanolamine, sulfolane, ammonia;
  - when it enters the database: diethanolamine.
- **Warned, not refused,** when CO2 or H2S is present: "CO2/H2S dissolve in water; free-water mode ignores it; use
  the rigorous flash for sour systems".
- **Refused when sulfur dioxide is present** (owner's ruling, D99): "SO2 dissolves in and reacts with water;
  free-water mode ignores it, and the EOS has no reaction either, so the rigorous flash is also approximate".
- **Refused when pure liquid water does not exist at (T, P):** above water's critical temperature, or when pure
  water has no liquid root (pure-water vapour-like at T, P). Never a silent fallback.
- **Test (M4-2): the limit of zero hydrocarbon solubility in water.**
  - On fixed water / hydrocarbon systems (water with methane, with a methane / n-hexane gas and oil), the rigorous
    flash is run with the water-hydrocarbon k_ij raised step by step (the shipped value, then 0.7, 0.8, 0.9, 0.95,
    0.99). The free-water flash is run with the same k_ij each time.
  - The non-water content of the rigorous aqueous phase, s = 1 - x_w, falls by orders of magnitude along that
    sequence. The gaps between the two modes in the water content of the vapour and of the hydrocarbon liquid, and
    in every phase amount, must fall with it: each gap below 10 s (relative for the water contents, absolute for
    the amounts), and below 1e-8 once s < 1e-9.
  - An identity, at every state: in free-water mode the water fugacity of the vapour and the hydrocarbon liquid
    equals pure liquid water's within 1e-10 in ln f.
- **Size of the shortcut, reported (not a pass / fail):** one sweet gas (V030's methane / propane / n-hexane / water
  at 313.15 K, 2.0 MPa) and one sour gas (the same with 10 % CO2 and 5 % H2S). For each: the gas and hydrocarbon
  liquid water contents and every phase amount, free-water against rigorous, with the shipped k_ij.
- As built (M4-2, D103): `flash_pt_water` with `WaterHandling`; the aqueous phase enters the multiphase Q function
  with fixed `ln phi_w = ln f_w* - ln P` and infinite `phi` for the other components, its active set deciding free
  water present or absent; `PtFlash::free_water` marks the pure-water phase; refusals are `FlashError::Refused`. A feed without water: the
  rigorous result with the note "free-water mode: no water in the feed, so no aqueous phase" alone (D105).
- As built (M4-10, D114): free water in the PH, PS and vapour-fraction flashes by an outer loop on the free-water PT
  flash (`flash_ph_water`, `flash_ps_water`, `flash_p_vf_free_water`, `flash_t_vf_free_water`). The vapour fraction
  is the whole stream's, free water included. Inside a jump of h, s or beta (an invariant set of phases with free
  water) the lever rule at the jump. Where pure liquid water cannot exist these flashes give no aqueous phase, with
  a note; the PT flash refuses there (D103). At VF 1 the single non-aqueous phase is the gas whatever its label, reported as vapour
  (D116, as D73).
- As built (M4-12, D117): the free-water solver has the rigorous flash's aids: dominant-eigenvalue extrapolation of
  the EOS phases' `ln phi` every `dem_every` steps (accepted only if G does not rise), and after `max_ss` steps (or
  a stall, eigenvalue above 0.95) one Newton finish on G in the EOS phases' mole numbers and the aqueous amount,
  inside a trust region, the aqueous phase at fixed fugacity (no second derivative). Converged on the same tolerance
  (`0.1 tol`, fugacity residual); if the Newton loses a phase or fails, successive substitution goes on.
- As built (D118): successive substitution is converged only when its steps have settled and the fugacity residual
  is below `0.1 tol`; settled steps with a larger residual go to the Newton finish. Q's minimisation (shared with
  the multiphase flash) keeps a phase at zero out of the free set when its Newton direction points below zero, and
  stops short of its gradient test only where the predicted decrease is at most 8 ulp of `max(|Q|, 1)`; otherwise
  `NotConverged`.

Accuracy note: a cubic EOS with one k_ij per pair cannot represent both the water content of the hydrocarbon
phases and the hydrocarbon content of the water phase [PR76b; SW92]. The database k_ij for water pairs are chosen
for the water content of gas and hydrocarbon liquid (dew point and dehydration work). Dissolved-gas content of the
aqueous phase from PR is reported with a note until the aqueous-phase k_ij of Soreide and Whitson [SW92] or CPA is
implemented (milestone 8). Validation V030.

**Water k_ij and water alpha (M4-0 step 1, owner's rulings, D90).** Option A: one constant k_ij per water pair, the
same in every phase, so one Gibbs energy and the stability analysis of section 7 stay consistent. CPA (option D) is
a later, separate package. SW92's phase-dependent k_ij (option B) is rejected as the default, and Kabadi-Danner
(option C, fitted for SRK) is rejected.
- **Water alpha:** the default stays PR1980 with the switch at 0.85 Tc (section 1.2, D71). SW92 Eq. 9 is an option
  only: against IAPWS-IF97 it is -7.4 % at 25 C and -10.4 % at 15 C (PR1980: -1.6 %, -2.1 %). SW92's "0.2 % from 15
  to 325 C" does not hold below 75 C, and no coefficients of Eq. 9's form meet it (owner's check: best 1.9 %).
- **Default k_ij** (`fs_thermo::kij`, `WaterKij::Engine`):
  - methane 0.4977, ethane 0.4888, propane 0.5339, n-butane 0.5380: fitted by the engine (database constants,
    PR1980 alpha, two-phase flash, least squares in ln y_w) to the water contents SW92 used (V042).
  - Fitted and tested by the engine (M4-7, D130), `KijSource::WaterTested`; the objective is the water content of
    the non-aqueous phase, or the bubble P for methanol; each pair passed an out-of-sample test or the C5-C10
    n-alkane trend test:
    - isopentane 0.4660, n-hexane 0.4541, n-heptane 0.4537;
    - n-nonane 0.4567 (298 K only), n-undecane 0.4491, n-dodecane 0.4438, n-tridecane 0.4400 (298-313 K only);
    - cyclohexane 0.53295 - 9.53479 / T;
    - benzene 0.2856, toluene 0.2788, ethylbenzene 0.2930, o-xylene 0.2847, p-xylene 0.3033;
    - N2 0.4659, H2S 0.1647, methanol -0.0780 (D149 refit on the IUPAC critical constants; D130 fitted -0.0729).
  - Below the D130 standard, by the owner's D131 rules (`KijSource::WaterBelowStandard`):
    - "tested; below the 2x standard (D130)": CO2 0.11942 + 2.45014e-4 T, n-decane 0.4604, m-xylene
      0.40734 - 36.5317 / T. Each meets the absolute limit and beats the earlier value on the same out-of-sample set.
    - "fitted; below the D130 standard; on the CPA list": ethanol -0.1041 (D149 refit; D130 fitted -0.0988), MEA -0.1036, MDEA -0.2054, with a
      warning on every result with water.
  - Other hydrocarbons: 0.5 (SW92 p. 236) as a placeholder, `KijSource::WaterPlaceholder`, either "no accepted
    water-side data" or "the fit failed the out-of-sample or trend test" (n-pentane, n-octane).
    A result with water carries the D88-family warning for each such pair.
  - Water with sulfolane: 0, "the fit failed the out-of-sample test (D130); on the CPA list" (D88 warning).
    With the remaining compounds: 0, "no data in hand (D130)".
  - Water with a glycol (D180, `KijSource::Glycol`): ethylene glycol -0.00820 - 22.172 / T, diethylene glycol -0.1560 (one
    paper), triethylene glycol -0.1364 - 35.09 / T (six sources; below the D130 standard, with a warning), propylene glycol -0.10762 + 1.4125e-4 T.
  - Methane, ethane, propane, CO2 and H2S with a glycol (D180): the table `D180_GAS` of `kij.rs`; a value below the 15 % standard carries a warning
    with its error on unseen data, and a pair without a value stays 0 and says that the solubility is not calibrated.
- **SW92 option:** `WaterAlpha::SW92` with `WaterKij::SoreideWhitson1992` (Table 5 for every listed pair, SW92 Table 3
  Tc inside Eq. 9 and Eq. 17). A stream with water below 75 C carries "SW92 water alpha underpredicts water vapour
  pressure below 75 C (-7.5 % at 25 C)".
- **Later, option only, never default:** SW92's two-k_ij version (k_AQ in the aqueous phase, Eqs. 11 to 15) for gas
  solubility in water, labelled thermodynamically inconsistent (SW92 p. 218). Not in M4-1. Brine: not now.
- **Limits:**
  - The water-content data start at 37.8 C; below that (hydrate and dew-point conditions) the k_ij are
    extrapolated, and there the error is set mainly by the water alpha.
  - Gas and hydrocarbon solubility in water is not fitted, and stays poor with one k_ij (D130: the aqueous side is
    -80 to -100 % with the adopted k).
  - N2 and H2S are fitted and tested against primary data (D130); CO2 is below the 2x standard (D131).

Water dew point (owner's rulings, M4-0 step 4, D95; built in M4-3). The temperature at a given P at which an
aqueous phase first appears from the vapour, or from vapour plus hydrocarbon liquid.
- **Rigorous (W1, the default):** the stability test of the current state with an aqueous trial phase that is
  *minimised* (`tm` minimised by section 7's iteration, starting from pure water), not fixed at pure water: in a
  sour gas the incipient aqueous phase holds dissolved CO2 and H2S. The dew T is where the minimised `tm` of the
  aqueous stationary point reaches 0. Brent in T, bracketed from the Raoult estimate `y_w P = P_sat,w(T)` (IAPWS-IF97
  Region 4 for P_sat).
- **Free-water mode:** `y_w phi_w^V P = f_w` of pure liquid water from the same EOS (D93). It inherits the free-water
  guards: refused with a hydrophilic component, warned with CO2 or H2S.
- **Below 0 C: both of these** (B1 and B2):
  - **B1:** the dew point against metastable subcooled liquid water (the EOS liquid root), always, with the note
    "below 0 C: dew point against metastable subcooled liquid water; ice or hydrate forms first".
  - **B2:** the frost point against ice Ih, reported beside B1 when it lies below 0 C (273.15 K), with the note
    "frost point against ice Ih; hydrates may form first (step 5)". Frost point: T where
    `y_w phi_w^V P = f_ice(T, P)`, with
    `f_ice(T, P) = p_subl(T) phi_sat(T) exp( int_{p_subl}^{P} v_ice dp / (R T) )`.
    - `p_subl`: IAPWS R14-08(2011) Eq. 6, valid 50 to 273.16 K.
    - `v_ice = (dg/dp)_T` from IAPWS R10-06(2009) Eq. 1 with Table 2 (ice Gibbs energy).
    - `phi_sat`: the fugacity coefficient of pure water vapour at (T, p_subl) from the engine's own EOS.
    - The Poynting term is kept: at 263.15 K it is 1.0937 at 10 MPa and 1.1960 at 20 MPa.
    - Transcription and checks: `validation/literature/ice/ICE-NOTES.md`.
- **Specifications:**
  - dew T at P (primary);
  - dew P at T;
  - the saturated water content at (T, P), as a mole fraction, in mg/Sm3 (reference 15 C and 101.325 kPa, ISO 13443)
    and in lb/MMscf (reference 60 F and 14.696 psia).
  - Every output names its reference condition. The standard molar volume is computed from R and the stated T and
    P as an ideal gas, `V_std = R T_ref / P_ref`; no volume constant is typed in.
- **Validation:**
  - **V042 dew-T round trip:** every one of the 531 points is a gas saturated with water, so its dew T at its P must
    return the data's T. A consistency check (the same points the k_ij were fitted to), not independent validation.
  - **Ice:** the release verification values (R14 Table 3; R10 Table 6, g and v at its three points), and
    `g_ice = g_vapour` against Eq. 6 at 233.15 and 263.15 K (within 0.007 %).
  - **HYSYS readout** (water dew T and water content, a sweet and a sour gas, several P): a test reference only (D25).
  - **Independent low-temperature test, V043 (D96):** water contents not used in the fit.
    - Mohammadi et al. 2004 (Ind. Eng. Chem. Res. 43, 7148), Tables 8 and 9: methane (17 points) and ethane (5
      points), 283 to 313 K, 0.5 to 3 MPa.
    - Chapoy et al. 2003 (Fluid Phase Equilib. 214, 101), Table 4: the methane rows near 1 MPa (8). Its rows above
      5 MPa are excluded: their enhancement factor y P / P_sat is 0.52 to 0.99 at 283 to 298 K, where above 1 is
      expected, so they look low. Excluded, not proven wrong. Its hydrate-vapour rows are not VLE.
  - **Limit:** below 37.8 C the water k_ij are validated only up to about 3 MPa. Water content at high pressure and
    low temperature (hydrate conditions) has no accepted independent data yet.
- **As built (M4-3, D111):** `water_dew_t`, `water_dew_p`, `water_content` in `crates/flash/src/water_dew.rs`.
  - The residual is taken against the current state: the feed as one phase, else the EOS's non-aqueous two-phase
    split, else the full flash.
  - Each root is confirmed by a flash on its stable side.
  - An aqueous phase is any phase but the largest-Z one with x_w > 0.5.
  - The aqueous trial starts at 0.999 water.
  - A first liquid that is not aqueous (a methanol-rich one, say) is refused.
  - B2 is searched up to 273.16 K.
  - Content is per standard volume of the wet gas.
  - D115: `water_dew_p` also scans ln P (step 0.2) for every dew pressure. The saturated content can have a
    minimum with P, so there can be none or two; the lowest is primary, the others are in `others` with a note.
- **Owner's rulings (D112):**
  - Ice is on the EOS liquid's basis: `f_ice = A f_ice,IAPWS`, with A constant so that ice equals the EOS liquid at
    273.16 K, 611.657 Pa; the IAPWS shape is kept below.
  - Dew points below 0 C carry the EOS's water P_sat error at 273.16 K (-2.98 %).
  - The content basis is labelled (`ContentBasis`, default `WetGas`). HYSYS R15 decided it (D119): HYSYS's water
    content is per standard volume of the wet gas, constant to 1e-8 relative over eight points. Engine standards stay
    exact (ISO 13443, 60 F); HYSYS's implied volumes are in D119.
  - Validation V047 (round trip, identity within 1e-6 K) and V048 (R13, report-only).
- **In the contract (M4-11, D113):** the flowsheet keys `waterDew` (opt-in) and `waterContentBasis` (null = wet gas,
  decided by R15, D119); each solved material stream's `waterDew` block (ARCHITECTURE 6).

Hydrates (van der Waals and Platteeuw [VP59], with the parameter set of Munck, Skjold-Jorgensen and Rasmussen
[MSR88]; structure I and II): equal chemical potential of water in the hydrate and in the coexisting aqueous
liquid or ice,

```
(mu_w^beta - mu_w^H) / RT = - sum_m nu_m ln(1 - sum_j theta_mj),    theta_mj = C_mj f_j / (1 + sum_k C_mk f_k)
C_mj = (A_mj / T) exp(B_mj / T)
(mu_w^beta - mu_w^L) / RT = dmu0/(R T0) - int_T0^T (dh/(R T^2)) dT + int_0^P (dv/(R T)) dP - ln(a_w)
```

with gas fugacities `f_j` from the EOS and water activity `a_w` from the dissolved-gas and inhibitor content.

**Hydrate design (owner's rulings, M4-0 step 5, D97; built in M4-4).**
- **Model H1:** van der Waals and Platteeuw with [MSR88] (Munck, Skjold-Jorgensen and Rasmussen, Chem. Eng. Sci.
  43 (1988) 2661) as **one set**: every reference property (dmu0, dh0, dv, dCp for each structure, against liquid
  water and against ice) and every Langmuir constant (A_mj, B_mj for each former and cavity) from that paper, no
  value from another paper.
  - The paper's tables are transcribed by the owner (digest), with table and page.
  - [MSR88] fitted its set with its own gas-fugacity model. The engine uses PR fugacities (the database k_ij, D90),
    so results may shift; the validation decides.
- **Structures:** sI and sII. The structure with the higher formation T at given P (lower P at given T) is
  reported.
  - **sH is left out**, with a note in the design and the output.
  - When a known sH former is present it is treated as a non-former, and the result carries "sH formers may be
    present; hydrate temperature may be underpredicted" (wording ruled, D99).
  - Proposed sH formers among the database compounds: isopentane, methylcyclopentane, methylcyclohexane, plus
    neohexane, cycloheptane and cyclooctane when they enter the database. Stays proposed (D99); needs a cited
    source before M4-4.
- **Formers:** the components with [MSR88] Langmuir constants. Every other component is a non-former: it lowers the
  formers' fugacities only through the EOS.
- **Water side:**
  - Above 0 C: `ln a_w` from the EOS aqueous phase, `ln a_w = ln(f_w^aq / f_w^pure liquid)` at T, P (consistent with
    W1, so the dissolved gas counts).
  - In free-water mode, `a_w = 1`.
  - Below 0 C: [MSR88]'s own ice reference (its dh0, dv, dCp against ice), **not** the IAPWS ice data, which serve
    the frost point only (D95).
  - The two branches meet at T0 = 273.15 K by the set's construction; a test checks the step there.
- **Inhibitors (I1):** (D180: the glycols have their water-pair k_ij now; still refused, their effect on the hydrate temperature is not validated.) A feed with an inhibitor (methanol, ethanol, glycols, amines: the hydrophilic set of D93) is
  refused with the reason until M4-7 gives water-inhibitor k_ij, after which the EOS's `a_w` carries the inhibitor.
  No silent correlation. A Hammerschmidt estimate only later, as an option labelled "estimate", if the owner rules it.
- **Outputs:**
  - formation T at given P (primary), formation P at given T;
  - the structure (sI or sII), the formers, and the cage occupancies theta_mj;
  - the note "assumes free water present".
- **Solve:** Brent in T (or ln P) on `(mu_w^beta - mu_w^H) / RT`, bracketed between 200 K (or 0.1 MPa) and the
  quadruple-point side the [MSR88] range allows. No solution in range is reported as such, never extrapolated
  silently.
- **[MSR88] misprint (D98):** the Table 3 footnote "dmu0(ice) ... set to zero" is wrong. The engine uses
  dmu0(ice) = dmu0(liq) (sI 1264, sII 883 J/mol); only dCp(ice) = 0. Transcription and evidence:
  `validation/literature/hydrate/HYDRATE-NOTES.md`.
- **Validation V044** (built in M4-4): a **consistency check, not independent validation**, since [MSR88] fitted
  data that include Deaton and Frost (its Table 5).
  - **Data:** Deaton and Frost 1946 (US Bureau of Mines Monograph 8, a US government work), the owner's
    transcription `validation/literature/hydrate/deaton_frost_1946.csv` (137 rows).
  - **Blocking:** the hydrate-pressure AAD of pure methane, ethane and propane, above 0 C (L_w-H-V) and below
    (I-H-V), each within **2.0 percentage points** of the owner session's [MSR88] result. That margin is the
    gas-fugacity-model effect the session found (reference EOS against SRK, within about 2 points); the data's own
    accuracy (0.05 F, 1 to 2 psi) is far smaller. Set before any engine run, not tuned afterwards.
    - Ethane is computed at its stated composition, 97.1 % (CH4 0.8, C3H8 2.1; Table 1).
    - Methane and propane are computed as pure, as in the session.
  - **Reported, not judged:** CO2 (above 0 C), the methane binaries, and the 4 Table 5 propane rows above 32 F (a
    second, unanalysed cylinder; flagged).
  - **Identities:** `mu_w^beta = mu_w^H` at every result (1e-9 in RT). The liquid and ice branches agree at
    273.15 K, and that test must fail with the footnote's dmu0(ice) = 0.
  - R13 Part 3 (HYSYS): black-box, test reference only.
  - **Limit:** no independent hydrate data yet (every Deaton and Frost point overlaps [MSR88]'s fit). The natural
    gases A to L and Hammerschmidt 1934 are not yet in a digest.
- **As built (M4-4, D122):** `hydrate_t`, `hydrate_p` in `crates/flash/src/hydrate.rs`.
  - The water side is the feed's dry gas saturated with water at (T, P) (free water present, as HYSYS), by the water
    content's solve; rigorous `ln a_w = ln(f_w^gas / f_w^pure liquid)`, free water `a_w = 1`, below 0 C saturated
    against ice with `ln a_w = 0`. The undersaturated-gas hydrate point is an open item.
  - Search ranges 200 to 320 K, 1 kPa to 100 MPa (D122); scanned up from the low end, first crossing, then Brent.
  - At 0 C, stable against ice but not against liquid water: 0 C with a note (the quadruple point).
  - The sH former list is Sloan and Koh 2008 Table 2.7, p. 83 (D128), plus neopentane (p. 423, Tohidi et al.
    1997a; D130). The wording is provisional until hydrates
    enter the contract. A result outside [MSR88]'s fitted range (250 to 305 K, 0 to 500 atm; p. 2665-2666) carries a
    note (D128).
- **Methanol (M4-13, D132; owner's rulings):** built, then kept **refused**.
  - Input: the methanol mass fraction of the free-water phase (methanol + water basis; `HydrateOptions::
    methanol_mass_fraction`). The gas is the dry gas in equilibrium with an incipient solution of that ratio, so
    methanol's loss to the gas is computed; `ln a_w` is the solution's. Rigorous mode only (free water refused, D93).
  - Reference: the liquid solution at every T ([MSR88]'s liquid branch below 0 C too), with a note where [MSR88]'s
    ice is more stable.
  - V051 (Ng and Robinson 1985, 100 methanol points) failed the ruled 1.0 K in 7 of 12 groups. The engine is warm,
    up to +3.2 K at 20 wt %: the D130 methanol / water k_ij (fitted to bubble P) gives a water activity coefficient
    4 to 7 % high at Kurihara 1995's own states. So `hydrate_t` / `hydrate_p` refuse methanol, V051 is report-only,
    and the solve runs only in the report-only entry points. Next: refit with the water activity coefficient in the
    objective, or CPA.
  - Methanol / hydrocarbon k_ij are 0 (no source); every methanol result is warned. With a liquid former the engine
    puts 1 to 21 % methanol in that liquid.
  - Glycols (no constants, no Chouireb SI), the other hydrophilic compounds (named reasons) and salts (not modelled)
    stay refused.

---

## 10. Phase envelope

Source: Michelsen [M80]; [MM07 ch. 12].

Same equations and variables as section 8.4, `X = (ln K_1..ln K_C, ln T, ln P)`, `F(X; beta) = 0` with the
specification equation `F_(C+2) = X_s - S`, where `s` is the index of the specified variable.

Algorithm for one line of constant `beta` (`beta = 1` dew line, `beta = 0` bubble line, others quality lines):

1. Start at low pressure, `P_0 = req.p_min` (default 0.1 MPa): Wilson estimate of `T` (section 8.4 route 2),
   then full Newton with `s = C + 2` (pressure specified).
2. After each converged point compute the sensitivities `dX/dS` from the same Jacobian:
   `J dX/dS = e_(C+2)` (unit vector on the specification row).
3. Choose the next specified variable as the one with the largest `|dX_i/dS|` (it changes fastest; near the
   critical point this becomes one of the `ln K_i`, which is what carries the line through the critical point).
4. Predict the next point: cubic (Hermite) extrapolation of each `X_i` in `S` using the last two points and their
   sensitivities; for the first step, linear.
5. Correct with Newton (limit 10 iterations; `max |F| < 1e-10`). If it fails, halve the step and retry (up to 8
   times; then stop the branch with a note saying where and why).
6. Step control: target 3 to 4 Newton iterations; multiply the step in `S` by 2 if a point took 2 or fewer, by 0.5
   if it took 5 or more. Maximum step so that `|d ln K|_max <= 0.5`, `|d ln P| <= 0.5`, `|d T| <= 20 K`.
7. Critical point: all `ln K_i` change sign together. When the specified `ln K_s` crosses zero between two points,
   the critical `(T, P)` is found by interpolating the cubic through `ln K_s = 0`. Do not attempt Newton within
   `|ln K_s| < 0.01` of the critical point: step across it by specifying `ln K_s` of opposite sign. After the
   crossing the same line continues as the other branch (a dew line continues as the bubble line).
8. Cricondentherm and cricondenbar: maxima of `T` and `P` along the line. Detect a sign change of `d ln T/dS`
   (or `d ln P/dS`) between two points, then locate the extremum from the cubic interpolant between them. Refine:
   for the cricondenbar specify `ln T` at the interpolated value and converge the point; repeat with a parabola
   through the three best points of `P(T)` until `T` changes by less than 1e-4 K. The cricondentherm is the same
   with `T` and `P` exchanged.
9. Stop a branch when `P < p_min`, `T < 50 K` (configurable), the point count limit is reached, or the correction
   fails after step halving. Every stop reason is written to `Envelope::notes`.

*As built (M3-5, D74),* `crates/flash/src/envelope.rs` (`phase_envelope`, `critical_points`). Departures and choices:
- **Roots:** the phase `x` (fraction 1 - beta) takes the liquid root and `y` the vapour root while `ln K_ref >= 0`,
  where `ref` is the lightest component present (lowest Tc); past the critical point the roles change.
- **Critical point:** a pair of points is converged at `ln K_ref = +-du` (du = 0.01, else 0.02, else 0.04: never
  inside the 0.01 of step 7), and the Hermite cubic through that pair is evaluated at `ln K_ref = 0`. The design's
  cubic through the two traced points either side is the fall-back; it is up to 0.01 K off when the step across
  is large.
- **Extrema:** refined as in step 8, from a quadratic (Lagrange) interpolation of every unknown through the three
  best points, and the converged extremum is inserted into the points. T and P are then monotonic between
  neighbours, so no crossing of a given T or P hides inside one segment (without it a cricondentherm between two
  points hid both dew pressures of the temperatures near it).
- **Stops added to step 9:** above `p_max` (1 GPa), and when the step falls below 1e-10 (a line making no
  progress). The point limit counts the output points.
- **Three-phase check (M4-3, D111):** built as the paragraph below says.
  - `EnvelopeOptions::max_phases`, default 3; results in `Envelope::three_phase`.
  - The bulk phase is `y` for beta >= 0.5, else `x`.
  - Trials: the standard ones plus M4-1's multiphase trials.
  - A point is flagged when `tm < -1e-7` (the rule of section 8).
- **Heidemann-Khalil** (D161): the volume is scanned in packing fraction b/v from 0.05 to 0.95 (181 points). At each
  volume, the highest temperature where `B_ij = sqrt(n_i n_j) d2(A/RT)/dn_i dn_j` stops being positive definite is
  found by Cholesky and bisection, from 5 max Tc down (`stability_limit`). Every sign change of the cubic form at positive
  pressure starts a local solution (`critical_point_near`: Brent on both conditions, the eigenvalue nearest 0 by inverse
  iteration, checked to be the smallest). The cubic form is a central difference along the eigenvector, signed so that it
  raises the mixture's b, with a largest relative change of 1e-4 of any mole number. The step used before was 1e-4 of the
  smallest mole fraction: on trace pseudo-components it is below rounding, the form was 0 or noise, and its sign changes
  gave spurious critical points.

*Step across a critical point after a stall (D159; this project's derivation from step 7).* Close to a critical point
ln P can change faster than every ln K; step 3 then specifies ln P, step 7 does not apply, and the line creeps towards
the point. There the corrector is ill-conditioned: with all K = 1 every (T, P) solves the equations, and the T and P
columns of the Jacobian vanish with ln K, so its residual stays above 1e-10 or it accepts poor points. Nothing changes on
a line that does not stall. On a stall with every `|ln K| < 0.4`:
1. The points with `|ln K_h| <= 0.4` are dropped (`h`: the component farthest from ln K = 0).
2. `ln K_h` is specified and four points are converged at +-0.4 and +-0.2 (`2 critical_step`, `critical_step`), with the
   same equations and tolerance (Newton limit 50, that of the pair of points at an ordinary crossing), each predicted by
   the Hermite cubic of the two before it. If this fails (Table 5.4 PR C80 reaches P = 0 within 0.8), once more at half
   the distance.
3. Across the sign change each phase keeps the root nearest its Z; the labels would leave the dense branch where a third
   root exists.
4. T, P and every ln K are interpolated at `ln K_h = 0` (Hermite, degree 7, in P and not ln P). The crossing is accepted
   if every `|ln K_i| < 1e-3` there and a local Heidemann-Khalil solution (`critical_point_near`) lies within 0.05 K and
   0.5 kPa, the limits below. Otherwise the line stops as before, incomplete, with its note.
5. The line continues from the last of the four points.

*The critical point reported (D161; replaces "Critical point" above).* At an ordinary crossing the same four points are
converged between the two traced ones (at `critical_step`, else a half, else a quarter of it) and interpolated in the same
way; if none converges, the closest pair above. Heidemann-Khalil's conditions are then solved from the crossing
(`critical_point_near`), and `Envelope::critical` is that solution when it lies within 0.05 K and 0.5 kPa; otherwise it is
the crossing, with `CriticalPoint::origin` interpolated and a warning in the notes. `crossing` always holds the traced
crossing: it is what checks Heidemann-Khalil's point independently (`d_crossing.*` in V026, V040 and V068, `crossing.*` in
V072): at most 4.0e-5 K and 10 Pa.

*Metastable points (D159).* A line follows a root branch, which need not be the phase's root of lowest Gibbs energy. Every
point where it is not (by more than 1e-10 in G/RT) is in `Envelope::metastable_roots` with a note; a critical point where
another root or another phase is more stable has `metastable = Some(true)` and a note. Such points are not on the true
phase boundary. In the three-phase check a supplied trial can overflow; the other trials then decide, and the number of
failed trials is in `Envelope::failed_trials` and the notes.

Each converged envelope point is checked for stability of the bulk phase against a third phase when
`max_phases >= 3`; where it fails, the two-phase envelope is not the true boundary and the note says so (three-phase
envelopes are milestone 4+ work).

Independent check of the critical point: Heidemann and Khalil [HK80] (Michelsen and Heidemann's form [MH81]):
solve the two criticality conditions (singular quadratic form of the Helmholtz Hessian and vanishing cubic form) in
`(T, v)`. Implemented as a separate function `critical_point(model, z)`; the envelope's interpolated critical point
and this one must agree within 0.05 K and 0.5 kPa in the tests.

---

## 11. Convergence criteria: one table

| Calculation | Converged when | Iteration limit | On limit |
|---|---|---|---|
| Cubic root polish | `abs(dZ) < 1e-15 max(1, abs(Z))` | 8 | accept (already at rounding level) |
| Rachford-Rice | `abs(f) < 1e-15` or bracket `< 1e-15 max(1, abs(beta))` | 100 | error |
| Stability trial | `max abs(ln W_i + ln phi_i - d_i) < 1e-10` | 100 | trial "not converged"; counts only if `tm < -1e-6` |
| Instability verdict | `tm < -1e-9` | | |
| PT flash | `max abs(ln f_i^V - ln f_i^L) < 1e-10` | 15 SS-type + 50 Newton | `NotConverged` |
| Trivial solution | `sum (ln K_i)^2 < 1e-8` | | back to stability |
| Fixed-beta flash, envelope point | `max abs(F) < 1e-10`; the flash also `max abs(d ln K) <= 0.01 max abs(ln K)`, twice (D168) | 30 (flash), 10 (envelope) | tracer fallback / step halving |
| PH, PS | `abs(r) < 1e-9 max(1, abs(spec))`, or `1e-7` with bracket `< 1e-7 K` | 100 outer | `NotConverged` |
| Pure saturation | `abs(ln phi^L - ln phi^V) < 1e-12` | 50 | `NotConverged` |
| TV | `abs(v - V_spec) < 1e-10 V_spec` | 100 | `NotConverged` |

Tolerances are in `FlashTol` with these defaults; tests may tighten them, production code does not loosen them.

---

## 12. Identities every implementation must satisfy (property tests)

For random compositions (2 to 12 components drawn from the database), `T` in 100 to 800 K, `P` in 1e3 to 1e8 Pa:

1. `sum_i x_i ln phi_i = G^r / RT = Z - 1 - ln(Z - B) - (A/B) L` (closed form, section 1.6).
2. Gibbs-Duhem: `sum_i x_i (d ln phi_i / d n_j) = 0` for every `j`; the matrix is symmetric (relative 1e-9).
3. `sum_i x_i d ln phi_i/dP = (Z - 1)/P`; `sum_i x_i d ln phi_i/dT = -H^r / (R T^2)`.
4. Every analytical derivative of section 3 against a central finite difference with step `1e-5 * max(|x|, 1e-3)`:
   relative agreement 1e-6 (first derivatives), 1e-5 (second). Amended 2026-11-14 (D46), because the difference
   quotient, not the derivative, was wrong in three situations: the step in `V` is `1e-5 (V - B)` (for a compressed
   liquid `1e-5 V` is not small against the free volume); `dv/dP` is differenced with a pressure step that changes
   `v` by about 1e-5 relative, at most `P / 2`; a quotient of `ln phi` at `(T, P)` counts only above its rounding
   noise `16 ulp(1) / (2 h)` (`ln phi` carries the rounding of `Z` whatever its own size). Deviations are relative
   to the larger of the value and the largest element of its vector or matrix.
5. `G^r = H^r - T S^r`; `Cp^r = dH^r/dT|P` and `Cv^r` against finite differences.
6. Ideal-gas limit at `P = 1 Pa`. Amended 2026-11-14 (D46): the fixed bounds first written here (`|Z - 1| < 1e-6`,
   `|ln phi_i| < 1e-6`, `|H^r| < 1e-2 J/mol`) do not hold for cold, heavy mixtures (the worst of 1500 random
   states has `Z - 1 = -1.1e-5`: `A` is not small at 100 K). The test is the second-virial limit, within 1e-3
   relative: `Z - 1 = B - A`; `ln phi_i = (b_i - (2 sum_j x_j a_ij - a) / (R T)) P / (R T)`;
   `H^r = P (b - 2 a / (R T) + T a' / (R T))`.
7. Pure-fluid limit: a mixture with `x_1 = 1 - 1e-13` gives the pure-component results to 1e-9. Amended
   2026-11-15 (D77): the trace has a real first-order effect, 1e-13 times a composition derivative, which is not
   negligible against 1e-9 when the pure value is near zero (helium's residual enthalpy beside traces of heavy
   compounds: 1.1e-9). The mixture is evaluated at traces of 1e-13 and 2e-13 and extrapolated linearly to zero
   (`2 a - b`), and that limit is compared with the pure component (noise allowance tripled for the combination).
8. Component-order invariance: permuting the component order permutes the results. (Exact equality is not
   required: summation order changes the last bits. Agreement 1e-12 relative. The determinism rule applies to the
   same request, not to permuted requests.)
9. Flash: material balance `|z_i - sum_k beta_k x_ik| < 1e-12`; equal fugacities; `G` of the result not above `G`
   of any state visited; result independent of warm start to 1e-9.
10. PT -> PH -> PT and PT -> PS -> PT round trips (section 8.5).
11. Volume translation leaves K-values, `beta`, `S`, `Cp` unchanged and shifts `v` by exactly `c`.

---

## 12A. Transport properties (milestone 5; design note M5-0, D140)

Status: **ruled 2026-11-21 (D141): every recommendation (a) of D140 Q1 to Q13 approved by the owner.** Where a
line below says "question Qn", the ruling is D140's option (a) for that question. Crate:
`fs-transport` (ARCHITECTURE 4.6); it reads `fs-thermo` and `fs-flash` results, and neither depends on it.

**Sources.** Equations, constants and ranges are transcribed from the page images of the owner's copies (values only, D1, D17); page and equation numbers stand
in the head of each source file of `crates/transport/src/` and in the decision named below. The tables of 12A.2 to 12A.5 say what was built (updated by D178);
the design questions of 2026-11-21 are in D140, their rulings in D141.

### 12A.1 Common rules (proposed)

- **Inputs.** Each method takes T, P, the phase composition and the phase's reported properties (`PhaseProps`:
  molar volume, density, molar mass). Which density feeds a density-based method (LBC, Pedersen CS,
  Macleod-Sugden, IAPWS) is question Q4.
- **Outside the validity range:** the value is computed and carries a warning naming the method, the variable and
  the range (as for the hydrate and correlation warnings). IAPWS releases: outside their stated range the value is
  refused, naming the bound (as D125 for IF97 Regions 3 and 5). Question Q10.
- **Missing component data:** never a silent zero. A value from an estimation method is graded "estimated" with the
  method named (D37); with no method, the property is refused for that phase with the compound named. Question Q9.
- **Overall multiphase values:** `NotApplicable`, reason "single-phase property", as speed of sound (4.1).
  Question Q13.
- **No tuning to HYSYS** (D25). HYSYS may later be a parity test only; no HYSYS request is needed for M5-0.
- **Fits.** The methods are published correlations with published constants; the engine fits nothing by default.
  A fit arises only where component data must be estimated or regressed (Chung kappa, parachors, LBC critical
  volumes of pseudo-components). Each such fit needs a fit set, an out-of-sample test and a consistency test
  before adoption (owner's rule, D130 standard), listed per method below.

### 12A.2 Gas viscosity (M5-1)

| Item | Chung et al. 1988 [C88], default | Lee, Gonzalez and Eakin 1966 [LGE66] |
|---|---|---|
| Built | `gas_viscosity.rs` (D143): Eqs. 2, 6 to 11, 14 to 27, Tables I and II | the same file: Eqs. 6 to 9 |
| Range, warning | 70 to 973 K, 344.7 MPa, Tr above 0.4, reduced density below 2.5 | 310.93 to 444.26 K, 55.158 MPa, natural gases |
| Component data | Tc, Vc, omega, dipole moment (D153), kappa of Table I; without a dipole 0 up to 5 mol %, without Vc left out up to 0.5 mol % (D178) | phase density and molar mass |
| Tests | V055 pure gases, V056 measured natural gases, V061 identities | V056, V061 |
| Water | its dipole and kappa; a pure-water vapour by IAPWS (D153) | warned when not a trace |

### 12A.3 Liquid viscosity (M5-2)

| Item | Pedersen corresponding states [PF87; PCS24], default | Lohrenz, Bray and Clark 1964 [LBC64] |
|---|---|---|
| Built | `liquid_viscosity.rs` (D144), methane reference [HMH75]; petroleum phases cut by cut, `cut_viscosity.rs` (D162, D166, D176) | the same file (D144) |
| Range | refused below a reference temperature of 61.37 K; petroleum: see D166 | needs Vc |
| Polar liquids | alcohols and sulfolane to 10 mol %, amines, glycols and water to 2 mass % (D177, D178, `solvents.rs`); from 90 mol % solvents and water their own method, below; between, refused | the same |
| Tests | V058, V061, V073, V076, V078 | V057, V061 |

**Solvents and their solutions** (D179, `solution_viscosity.rs`, whichever method is chosen): alcohols, glycols, amines and sulfolane, pure, mixed and with water.
`ln eta = ln eta_w + sum w_i [ln eta_i - ln eta_w + w_w sum (c_ik + d_ik 300/T)(S - w_w)^k] + 0.0699 S^2 P/100 bar`, mass fractions, S the share of all solvents, eta_w by IAPWS.
Constants: `data/transport/solution-viscosity.csv`, **the project's own regression**, scored on papers it had not seen. Carbon dioxide on monoethanolamine: `6.813 z + 18.808 z^2`; other dissolved components to 10 mol % as 0.3 mPa s.
A solvent of at most 1 mass % takes no value away. Refused: outside a solvent's temperatures, two solvents with less than 10 mass % water, sulfolane with water, carbon dioxide in other amines above 0.015 mol per mol of solution. Tests: V081 to V084.

### 12A.4 Thermal conductivity (M5-3)

| Item | Vapour: Chung et al. 1988 [C88], default | Liquid: Rice-Teja 1981 with 16 reference fluids, default | Water: IAPWS 2011, industrial form (Huber et al. 2012) |
|---|---|---|---|
| Built | `thermal_conductivity.rs` (D146, D148): Eqs. 9, 12, 13, Table IV | `rice_teja/` (D148; mixtures D172) | `water_iapws.rs` (D146) |
| Range | 80 to 973 K, 124.7 MPa | each reference below 0.9 of its critical temperature | refused in IF97 Regions 3 and 5 |
| Not covered | polar components: non-polar form to 5 mol %, then refused (D177, D178) | components without a reference: left out to 2 mol %, carbon dioxide to 20 (D178), then refused (D177) | |
| Tests | V059, V061 | V059 | V053 |

Pedersen corresponding states is a choice for both phases (D146).

Ely and Hanley 1983 [EH83] is in DATA_SOURCES but not in the M5 plan; Q12 asks whether it stays out.

**Dense fluids (D171, built; viscosity and conductivity).** By the density of the phase, whatever its name: `ln y = w ln y(liquid method) + (1 - w) ln y(Chung)`.

- `w` is linear in the EOS density (untranslated): 0 at the EOS critical volume, 1 at the saturated liquid at 0.90 of the critical temperature, of the
  mixture as one fluid with its own a(T) and b (`fs_thermo::dense`).
- Liquid method, viscosity: 12A.3's default. Conductivity: Rice-Teja (D148); outside its temperatures and pressures Pedersen times Rice-Teja / Pedersen at the
  nearest state it covers; for carbon dioxide, nitrogen and methane alone, which it refuses, Pedersen with a note; refused for every other composition it refuses.
- When one of the two refuses, and for methods chosen explicitly other than these: by the name of the phase.
- Known: a step at a trace of a component Rice-Teja refuses; conductivity up to 49 % low beside the critical point.

### 12A.5 Surface tension (M5-4)

| Item | Macleod-Sugden with Weinaug-Katz mixing [M23; S24; WK43] | Water: IAPWS R1-76(2014) [IAPWS14] |
|---|---|---|
| Built | `surface_tension.rs` (D145): Weinaug-Katz Eq. 6 | `water_iapws.rs` (D145) |
| Applies to | a non-aqueous liquid against the vapour, or the densest against the lightest phase | pure water against its vapour |
| Component data | parachors, `data/transport/parachor.toml`; nitrogen 41 to 60.5, linear in the liquid's share (D178); without one left out to 0.5 mol % (D177) | none |
| Tests | V060, V061, V080 | V054 |

**Water against a gas or a hydrocarbon liquid** (D178, `water_interface.rs`; amends Q6). The other phase is the vapour, or without one the lightest non-aqueous phase. With sw the
tension of pure water at T and d the density difference in g/cm3 (IAPWS water, the other phase as reported), the tension is the sum over the other phase's mole fractions of:
- water, hydrogen and everything not named here: sw;
- carbon dioxide: Hebach 2002, not above sw; refused above 10 mol % outside 278 to 400 K and 200 bar;
- hydrocarbons and nitrogen: `ln s = W ln(liquid rule) + (1 - W) ln(gas rule)`. Gas rule 15 + (sw - 15) d. Liquid rule the curve of Firoozabadi and Ramey 1988, Fig. 9 (d not
  below 0.12, not above sw), with petroleum pseudo-components by 20 + 36 d, joined by mass fraction in the logarithm. W is 1 up to Tr = 1 and falls to 0 at 1.4,
  Tr on the mole-fraction average of the critical temperatures.

### 12A.6 Water and water-containing phases (all methods; Q5)

- Pure water, and every phase of the Steam Tables package (D125): IAPWS releases [IAPWS08] (viscosity),
  [IAPWS11] (conductivity), [IAPWS14] (surface tension), with the IF97 density at T, P if the releases permit it
  (Q5b); else the IAPWS-95 density they name, which is milestone 8.
- With solvents in it, an aqueous liquid has the viscosity of the solution (D179); conductivity and surface tension stop at 1 mass % of them (D178).
- Aqueous liquid (`liquid2`, D108) of a mixture: proposed, the pure-water IAPWS value at the phase's T and P with
  the note "dissolved components neglected", mole fraction of water shown. Alternatives in Q5.
- Vapour containing water: the gas method (Chung with water's dipole and kappa; LGE with a warning).
- Hydrocarbon liquid (`liquid1`) with dissolved water: the hydrocarbon method; water is one component.

### 12A.7 `TransportConfig` sketch and contract (no contract change made)

```rust
// fs-transport (sketch; field names to be fixed by the scaffolding step, 12A.9)
pub struct TransportConfig {
    pub vapour_viscosity: VapourViscosity,     // Chung | LeeGonzalezEakin                 (default: Q2)
    pub liquid_viscosity: LiquidViscosity,     // PedersenCs | Lbc                         (default: Q3)
    pub thermal_conductivity: Conductivity,    // Chung                                    (Q12)
    pub surface_tension: SurfaceTension,       // MacleodSugden                            (Q6)
    pub density_input: TransportDensity,       // Reported | Eos                           (Q4)
    pub aqueous: AqueousTransport,             // PureWaterIapws | HydrocarbonMethod | Refuse (Q5)
}
// fs-components: TransportData { chung_kappa: Option<Sourced<f64>>, parachor: Option<Sourced<f64>> }
// (Vc, dipole are existing fields.)
```

The contract today has a per-phase `viscosity` key, returned as `NotImplemented` ("transport properties arrive
with milestone 5"). Filling it is not a contract change. Adding `thermalConductivity`, a `surfaceTension` result
and a request field that selects methods would be; that is question Q1, and nothing is added until it is ruled.
The units exist in `fs-units` (Viscosity, ThermalConductivity, SurfaceTension).

### 12A.8 References for this section (to be supplied; full list with pages in D140)

[C84] Chung, Lee, Starling 1984; [C88] Chung, Ajlan, Lee, Starling 1988; [LGE66] Lee, Gonzalez, Eakin 1966;
[LBC64] Lohrenz, Bray, Clark 1964; [JST62] Jossi, Stiel, Thodos 1962; [ST61] Stiel, Thodos 1961; [HZ36] Herning,
Zipperer 1936; [P84] Pedersen, Fredenslund, Christensen, Thomassen 1984; [PF87] Pedersen, Fredenslund 1987;
[HMH75] Hanley, McCarty, Haynes 1975; [PCS24] Pedersen, Christensen, Shaikh 2024 (owner's copy, D69); [EH83] Ely,
Hanley 1983; [M23] Macleod 1923; [S24] Sugden 1924; [Q53] Quayle 1953; [WK43] Weinaug, Katz 1943; [IAPWS08]
R12-08; [IAPWS11] R15-11; [IAPWS14] R1-76(2014). Citations are written from the bibliographic record and are
checked against each copy on receipt.

### 12A.9 Parallel work

- **First, one scaffolding step** (part of M5-1 or a short M5-0b, owner's choice): `TransportConfig`, the
  `TransportData` fields, the dispatch in `crates/transport/src/lib.rs`, the API wiring of the `viscosity` key and
  of any keys ruled under Q1. These files are shared by all four tasks.
- **Then in parallel, separate files:** M5-1 `gas_viscosity.rs` (and `chung.rs`, the Chung core), M5-2
  `liquid_viscosity.rs` (LBC, Pedersen CS, the methane reference), M5-4 `surface_tension.rs` and
  `water_iapws.rs` (IAPWS 2008 viscosity, 2014 surface tension).
- **M5-3 after M5-1:** Chung conductivity reuses `chung.rs` (kappa, dipole terms); its IAPWS 2011 part goes in
  `water_iapws.rs` after M5-4's, or in its own `water_conductivity.rs` if run alongside.
- **Shared, merged one at a time:** component data columns (proposed: one file per property under
  `data/transport/` to avoid conflicts), the validation case files, and `validation/determinism.hash`: each task
  rebases and regenerates the hash after the previous task merges.

---

## 13. What is deliberately not in this design yet

GERG-2008, IAPWS-95 and IF-97 (IF-97 is milestone 4, task M4-6; IAPWS-95 milestone 8), the equations of the
transport methods (section 12A is a plan; each equation is transcribed from its source by tasks M5-1 to M5-4, D140), activity models, CPA, electrolytes, solids other than hydrates, and the full
detail of three-phase, hydrate and UV algorithms. Each gets its own design section, written in a session tagged
[Opus] in `docs/STATUS.md` (D110; was [Fable]), before it is implemented.

---

## 14. References

- [AL81] Aly, F.A., Lee, L.L. Self-consistent equations for calculating the ideal gas heat capacity, enthalpy and
  entropy. Fluid Phase Equilib. 6 (1981) 169-179.
- [CN75] Crowe, C.M., Nishio, M. Convergence promotion in the simulation of chemical processes: the general
  dominant eigenvalue method. AIChE J. 21 (1975) 528-533.
- [GCP66] Gunn, R.D., Chueh, P.L., Prausnitz, J.M. Prediction of thermodynamic properties of dense gas mixtures
  containing one or more of the quantum gases. AIChE J. 12 (1966) 937-941.
- [HK80] Heidemann, R.A., Khalil, A.M. The calculation of critical points. AIChE J. 26 (1980) 769-779.
- [HT79] Hankinson, R.W., Thomson, G.H. A new correlation for saturated densities of liquids and their mixtures.
  AIChE J. 25 (1979) 653-663.
- [PCS14] Pedersen, K.S., Christensen, P.L., Shaikh, J.A. Phase Behavior of Petroleum Reservoir Fluids, 2nd ed.
  CRC Press, 2014 (Peneloux-type volume correction for Peng-Robinson).
- [KW12] Kunz, O., Wagner, W. The GERG-2008 wide-range equation of state for natural gases and other mixtures: an expansion
  of GERG-2004. J. Chem. Eng. Data 57 (2012) 3032-3091.
- [LK75] Lee, B.I., Kesler, M.G. A generalized thermodynamic correlation based on three-parameter corresponding
  states. AIChE J. 21 (1975) 510-527.
- [LN92] Leibovici, C.F., Neoschil, J. A new look at the Rachford-Rice equation. Fluid Phase Equilib. 74 (1992)
  303-308.
- [M80] Michelsen, M.L. Calculation of phase envelopes and critical points for multicomponent mixtures.
  Fluid Phase Equilib. 4 (1980) 1-10.
- [M82a] Michelsen, M.L. The isothermal flash problem. Part I. Stability. Fluid Phase Equilib. 9 (1982) 1-19.
- [M82b] Michelsen, M.L. The isothermal flash problem. Part II. Phase-split calculation. Fluid Phase Equilib. 9
  (1982) 21-40.
- [M87] Michelsen, M.L. Multiphase isenthalpic and isentropic flash algorithms. Fluid Phase Equilib. 33 (1987)
  13-27.
- [M94] Michelsen, M.L. Calculation of multiphase equilibrium. Comput. Chem. Eng. 18 (1994) 545-550.
- [M99] Michelsen, M.L. State function based flash specifications. Fluid Phase Equilib. 158-160 (1999) 617-626.
- [MH81] Michelsen, M.L., Heidemann, R.A. Calculation of critical points from cubic two-constant equations of
  state. AIChE J. 27 (1981) 521-523.
- [MM07] Michelsen, M.L., Mollerup, J.M. Thermodynamic Models: Fundamentals and Computational Aspects, 2nd ed.
  Tie-Line Publications, 2007.
- [MSR88] Munck, J., Skjold-Jorgensen, S., Rasmussen, P. Computations of the formation of gas hydrates.
  Chem. Eng. Sci. 43 (1988) 2661-2672.
- [P82] Peneloux, A., Rauzy, E., Freze, R. A consistent correction for Redlich-Kwong-Soave volumes.
  Fluid Phase Equilib. 8 (1982) 7-23.
- [PKP78] Plocker, U., Knapp, H., Prausnitz, J. Calculation of high-pressure vapor-liquid equilibria from a
  corresponding-states correlation with emphasis on asymmetric mixtures. Ind. Eng. Chem. Process Des. Dev. 17
  (1978) 324-332.
- [PPO01] Poling, B.E., Prausnitz, J.M., O'Connell, J.P. The Properties of Gases and Liquids, 5th ed.
  McGraw-Hill, 2001.
- [PR76] Peng, D.-Y., Robinson, D.B. A new two-constant equation of state. Ind. Eng. Chem. Fundam. 15 (1976)
  59-64.
- [PR76b] Peng, D.-Y., Robinson, D.B. Two and three phase equilibrium calculations for systems containing water.
  Can. J. Chem. Eng. 54 (1976) 595-599.
- [PR80] Peng, D.-Y., Robinson, D.B. Two- and three-phase equilibrium calculations for coal gasification and
  related processes. In: Thermodynamics of Aqueous Systems with Industrial Applications, ACS Symposium Series 133
  (1980) 393-414.
- [PR78] Robinson, D.B., Peng, D.-Y. The characterization of the heptanes and heavier fractions for the GPA
  Peng-Robinson programs. GPA Research Report RR-28, 1978.
- [RR52] Rachford, H.H., Rice, J.D. Procedure for use of electronic digital computers in calculating flash
  vaporization hydrocarbon equilibrium. J. Pet. Technol. 4 (1952) 19.
- [S72] Soave, G. Equilibrium constants from a modified Redlich-Kwong equation of state. Chem. Eng. Sci. 27
  (1972) 1197-1203.
- [SW91] Setzmann, U., Wagner, W. A new equation of state and tables of thermodynamic properties for methane.
  J. Phys. Chem. Ref. Data 20 (1991) 1061-1155.
- [SW92] Soreide, I., Whitson, C.H. Peng-Robinson predictions for hydrocarbons, CO2, N2 and H2S with pure water
  and NaCl brine. Fluid Phase Equilib. 77 (1992) 217-240.
- [SW96] Span, R., Wagner, W. A new equation of state for carbon dioxide. J. Phys. Chem. Ref. Data 25 (1996)
  1509-1596.
- [T82] Thomson, G.H., Brobst, K.R., Hankinson, R.W. An improved correlation for densities of compressed liquids
  and liquid mixtures. AIChE J. 28 (1982) 671-676.
- [VO11] Venkatarathnam, G., Oellrich, L.R. Identification of the phase of a fluid using partial derivatives of
  pressure, volume, and temperature without reference to saturation properties. Fluid Phase Equilib. 301 (2011)
  225-233.
- [VP59] van der Waals, J.H., Platteeuw, J.C. Clathrate solutions. Adv. Chem. Phys. 2 (1959) 1-57.
- [W69] Wilson, G.M. A modified Redlich-Kwong equation of state, application to general physical data
  calculations. AIChE 65th National Meeting, Cleveland, 1969, paper 15C.
- [WM89] Whitson, C.H., Michelsen, M.L. The negative flash. Fluid Phase Equilib. 53 (1989) 51-71.
- [YG73] Yamada, T., Gunn, R.D. Saturated liquid molar volumes: the Rackett equation. J. Chem. Eng. Data 18
  (1973) 234-236.
