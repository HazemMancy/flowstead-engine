# Property packages: CPA, GERG-2008 and Lee-Kesler-Plöcker

Design of task D181 (2026-12-24, [Opus]), approved by the owner on 2026-12-25. Rulings: decision D181. Tasks: D182 to D189 (section 7).

**CPA's data are built (D185): its constants, pairs and scores replace those of sections 3.3 to 3.6 and 9 where they differ.** Two corrections: the "41 and 55 %" of the published CPA set on dried gas is the paper's print, the set itself gives 28.5 %; and TEG ships with the published modified Elliott pair (k -0.238, e -0.443), not CR-1 with k -0.211.

**Reading guide.** Section 1 says what is built and how it compares with Peng-Robinson; 2 how the packages reach the unit operations; 3 to 5 the three models; 6 speed; 7 the tasks; 8 the failed tests; 9 where each constant comes from; 10 the papers wanted.
PR: Peng-Robinson. LKP: Lee-Kesler-Plöcker. MEG, DEG, TEG: ethylene, diethylene, triethylene glycol; PG: propylene glycol. MEA, DEA, MDEA: mono-, di-, methyldiethanolamine. a_w, gamma_w: activity and activity coefficient of water. k: k_ij.

**Rules of the scores.** Limits and the choice of fit and test papers were written down before each score. The pairs follow the papers of D130, D134, D149 and D180 (glycols; its own branch). A limit is not changed after a result. The water-glycol work after its first scores was not blind.
The prototype is outside the repository; the engine's code is written new, from the equations. The coordinator checked the main results with a prototype of its own (decision D181).

## 1. What is built, and why

| Package | What it brings | What it does not |
|---|---|---|
| **CPA** | Gases and hydrocarbons **dissolved in water** (PR misses 69 to 100 % of them). Methanol and ethanol with water. Glycol lost to the gas. Aromatics in TEG, much closer but not good | TEG dehydration. Water content of gas (PR is as good). Absorption of CO2 and H2S in amines: no package here can |
| **GERG-2008** | Reference density and sound speed of natural gas (0.1 %) | 34 of our 55 compounds: refused by name. Not coded yet |
| **Lee-Kesler-Plöcker** | Natural gas Z 0.20 % off the reference (PR 1.90 %); liquid density and heat of light hydrocarbons | Water, alcohols, glycols; no critical point |

**Peng-Robinson against CPA, on measured data that neither was fitted to**

| Pair | What was measured | Peng-Robinson | CPA | Limit | Better |
|---|---|---|---|---|---|
| **Water in gas dried by TEG** | measured directly, 59 states, 60 to 125 bar (Qvistgaard 2023) | **13 to 17 %** (rms, left out of the fit) | **41 and 55 %** (average, the best published set; by its authors) | 10 % | **PR**; both fail |
| TEG + water | five sources of the liquid, each left out in turn, pooled error | **14.5 %** | **14.4 to 14.7 %** | 10 % | equal; both fail |
| MEG + water | boiling T; vapour; water activity | 0.88 K; 0.017; 0.008 | 0.91 K; 0.003; 0.012 | 1.0 K; 0.02; 0.02 | equal, both pass |
| DEG + water | boiling T (one paper, other pressures) | 0.83 K | 0.88 K | 1.0 K | equal, both pass |
| Propylene glycol + water | water activity at 298 K; at freezing | 0.010; 0.015 | 0.014; 0.004 | 0.02 | equal, both pass |
| Methanol + water | boiling T; vapour; **water activity coefficient** | 0.24 K; 0.010; **0.032** | 0.53 K; 0.011; 0.002 | 1.0 K; 0.02; 0.010 | **CPA**: PR fails the last |
| Ethanol + water | boiling T; vapour | 0.67 K; **0.027** | 0.28 K; 0.008 | 1.0 K; 0.02 | **CPA** |
| MEA + water | boiling T; vapour | **3.14 K; 0.035** | **1.43 K**; 0.008 | 1.0 K; 0.02 | **CPA**, but T fails |
| CO2 + water | water in the gas; CO2 in the water | **11.8 %; 97 %** | **13.4 %**; 3.9 % | 10; 15 % | **CPA** for the water side |
| H2S + water | water in the gas; H2S in the water | 6.9 %; **69 %** | 6.7 %; 12.7 % | 10; 15 % | **CPA** |
| MEG lost to gas over aqueous MEG | Folas 2007; Kruger 2018 | **5.4; 4.9 times too high** | 21 %; 8 % off | 30 % | **CPA** |
| Water in that gas | the same | 10; 12 % | 9; **20 %** | 10 % | PR slightly |
| TEG lost to dry methane | Jerinic 2008 | +38 % on average, 56 % off | **3 times too low** | 30 % | neither |
| Benzene, toluene in TEG | activity at infinite dilution, two papers | **59 to 92 % too low** | **27 to 60 % too high** | 20 % | CPA, not usable yet |
| Water in benzene; benzene in water | above 100 C | 12.6 %; **99 %** (dissolved) | 11.7 %; 11.8 % | 20; 40 % | **CPA** |

PR: the engine's shipped constants, or D180's for the glycols. Bold: a limit is missed.

**For drying gas with TEG, Peng-Robinson is the better package** (3.6): on measured water in the gas it is 13 to 17 % off, the published CPA sets 41 to 59 %. On the liquid alone the two are equal. Our own CPA sets have not been scored on that gas: the first TEG job of D185. Neither package is for final design.

## 2. How the packages reach the unit operations

Builds on `M6-DESIGN.md` 3.1, 3.2 and 3.5. Ruled by the coordinators of milestones 5 and 6.

1. **No new interface above the flashes.** All three packages reach the units through the **same** implementation of `Fluid` that M6-1B builds for the cubic packages. The change is **below** it, in `crates/flash` and `crates/thermo`.
2. **`Fluid`, `StateSpec`, `FluidState` and `FluidError` can carry all three packages.** M6-1B adds the five small things of 2.4.
3. **Before M6-1B is merged**, the three equations can be built and tested as pure models in new files of `crates/thermo`.
4. PR and SRK: same code in the same order, same hash.

An implementation of `Fluid` for each package would copy the choice of flash, the labels and phase keys (D91, D101, D108, D163, D170), the transport calls with their water rules and the notices, several hundred lines each, and every later ruling would have to be made in each copy.
IF97 and black oil differ: they are on a mass basis without a composition, so they have their own.

### 2.1 One trait for what a flash needs

New file `crates/thermo/src/package.rs`. It is below the flashes; no unit ever sees it.

```rust
pub trait PropertyPackage: Send + Sync {
    fn name(&self) -> &'static str;
    fn set(&self) -> &ComponentSet;
    fn model(&self) -> &dyn ThermoModel;
    fn basis(&self) -> Basis;
    // as CubicPackage has them today
    fn phase_props(&self, t, p, x, root) -> Result<PhaseProps, ThermoError>;
    fn phase_props_as(&self, t, p, x, root, label) -> ..;
    fn phase_props_bubble(&self, t, p, x, root, bubble) -> ..;
    fn phase_props_without_energy(&self, t, p, x, root, label, bubble) -> ..;
    fn needs_bubble_pressure(&self, x) -> bool;
    // what the flashes read from the fields of CubicPackage today
    fn shift(&self, t, x) -> f64;                      // volume_shift.c; 0 for the new packages
    fn single_label(&self, t, p, x, root) -> Result<PhaseLabel, ThermoError>;   // eos.solve + phase_label_with
    fn labels_dense_gas(&self) -> bool;                // label_convention == PhaseIdentification
    fn water(&self) -> Option<usize>;                  // eos.constants(i).water
    fn liquid_weight(&self, x, eos_volume) -> Option<f64>;                      // transport, D171
    /// Range and pair warnings; Err refuses the state. A phase: fraction, x, its evaluation.
    fn state_notes(&self, t, p, phases: &[(f64, &[f64], &PhaseEval)]) -> Result<Vec<String>, ThermoError>;
    fn as_cubic(&self) -> Option<&CubicPackage> { None }
}
impl PropertyPackage for CubicPackage { /* the present code, called, not rewritten */ }
```

`ThermoModel` (in `model.rs`) gets one method with a default, so no present implementation changes:
`fn discontinuities(&self, z) -> Vec<f64> { vec![] }`, the water alpha switch that `ph.rs::water_switches` reads from `eos.config()`.
`ThermoError` gets one variant: `NotAvailable { package, what }`.

### 2.2 Every function that changes

Only the type of one argument changes, `&CubicPackage` to `&dyn PropertyPackage`. A call with `&pkg` still compiles, so callers do not change.

| File | Public functions | Private ones that follow |
|---|---|---|
| `flash/ph.rs` | `flash_ph`, `flash_ps`, `flash_ph_water`, `flash_ps_water`, `flash_energy_of` | `Solver`, `flash_energy`, `water_switches`, `at_vapour_fraction`, `across_jump` |
| `flash/tv.rs` | `flash_tv`, `flash_uv`, `flash_volume_of`, `flash_internal_energy_of` | its solver `Tv`, `at_vapour_fraction`, `two_phase`, `across_jump` |
| `flash/stream.rs` | `stream_props`, `stream_props_without_energy`, `incomplete_present` | `props_of`, `labels`, `dense_gas`, `single_liquid`; the five warning functions move behind `state_notes` in the same order |
| `flash/free_water.rs`, `free_water_flash.rs` | `flash_pt_water`, `flash_p_vf_free_water`, `flash_t_vf_free_water` | `feed_checks`, `checked_feed`, `vf_flash`, `as_gas` |
| `flash/water_dew.rs` | `water_dew_t`, `water_dew_p`, `water_content` | its two solver structs |
| `flash/envelope.rs` | `critical_points`, `stability_limit`: `&CubicEos` to `&dyn ThermoModel` | the same functions' search ranges |
| `flash/hydrate.rs` | **none now.** It stays on `&CubicPackage`; another package is refused above it | none |

No change: `pt.rs`, `multiphase.rs`, `stability.rs`, `saturation.rs`, `gas_or_liquid.rs`, `phase_envelope`. They already take `&dyn ThermoModel`.

### 2.3 In `crates/unitops/src/fluid/`

`EosFluid.pkg: CubicPackage` becomes `Box<dyn PropertyPackage>`, and four direct uses of the cubic go through the trait: `alpha_limit`, `alpha_text` (`eos.constants(i).tc` to `model.critical(i).tc`, the same number), the water index, `liquid_weight`. Nothing else.

### 2.4 What M6-1B adds to `Fluid`

| What | Why |
|---|---|
| `PhaseData::Eos(PhaseProps)` and `PhaseData::Steam(Props)` | names by content, not "cubic" |
| `NoticeCode`: `PackageRange`, `PairData`, `NoReaction` | the enum is closed |
| `critical_pressure(i) -> Option<f64>`, `ideal_gas_gamma(t, z) -> Result<f64, FluidError>`, `z` on the fluid's amount basis | the valve coefficient needs both, for every package. The mean over a mixture is the valve's rule |
| `liquid_weight` called in one place | it takes a cubic today |
| the name `EosFluid`, `fluid/eos.rs` | it will hold five models |

`waterDew` is a method of the concrete fluid, not of `Fluid`; the same place serves the bubble and dew points of a stream.

### 2.5 Checked, and enough as it is

- **`PhaseProps`, `PhaseEval`.** Every package has an EOS volume. `n_roots` keeps the cubic's meaning, 3 when a vapour and a liquid root exist, else 1: `pt.rs` and the envelope tracer read it. `phase_identification` has no reader outside `crates/thermo`; Lee-Kesler-Plöcker writes NaN, never reported.
  `LabelRule` gets one more variant, `PseudoCritical`.
- **Phase keys.** Enough. The aqueous phase is the liquid with more than half water by mole. TEG of 99 mass % has 8 mol % water: beside a gas it is `liquid1`, beside an oil `liquid2` only when it is the denser. No change; case V200 must show on which separator port it leaves.
- **`Hint`.** CPA needs no start of its association state: cold starts from the ideal gas and from close packing found every root in 40,000 random states. A stored start would also break 12.3 of `M6-DESIGN.md` (same bits).
- **Range of validity.** Checked on the final state, not in every evaluation: a PH search may pass outside. A refusal is `FlashError::Refused` with its text.
- **Compounds a package lacks.** The package is not built and the flowsheet is `invalid`, naming them. The compound list decides, also at zero flow.
- **Reference state.** Every package takes the engine's ideal gas and basis and adds its residual, so all agree at low pressure. GERG's own ideal gas (its Table A1) differs by at most 0.08 % in Cp0 for methane, nitrogen, carbon dioxide, ethane and propane and 0.18 % for n-butane, 250 to 450 K; ideal sound speed 0.01 %.
  The other 15 compounds are checked in task D184, limit 0.2 %. GERG's gas constant, 8.314472 J/(mol K), stays inside its model. Molar masses are the engine's.
- **Density.** CPA: COSTALD, as the cubic packages; its own volume is 2 to 5 % off for the glycols and is used inside the flash only. GERG and Lee-Kesler-Plöcker: their own; `liquidDensity` is refused by name. `volumeShift` is refused by all three.
- **Transport.** The methods take T, P, x, density and molar mass. `liquid_weight` of a new package uses a Peng-Robinson companion for the two reference volumes and the package's own volume.

### 2.6 What each package refuses

| Asked | CPA | GERG-2008 | LKP |
|---|---|---|---|
| PT, PH, PS, P-VF, T-VF; one or two phases | yes | yes | yes |
| Three phases | yes | yes | no: refused with water present |
| Critical point | yes | yes | **no**: no F(T, V, n). `NotAvailable`; the envelope is drawn without it, with a note |
| Free-water mode | refused | refused | refused |
| Water dew point and content | yes | yes, warned | refused |
| Hydrates | refused | refused | refused |
| Hypotheticals | yes, warned | refused by name | yes, warned |
| CO2 or H2S with an amine and water | warned, code `NoReaction` | not in GERG | refused |

Each refusal names the package, what was asked, and what to use.

**Bubble and dew points of a stream with GERG** (`saturationFor`): null means every stream, by the owner's approval. An exception for GERG is the owner's decision, with times measured in the engine (task D189).

### 2.7 No number moves: the gate of the interface step

1. `validation/determinism.hash` as on main at that time, on x86_64 and wasm32.
2. The JSON of the benchmarks and of every test in `crates/api/tests` byte for byte, and the complete dump of M6-1A's gate, before and after. Both block.
3. V095 calls each function of 2.2 with `&CubicPackage` and through a `Box<dyn PropertyPackage>`: equal bits, equal notes in equal order.
4. PT, PH and stream properties with 12 compounds within 3 % of the time before: median of repeated runs on an idle computer.

## 3. CPA

### 3.1 Equations

SRK plus association with the simplified radial distribution function, g = 1 / (1 - 1.9 eta), eta = b rho / 4.
Source: Kontogeorgis et al. 1999, Eq. 2 and 3; the form for mixtures as in Derawi et al. 2003 (glycols with water), Eq. 4 to 9. Sets of 1996 (another g) and sets of PR-based CPA are never mixed with it.

```
F = F_SRK(T,V,n) + F_a        F = A_residual / (R T)
F_a      = sum_i n_i sum_A (ln X_Ai - X_Ai/2 + 1/2)
1/X_Ai   = 1 + (1/V) sum_j n_j sum_B X_Bj D_AiBj
D_AiBj   = g(rho) [exp(e_AiBj/RT) - 1] beta_AiBj b_ij ,  b_ij = (b_i + b_j)/2
h        = sum_i n_i sum_A (1 - X_Ai)
P_a      = -(RT/2V) (1 + rho dln g/drho) h
ln phi_i(a) = sum_A ln X_Ai - (h/2) dln g/dn_i
```

- Only the SRK part has k_ij: a = sum sum x_i x_j sqrt(a_i a_j)(1 - k_ij), b linear.
- **Second derivatives** (Newton flash, envelope, critical point), after Michelsen and Hendriks 2001: F_a is the stationary value of Q(X, T, V, n), so F_yz = Q_yz - Q_yX (Q_XX)^-1 Q_Xz. One factorisation gives all of them. They fill the engine's existing `Helmholtz` struct, and everything above it is reused.
- **Sites.** 2B: 1 donor, 1 acceptor (methanol, ethanol). 4C: 2 and 2 (water, glycols, MEA). One solvating site, of one kind (D182): CO2 and H2S bond to the acceptor sites of water, alcohols and glycols; aromatics accept hydrogen from their donor sites. So the two do not compete. Only donor-acceptor bonds.
- **Cross-association.** CR-1: mean energy, geometric mean of beta. Elliott: D_ij = sqrt(D_i D_j). The rule belongs to the pair and is stored with its k_ij.
- **Solvation.** Energy = half of the associating partner's; beta fitted (Raghunanan 2024, Eq. A-63, A-64, after Kontogeorgis and Folas 2010).

### 3.2 Numerics

| Item | Finding | Design |
|---|---|---|
| Site fractions | **Substitution, even damped, stalls near 1e-6 when a solvating compound is present** (300 steps; error up to 7e-6 in ln phi). Second-order steps on Michelsen and Hendriks's Q: 8e-15 against an independent solve | 3 damped substitutions, then second-order steps; closed form for one compound with equal sites; not converged is an error, never a value |
| Volume | not cubic; normally one or three roots | two cold starts in y = b rho: from the ideal gas upwards and from close packing downwards, Newton (40,000 states, none missed); no state kept between calls; the Gibbs energy chooses. A scan on a grid can step over two close roots |
| No association | exact SRK | the association code is skipped, not added as zero: bits equal to the engine's SRK. Test |
| Stability test | **Plain substitution does not converge** in water with glycol: it swings between two states for ever, and an unconverged trial looks like a split. The scoring prototypes of this task and of D180 were misled by it | the engine's test ends in a second-order step (D109); an unconverged trial must be an error, never a split. Test with TEG + water at 250 K |
| Near critical | CPA has the critical point of its fit, above the real one for water and alcohols | warning within 5 % of Tc of the main associating compound |
| Low temperature | exp(e/RT) grows; solved to 250 K in the split tests | refused below 200 K for a phase with associating compounds; warned below the range of the set |

Checks passed by the prototype: Gibbs-Duhem 1.5e-8 (numerical derivative); site fractions 8e-15.

### 3.3 Pure parameters

| Compound | Scheme | b | a0 | c1 | e | beta | Source | Vap. pressure / liquid volume error |
|---|---|---|---|---|---|---|---|---|
| Water | 4C | 0.014515 | 1.2277 | 0.67359 | 166.55 | 0.0692 | Kontogeorgis 1999, Table 1 | 0.71 / 1.12 % (Tr 0.45 to 0.95) |
| Methanol | 2B | 0.030978 | 4.0531 | 0.43102 | 245.91 | 0.0161 | the same table | 1.11 / 0.57 % |
| MEG | 4C | 0.0514 | 10.819 | 0.6744 | 197.52 | 0.0141 | Derawi 2003, Table 5 | 0.91 / 1.58 % (paper 0.90 / 1.58) |
| PG | 4C | 0.0675 | 13.836 | 0.9372 | 174.42 | 0.0190 | the same | 1.89 / 1.51 (paper 4.78 / 1.50) |
| DEG | 4C | 0.0921 | 26.408 | 0.7991 | 196.84 | 0.0064 | the same | 1.85 / 1.59 (paper 1.77 / 1.58) |
| TEG | 4C | 0.1321 | 39.126 | 1.1692 | 143.37 | 0.0188 | the same | 3.02 / 1.61 (paper 3.04 / 1.61) |
| Ethanol, adopted | 2B | 0.04699 | 7.0957 | 0.58814 | 252.96 | 0.00662 | **own regression** | 0.45 / 0.14 % |
| Ethanol, published | 2B | 0.0491 | 8.6716 | 0.7369 | 215.32 | 0.0080 | Kontogeorgis 2006, Part 1, Table 4 | 2.93 / 0.64 % |
| MEA | 4C | 0.05488 | 9.9214 | 0.74764 | 185.41 | 0.0165 | **own regression** (the repository's Herrig equation) | 0.53 / 1.62 % |

b in L/mol, a0 in bar L2/mol2, e in bar L/mol. Tc of the alpha function: water 647.29, methanol 512.64, ethanol 514.0 (published set 513.92), MEG 720.0, PG 626.0, DEG 744.6, TEG 769.5, MEA 671.4 K. They belong to the sets and are not the engine's Tc.

- All published sets are read in their original papers. The scores of 3.5 and 3.6 were first made with water and methanol as reprinted in a thesis (Raghunanan 2024), which differ in the fourth digit; with the original constants MEG, DEG, PG, TEG, CO2 and H2S move by 0.2 points or 0.02 K at most, and no verdict changes. The methanol and ethanol rows use the original constants; the hydrocarbon, nitrogen, methane, MEA and aromatics rows were not rescored: D185 does it.
- The glycol errors in the table are against the paper's own correlations (its Table 2). **Against measured data** (D180's collection):

| Set of 2003 | Vapour pressure, 1 kPa and above | Below 1 kPa | Liquid density | Limits (10 %; 3 %) |
|---|---|---|---|---|
| MEG | 3.0 % | 6.3 % | 2.5 % | met |
| PG | 1.9 % | 8.9 % | 1.9 % | met |
| DEG | 4.6 % | 19 % (one point) | **4.2 %** | density **fails** |
| TEG | 1.6 % | **37 %** | **4.6 %** | density and low pressure **fail** |

  So liquid density is reported by COSTALD (2.5).
- **Ethanol: the own set is kept.** Rule: the published set is taken unless ours is better out of sample. On Kurihara 1993 ours gives 0.28 K and y 0.0083, the published one (Elliott, k -0.11) 0.62 K and 0.0131. Both pass.
- PG: our error is smaller than the paper prints. The limit was agreement within 0.5 points: **failed**; density agrees, and the cause is not known.
- **Amines** (Avlund et al. 2008, Table 2, simplified CPA, 4C; k with water of its Tables 4 and 5, CR-1), not scored here:

| | b | a0 | c1 | e | beta | k with water | Printed error with water |
|---|---|---|---|---|---|---|---|
| MEA | 0.05656 | 14.112 | 0.7012 | 181.77 | 0.00535 | -0.165 | P 7.1 % at 298 K, 3.7 % at 365 K |
| DEA | 0.09435 | 20.942 | 1.5743 | 161.59 | 0.0332 | -0.12 | P 4.7 % at 365 K; T 2.2 % at 0.067 bar |
| MDEA | 0.11145 | 21.659 | 1.3371 | 161.59 | 0.0332 | -0.087 | T 0.8 % at 0.40 and 0.53 bar |

  The critical temperatures of its Table 1 are 678.2, 736.6 and 741.9 K; the builder checks that the sets use them (the printed vapour pressure errors, 0.6 to 1.6 %, are the test). MDEA's e and beta are DEA's by assumption. For MEA the published set is scored against ours; it is taken unless ours is better out of sample.
- Two open papers (Wang et al., hal-01498790 and hal-01796684) have amine sets for the **PR-based** CPA: not usable here.
- Sulfolane has no donor site: SRK with one solvating site, own regression, later.

### 3.4 Compounds that do not associate

| Choice | Heptane in MEG, activity coefficient at 60 C (paper 922, measured 610) | MEG in heptane / heptane in MEG, both sides, best k |
|---|---|---|
| Fitted constants (Derawi, Table 8), k 0.047 | 908 | 1 % / 5 % |
| Engine's Tc, pc, omega in SRK, k 0.047 | **3545** | - |
| Engine's constants, own k -0.0040 | - | 38 % / 11 % |

(Measured solubilities read off the paper's Figure 11, about 5 %.)

**Ruled: the engine's constants with our own k_ij, as the default.** Without water or glycol, CPA is then exactly the engine's SRK, bit for bit, and pseudo-components work. Cost: up to 40 % on traces of glycol in oil.
**First job of D185:** score the fitted constants of Kontogeorgis 2006, Part 1, Table A2 (propane to n-eicosane, isobutane, isooctane, cyclohexane) against the engine's, with the same rules. The table has no n-nonane, n-tridecane, isopentane or aromatics; for gases with Tc below 500 K the authors use the critical constants themselves (1999, Table 1).
The paper's SRK and ours differ only in the last digits of the constants (0.08664 and 0.42748; ours 0.0866403 and 0.4274802).

### 3.5 Pairs with water: results

Every CPA k_ij here is our own fit except methanol's, which is published. Fitted on the whole fit set of D130, D149 or D180, scored on the other papers. "PR": shipped constants on the same points.

| Pair | CPA | Out of sample, CPA | PR | Limit | Verdict |
|---|---|---|---|---|---|
| Methanol | Elliott, k **-0.09** (published) | bubble T 0.53 K, y 0.0112, gamma_w 0.0018 | 0.24 K, 0.0099, 0.0316 | 1.0, 0.02, 0.010 | **pass**; PR fails gamma_w |
| Ethanol | Elliott, k -0.0983 | 0.28 K, 0.0083 | 0.67 K, 0.0272 | 1.0, 0.02 | **pass**; PR fails y |
| MEA | Elliott, k -0.2176 | 1.43 K, 0.0080 | 3.14 K, 0.0350 | 1.0, 0.02 | **fail** (T) |
| Benzene | k -0.0234, beta 0.063 | water in oil 11.7 %; oil in water 11.8 % | 12.6; 98.9 % | 20; 40 % | **pass** |
| Toluene | k -0.0617, beta 0.050 | 15.8; 24.9 % | 11.0; 99.6 % | 19.2; 40 % | **pass** |
| Ethylbenzene | k -0.0857, beta 0.0445 | 14.4; 22.5 % | 9.2; 99.9 % | 20; 40 % | **pass** |
| m-Xylene | k -0.0904, beta 0.045 | 35.4; 14.8 % | 16.7; 99.9 % | 11.2; 40 % | **fail** (water); PR too |
| n-Hexane | k -0.0854 | 9.8; 51 % (hot: a factor 3) | 17.4; 100 % | 20; 40 % | water pass, oil **fail** |
| n-Octane | k -0.0872 | 12.3; 71 % (hot 33) | 33.2; 100 % | 20; 40 % | water pass, oil **fail** |
| n-Decane | k -0.0732 | 17.3 % | 17.3 % | 5 % | **fail**; PR too |
| Cyclohexane | k 0.0328 | 42.7; 64 % (hot 6) | 18.0; 100 % | 20; 40 % | **fail** |
| CO2 | k -0.2223 + 8.58e-4 T, beta 0.139 | water in gas 13.4 %; CO2 in water 3.9 % | 11.8; 97.3 % | 10; 15 % | gas side **fail** (PR too), water side pass |
| H2S | k 0.1020, beta 0.249 | 6.7; 12.7 % | 6.9; 68.9 % | 10; 15 % | **pass** |
| Nitrogen | k -1.428 + 3.95e-3 T | 2.4; 2.4 % | 1.1; 99.8 % | 10; 15 % | pass; not outside 274 to 373 K |
| Methane | k -0.0516 | 1.5 % (gas side only) | 2.6 % | 10 % | pass; dissolved methane not tested |

- **Aromatics, CO2 and H2S need the solvating site.** With k alone the water in them is 40 to 78 % too low whatever k is.
- Nitrogen's solubility test shares its temperatures with the fit: weaker than the others.
- **Methanol:** two pairings are published: Elliott with -0.09 for 298 to 523 K (Kontogeorgis 2006, Part 2, Table 2) and CR-1 with -0.094, fitted at 298 K (Derawi 2003, Table 3). On the same test points the first passes; the second fails (1.71 K, y 0.0235). An earlier score joined -0.094 with Elliott, which nobody published; it gave 0.61 K.
- No false liquid split for methanol, ethanol, MEA (72 states, direct scan).

### 3.6 Glycols and dehydration

**MEG, DEG, propylene glycol** (D180's papers, all points; forms in the order constant, k0 + k1 T, k0 + k2 / T, as D180 gave PR):

| Pair | CPA adopted | Result | PR, D180 | Verdict |
|---|---|---|---|---|
| MEG | Elliott, constant **-0.1155** | bubble T 0.88 / 0.95 / 0.74 K, y 0.003, a_w 0.012 | 0.88 K pooled, 0.017, 0.008; needs k0 + k2 / T | **pass with one constant** |
| DEG | CR-1, constant -0.1153 | 0.69 / 1.05 K, pooled 0.88 | 0.85 / 0.82 K | pass, one paper |
| PG | Elliott, constant -0.1483 | a_w 0.0141; freezing 0.0037 | 0.0095; 0.015; needs k0 + k1 T | **pass with one constant** |

With CR-1 instead, MEG fails (a_w 0.049) and PG fails (0.051).
**Against the original papers.** Derawi 2003 prints the same values: MEG with Elliott -0.115 at 343 and 363 K, DEG with CR-1 -0.115 at 393 K. For MEG the paper prefers CR-1 on boiling data (k -0.028 and -0.012 at the two temperatures); it had no water activities near 298 K, where CR-1 fails here. Kontogeorgis 2006, Part 2, Table 1: only Elliott works for freezing points of glycols with water, only CR-1 for the boiling data of DEG and TEG. So DEG with CR-1 is not tested near freezing. **Propylene glycol with water is in neither paper: not confirmed.**
 Jia 2018 (MEG) is 11 % off with CPA too: the same discrepant paper as in D180.

**TEG + water.** The bar is D180's Peng-Robinson; the prototype reproduces its numbers exactly.

| Model | Fitted to | Chouireb | Aniya, x > 0.3 | a_w 298 K | a_w 333 K | Infinite dilution (Parrish; Bestani) | Dried gas: water, dew point |
|---|---|---|---|---|---|---|---|
| **PR, D180, k -0.2399** | Chouireb | 0.95 K | 1.71 K | +13.9 % | 3.0 % | 11; 13 % | 13.0 / 9.7 % too wet; 1.65 / 1.31 K |
| CPA, published set and k -0.211, CR-1 | Herskowitz at 297.6 K (by its authors) | 0.77 | 1.61 | 6.1 (fit) | 3.5 | **32; 41 %** | 23 / 25 % off, **too dry**; 3.5 / 3.9 K |
| The same k with the Elliott rule (not a published pairing) | - | 7.7 | - | 47 | 27 | 231; 176 | useless |
| CPA A: own set, 4 sites, e 95 | Chouireb | 0.55 | 1.32 | 6.1 | 3.9 | **37; 46 %** | 24 / 26 % off, **too dry**; 3.8 / 4.2 K |
| CPA B: own set, 6 sites, e 120 | activities | 1.20 | 2.65 | 2.4 | 2.4 | 8; 8 | 4.2 / 2.4 %; 0.5 / 0.3 K (not independent) |
| CPA, published set, k -0.257 and cross beta x 0.835 | Herskowitz, Parrish | 1.72 | 3.31 | 4.7 | 2.9 | 1; 13 | 3.4 / 6.4 %; 0.5 / 0.9 K (not independent) |
| PR, k0 + k1 T | activities | 2.78 | 4.19 | 2.6 | 2.6 | 6; 5 | 3.8 / 6.3 %; 0.6 / 0.9 K (not independent) |

(The two values of the last column: reference of Herskowitz with Parrish / with Bestani.)
Derawi 2003 fitted k to the same isopiestic activities, each temperature on its own: CR-1 -0.211 at 297.6 K (5.6 % in pressure) and -0.201 at 332.6 K (3.8 %), or with two numbers (a modified Elliott rule) 4.2 and 3.2 %. Those are errors of fits, not tests; the leave-one-out table below is the test.

- Fitted to the boiling points and judged on the rest (as the bar was), CPA is better on boiling points and at 298 K, and **much worse at infinite dilution and in the dried gas**: it does not beat the bar.
- Fitted to the activities, CPA gives good dried gas, but so does PR with k(T), to the same figure. Neither number is a test: the reference is what they were fitted to.
- **The fair test**, each source left out in turn (error in ln P or ln gamma, %):

| Left out | PR, constant | PR, k0 + k1 T | CPA, own 6-site set | CPA, 2003 set, two numbers |
|---|---|---|---|---|
| Chouireb (boiling) | 2.9 | 4.9 | 5.6 | 8.2 |
| Aniya, x > 0.3 (boiling) | 12.4 | 26.0 | 19.3 | 22.5 |
| Herskowitz (activity) | 11.2 | 6.3 | 12.7 | 5.6 |
| Parrish (infinite dilution) | 13.0 | 10.2 | 7.0 | 3.8 |
| Bestani (infinite dilution) | 24.4 | 23.7 | 21.4 | 20.5 |
| **Pooled** | **14.5** | 16.8 | **14.7** | **14.4** |

  "Beats" asked for four of five: CPA has two (own set) or three (2003 set). On the liquid, CPA does not beat Peng-Robinson.
- **HYSYS, for reference only:** its Glycol package gives 0.63 to 0.78 of the water of HYSYS PR, on the dry side, as the published CPA does. The measured activities do not support either.
- **False splits: none** for any row (72 states, direct scan). PR with k = 0 splits in all 72, so the scan does see a split.
- PR with a k(T) that follows the activity is stable too; it is not used because its boiling points are 2.5 to 2.8 K off (limit 1.0).

**The gas itself, measured** (Qvistgaard et al. 2023, open access, Table 7): 59 states with water in natural gas over TEG of 94.5 to 99 mass %, 15 to 40 C, 60 to 125 bar, 34 to 213 ppm water.

| Model | Water in the gas | How judged |
|---|---|---|
| CPA, set of 2003 with k -0.211 (4C) | 40.8 % (synthetic gas), 54.7 % (real gas), too dry | the authors' Tables 8 and 9 |
| CPA, their four other schemes (4F, 5F, 6F, 5C) | 47 to 50 % and 57 to 59 %, too dry | the same |
| PR, constant k -0.2399 (D180) | 18.0 % average, +14.9 % | not fitted to it; coordinator |
| PR, constant k fitted to the other five sources | 17.0 % rms | left out; coordinator |
| PR, k0 + k2 / T fitted to the other five | 13.3 % rms | left out; coordinator |
| PR, k0 + k2 / T fitted to all six | 9.4 % average, 0 | a fit, not a test; coordinator |
| Our own CPA sets | **not scored** | first TEG job of D185 |

- The Peng-Robinson rows use one k of 0.211 for TEG with hydrocarbons, fitted to the gas dissolved in TEG in the same paper, not to the water. Without it the constant k gives 32 %. The numbers were recomputed with the coordinator's program; the 59 rows match the paper's table.
- The published CPA set dries too much here as it does against the water activities above.
- **Doubt about the data:** the authors think CPA's error is probably moisture from the air in the samples. That cannot be the whole reason: the older water activities, put on the gas side with Peng-Robinson (no TEG + hydrocarbon k), lie within 13 % of these measurements and on the wet side of them. For the driest TEG (1 mass % water) it stays possible.
- TEG in the gas is not settled: these authors find CPA far too high (349 and 671 %, median 111 %), Jerinic 2008 the opposite (below). The values are under 1 ppm and scatter by more than a factor 10.

**Verdict for TEG, ruled:** Peng-Robinson is the better package for drying gas with TEG, by direct measurement. CPA ships with the published 2003 set and CR-1, k -0.211, labelled "below the standard", and its message points to Peng-Robinson for TEG drying. For final design use neither.
**First TEG job of D185:** the six sources (the five above and this gas), each left out in turn, for Peng-Robinson and for CPA (published set, own six-site set, 2003 set with two numbers), with TEG + gas constants for both. The verdict is written again from it. The own six-site scheme (two donors, four acceptors) is the "6D" of Breil et al., cited by Qvistgaard 2023 and not used there; its published set is not in hand.

**Glycol lost to the gas** (methane k fitted to the solubility in MEG of one paper, 0.091):

| | PR, k 0 | PR, D180's k | CPA |
|---|---|---|---|
| MEG in dry methane (Folas, 9 points) | 8.6 times | 4.9 times | 25 % too low |
| MEG over aqueous MEG (Folas 6; Kruger 10) | - | 5.4; 4.9 times | 21 %; 8 % off |
| Water in the same gas (Folas; Kruger) | - | 10; 12 % | 9; 20 % |
| Methane dissolved in MEG, two other papers | | 9 to 17 % | 21; 26 % |
| TEG in dry methane (12 points) | 56 % off, +38 % | - | 67 % off, **too low by 3** |

The last line has a cause: the 2003 set gives TEG's vapour pressure at 298 K one third too low. PR's error for MEG is 2 to 2.4 times from its vapour pressure (D180) and the rest from the mixture.

**Benzene and toluene in TEG** (k and a solvating beta):

| Fitted to | Judged on infinite dilution (two papers) | Judged on two liquids |
|---|---|---|
| two-liquid data (Folas 2006, 10.1021/je050485c) | benzene +27, +45 %; toluene +43, +60 % | toluene, second paper: 7 % in TEG, 20 % TEG in toluene |
| infinite dilution (one paper) | second paper: 14 %, 11 % | **no second liquid, or 2 to 12 times off: useless** |
| PR, any k (D180) | 59 to 92 % too low at k = 0 | no k fits both |

CPA is the first model here that holds both kinds of data at all, but 27 to 60 % is outside the limit (20 %). **Not for BTEX emissions**; the same refusal as D180, with a smaller stated error. A second benzene paper (10.1016/j.fluid.2015.08.022) disagrees by 38 to 78 %; D180 leaves it out as well.

### 3.7 What CPA cannot do

**CPA does not know the reaction of CO2 and H2S with amines.** The loading it finds for an amine solution would be far too low. A stream with an amine and CO2 or H2S together, in a phase with water, gets this text, and no loading is reported as valid: "Carbon dioxide / hydrogen sulfide react with {amine}. This package has no chemical reaction: the dissolved amount is far too low. Do not use it for amine absorption or regeneration."
Also outside: salts and brine, solids, acids with dimers in the gas.

### 3.8 Hydrates with methanol

Only the water activity was replaced; nothing in the hydrate code was touched or run. The published group biases of V051 (D132) are moved by dT = slope x change of ln a_w. The slopes (67 to 79 K) are estimates from dissociation enthalpies, so read the result to about 15 %.

| Group | D132, PR | with CPA's a_w | Limit 1.0 K |
|---|---|---|---|
| CH4 10 / 20 wt % | +0.80 / +3.24 | +0.31 / **+1.45** | pass / fail |
| C2H6 10 / 20 | +0.97 / +3.22 | +0.45 / **+1.33** | pass / fail |
| C3H8 5 / 10.4 | +0.70 / +1.15 | +0.54 / +0.51 | pass / pass |
| H2S 10 / 20 | +1.48 / +1.95 | **+1.01** / +0.28 | fail by 0.01 / pass |
| CO2 10 / 20 | +4.55 / +6.69 | **+4.05 / +4.87** | fail / fail: the base model without methanol is +3.94 |

CPA would remove more than half of the error at 20 wt % for methane and ethane, and it would not lift the refusal of methanol by itself. The hydrate code stays with the cubic packages; D135 to D139 are untouched. Hydrates with CPA are a separate later task.

## 4. GERG-2008

### 4.1 Transcription (Kunz and Wagner 2012, Appendix A, pp. 3071 to 3080, page images only)

| Table | Content | Values |
|---|---|---|
| A1 | ideal gas, 21 compounds | up to 11 per compound; for the test only |
| A2 to A4 | pure residual: exponents and coefficients | 304 coefficients by Table 1's counts. **CO2: Table 1 says 24 terms, Table A4 prints 22 (4 + 18)**: A4 rules; count every fluid against its footnote |
| A5 | rho_c, Tc, M | 63 |
| A6, A7 | F_ij of 15 pairs; departure functions: 7 binary specific, 1 generalised | 15; 62 terms |
| A8 | beta_v, gamma_v, beta_T, gamma_T of 210 pairs | 840 |

Method: rendered at 300 dpi, typed twice in separate passes, compared by script, then checked:
- 194 of the 210 pairs in CoolProp are Kunz's: compare to all digits. In a sample of 13 typed here, 11 of 11 such pairs agree, and one of the other two.
- **16 pairs in CoolProp are newer and differ** (15 of Gernert, 1 of Tkaczuk; nitrogen-water by 0.36). They have no second source there: a third reading, and the NIST point, which holds all 21 compounds.
- The order of a pair matters: beta_ji = 1 / beta_ij.

### 4.2 Equations and derivatives

Eq. 8 to 17: alpha = alpha0 + sum x_i alpha_i(delta, tau) + sum sum x_i x_j F_ij alpha_ij, with reducing functions rho_r(x), T_r(x). Derivatives by n_i through Tables B3 to B9, written into the engine's `Helmholtz` struct (F, F_T, F_V, F_n, second derivatives). The flash code then needs nothing new.

### 4.3 Density solver

The pressure of such equations swings wildly inside the two-phase region. Pure fluids of the same kind (CoolProp's), Tr 0.5 to 0.9: **three or more branches with dP/drho > 0 instead of two in 24 of the 26 states looked at**, with false pressures from -10^7 to +10^7 MPa. A scan that takes every stable root would find false phases.

1. Vapour: start at the ideal gas, go up in density; stop at the first dP/drho = 0. Liquid: start at 1.1 times an upper density (from COSTALD or 3.2 rho_r), go down; stop at the first dP/drho = 0. Nothing between those two limits is ever a root.
2. Newton in ln rho inside each limit; bisection when a step leaves it.
3. Both exist: the lower Gibbs energy wins; one: that one; none: an error, never a guess. **Ruling of 2026-12-25 (D184):** when neither branch reaches P, beside the critical region, the only root with rising P between them is used, if there is exactly one; a phase of a result may have it only if it passes the stability test.
4. The engine's PR gives the first K-values and the first liquid density.
5. Test: every root found lies outside the spinodals found by a fine scan, 10,000 random states of 20 mixtures.

### 4.4 Range (Section 4.3, pp. 3043 and 3044)

Normal: 90 to 450 K, up to 35 MPa: no message. Extended: 60 to 700 K, up to 70 MPa: warning. Outside: refused, naming the limit. Stated uncertainty of the gas density: normal range 0.1 % (250 to 450 K), extended range 0.2 to 0.5 %. In the normal range also sound speed below 0.1 % (270 to 450 K, up to 20 MPa), liquid density 0.1 to 0.5 %, bubble pressure 1 to 3 %.

### 4.5 Compounds

Ours in GERG: 21 of 55. The other 34 are **refused by name**: benzene, toluene, ethylbenzene, xylenes, cyclohexane, cyclopentane, methylcyclopentane, methylcyclohexane, neopentane, ethylene, propylene, butenes, butadiene, C11 and above, methanol, ethanol, glycols, amines, sulfolane, ammonia, SO2, COS, CS2, N2O, R134a; and every hypothetical. The compound list decides, also at zero flow.
Text: "GERG-2008 has no equation for {names}. Use Peng-Robinson, or lump C11 and heavier into n-decane yourself: the engine does not do it silently." Water is a secondary component without departure functions: warning when an aqueous phase forms.

### 4.6 Test values

- NIST, AGA 8 Part 2 (public repository usnistgov/AGA8; only its test file was opened, for the numbers): 21 compounds, 400 K, 50 MPa: density 12.79828626082062 mol/L, Z 1.174690666383717, Cp 58.45522051000366, w 714.4248840596024 and 11 more. Limit 1e-9 relative.
- CoolProp: density 12.798481, Cp 58.4129, w 714.523 there: agreement to 1e-4 in density at most.
- Transport: all present methods work with it; they take its density.

## 5. Lee-Kesler-Plöcker

### 5.1 Equations

Lee and Kesler 1975, Eq. 2 to 16; Plöcker et al. 1978, Eq. 9 to 14 and A1 to A13. Mixing: v_cM = sum sum x x v_cjk; T_cM = v_cM^-0.25 sum sum x x v_cjk^0.25 T_cjk; T_cjk = sqrt(Tc_j Tc_k) K_jk; omega linear; p_cM = (0.2905 - 0.085 omega_M) R T_cM / v_cM.

In a form without the "k not equal i, j" sums, tested against numerical derivatives:

ln phi_i = ln phi_M + (dh/RT)(dTc_i/T_cM) - (Z - 1)(dpc_i/p_cM) + (dln phi/domega)(omega_i - omega_M)

with dh the residual enthalpy, and dTc_i, dpc_i the derivatives of T_cM, p_cM by x_i less their mole-weighted mean.

### 5.2 Checks

| Test | Result | Limit |
|---|---|---|
| Lee and Kesler's Tables 5, 6, 7: 240 values | 238 to one unit of the last digit, once both fluids are on the same side (5.3). The other two are the critical point itself, Tr = Pr = 1: Z 0.2918 against 0.2901, enthalpy 2.574 against 2.584. There dP/dV is 1e-4, and the printed Z gives Pr = 1.000000 | L1: met but for that point |
| ln phi_i against numerical derivative | 4.9e-9 | 1e-7, met |
| h, s, Cp against numerical derivatives | 4e-9 | - |

**A misprint:** d1 x 10^4 of the simple fluid is 0.155488 in Lee and Kesler and **0.155428** in Plöcker (Table A-I). With Plöcker's value 15 more table entries are off by more than half a unit of the last digit, and Z at the critical point is 0.2820. Lee and Kesler's value is right.

**v_c:** taken as (0.2905 - 0.085 omega) R Tc / pc. With measured v_c a pure compound would not get back its own pc (-1.1 to +1.1 % for the gases). On natural gas the two give the same quality.

### 5.3 The two fluids and their roots

A property is Z0 + (omega / 0.3978)(Zr - Z0), with both fluids at the same Tr, Pr. **Each has its own volume, and both must be on the same side.** Choosing the best root of each alone mixes a vapour with a liquid: at Tr 0.7, Pr 0.05 that gives Z1 = -2.37 where the table has -0.0507.

- Solve both fluids for vapour, then both for liquid; build ln phi of each side; the lower Gibbs energy wins.
- The vapour or liquid root of the reference fluid can be missing though the simple fluid has one. On the saturation line this starts at Tr 0.97 for omega 0, 0.98 for 0.1, 0.99 for 0.2. This is the known failure near the critical point (Plöcker: T / Tc above 0.96 needs special care). There: warning, and the envelope stops with a message instead of a point.
- No A(T, V, n) exists, so no Heidemann-Khalil critical point (2.6).

### 5.4 Quality

Vapour pressure / liquid density error, Tr 0.5 to 0.95, against reference equations:

| | LK | PR |
|---|---|---|
| Methane | 1.70 / 0.62 % | 0.75 / 9.01 % |
| Propane | 1.26 / 0.76 | 0.90 / 5.33 |
| n-Octane | 0.98 / 1.53 | 1.71 / 4.74 |
| n-Decane | 1.95 / 0.82 | 2.75 / 7.25 |
| n-Dodecane | 3.45 / 1.19 | 4.49 / 9.03 |
| CO2 | 1.38 / 0.74 | 0.54 / 3.48 |
| H2S | 1.00 / 0.92 | 0.62 / 6.83 |
| Water | 3.48 / **18.0** | 3.05 / 19.1 |
| Methanol | 6.47 / 6.82 | 6.41 / 15.9 |

(PR without COSTALD, which the engine uses for liquids.) Heat of vaporisation: 0.5 to 1.9 % for all but water (3.2) and methanol (7.7).
Natural gas (5 compounds, 270 to 420 K, 2 to 30 MPa, 16 states): Z 0.20 % off the reference, worst 0.73 %; PR 1.90 %, worst 3.81 %. Mixture bubble points were **not** checked against measured data here; that is part of task D188 (V206).

### 5.5 Range and pairs

- Tr 0.3 to 4, Pr 0 to 10 (Lee and Kesler, p. 511), on the pseudo-critical values: outside refused. omega above 0.6: warning.
- Refused: water, alcohols, glycols, amines, sulfolane, ammonia. Plöcker prints three K_ij with water and says good results there are "fortuitous".
- Table I (about 150 pairs) as printed. Missing hydrocarbon pairs: Figure 10's curve against Tc_i v_i / (Tc_j v_j), digitised, labelled "from Figure 10"; not K = 1 silently. Hydrogen and helium need the effective constants of Gunn 1966 .

## 6. Speed

Prototype kernel in Rust, one desktop computer, one evaluation of ln phi:

| Compounds, associating | First solve (whole volume range) | Volume known from the last step |
|---|---|---|
| 3, 0 (SRK in the same kernel) | 1.4 us | 0.17 us |
| 3, 1 | 11.7 | 0.79 |
| 3, 2 | 14.4 | 0.87 |
| 10, 0 | 2.7 | 0.46 |
| 10, 1 | 13.4 | 0.89 |
| 10, 3 | 22.8 | 1.37 |

(No derivatives. The kernel's SRK also searches its volume numerically, so the first column flatters CPA: the engine solves the cubic directly.)

| Package | A PT flash against PR | Basis |
|---|---|---|
| CPA, no associating compound present | the same | association skipped |
| CPA with water | 4 to 12 times | **estimate**. No volume is kept between calls (same bits), so each evaluation starts cold: 12.6 us measured for both roots, 4 compounds, with numerical slopes; about half with analytic ones, against 0.5 to 1.7 us for PR with 5 to 12 compounds (another computer) |
| LKP | 3 to 8 times | **estimate**: two volume solves with exponentials |
| GERG | 20 to 60 times | **estimate**, not measured. CoolProp needs 175 us for one state of 21 compounds with all its derivatives |

Limits for the build: CPA at most 8, LKP 10, GERG 80 times PR on the same feed; above that the coordinator decides. **CPA's limit of 8 may be missed for small mixtures**; it stays as set. A PT flash of 12 compounds takes well below a millisecond with PR, so CPA and LKP are no problem in a flowsheet. GERG in a recycle may be slow; warm starts of temperature and K-values (`M6-DESIGN.md`, 12.3) help, a stored density is not available.

## 7. Tasks

| Task | Step | Content | Needs | Merges | Cases |
|---|---|---|---|---|---|
| **D182** | K1 | CPA as a pure model: F and all derivatives, site fractions, roots, stability of glycol mixtures; `thermo/src/cpa/` | the approval | any time if the hash does not move | tests of the crate: the papers' tables, exact SRK, Gibbs-Duhem 1e-10, derivatives 1e-8 |
| **D183** | K2 | Lee-Kesler-Plöcker as a pure model; `thermo/src/lkp/` | the approval | the same | tests: the tables of 1975 |
| **D184** | K3 | GERG-2008: transcription, model, density solver; `thermo/src/gerg/` | the approval | the same | tests: NIST point, pure fluids |
| **D185** | D | CPA data. First the hydrocarbon constants of 3.4; first for TEG: the six-source test of 3.6; then sets with sources, k_ij and beta by D130's rules; MEA, DEA, MDEA of Avlund; sulfolane | D182, D180 | hashed cases not while M6-1B is open | V096 pure compounds, V097 pairs with water, V098 glycols |
| **D186** | P1, P2 | The trait, its use in the flashes and in `fluid/eos.rs`; no number changes | M6-1B merged; may be built beside M6-2 | **after M6-2**, which may still change `Fluid`; agreed with the milestone 6 coordinator | V095 |
| **D187** | P3a | CPA in the engine: three phases, water content, warnings, refusals, its name | D185, D186 | one by one | V099 water content and dew points; **V200 dehydration: the separator port of a glycol-rich liquid, beside a gas and beside an oil**; V201 glycol lost to the gas |
| **D188** | P3b | Lee-Kesler-Plöcker in the engine: refusals, envelope without a critical point, its name | D183, D186 | one by one | V205 tables of 1975, V206 measured bubble points and densities |
| **D189** | P3c | GERG-2008 in the engine: envelope, ranges, refusals, its name; **the measured time of bubble and dew points, for the owner** | D184, D186 | one by one | V210 NIST point, V211 measured densities, V212 dew points |

- Until M6-1B is merged no task edits `api/src/lib.rs`, `api/src/steam.rs`, `crates/unitops`, `crates/solver` or `flash/src/{ph,stream,tv}.rs`. From the start of M6-1B to its merge nothing merges that moves the hash.
- **A package's name enters the contract only with the package** (D187 to D189): "CPA", "Lee-Kesler-Plöcker", "GERG-2008". The app's "Peng-Robinson / Lee-Kesler (PR/LK)" is another method (phase equilibrium by PR, enthalpy by Lee-Kesler) and never becomes a name of Lee-Kesler-Plöcker.
- Cases V095 to V099 and V200 to V219 belong to these tasks. V215: the limiting cases, for all packages.

**Limiting cases every package must pass (V215):** ideal gas at 1 Pa: h, s, Cp equal between packages to 1e-9; one compound as a mixture of two halves; a trace of 1e-12; ln phi against numerical derivatives; the order of the compounds changes nothing beyond 1e-12; equal fugacity after every flash 1e-9; PT to PH, PS and back 1e-8 K.

**Limits for new cases:** GERG gas density 0.2 % on measured natural gas (normal range), liquid 0.5 %. LKP: bubble pressure average 5 %, Z 1 %, on papers not used by Plöcker.

## 8. Failed tests

| Test | Result | Limit |
|---|---|---|
| **Water in gas over TEG, published CPA sets** (Qvistgaard 2023, Tables 8 and 9) | 41 to 50 %, 55 to 59 % | 10 % |
| Water in gas over TEG, Peng-Robinson | 13 to 18 % when not fitted to it | 10 % |
| **TEG + water, beat PR on four of five left-out sources** | 2 (own set), 3 (2003 set) | 4 |
| TEG, published k: infinite dilution; dried gas | 32 and 41 %; 23 to 25 %, 3.5 to 3.9 K | 10 %; 10 %, 2 K |
| TEG, own set A: infinite dilution; dried gas | 37 and 46 %; 24 to 26 % | 10 %; 10 % |
| TEG, own set B: boiling T | 1.20 and 2.65 K | 1.0 K |
| TEG, Derawi set with own k -0.1611: a_w, boiling T | 13.6 and 10.9 %, 2.7 and 3.6 K | 10 %, 1.0 K |
| TEG, two parameters: boiling T | 1.72 and 3.31 K | 1.0 K |
| Boiling T of TEG with less than 30 mol % water (Aniya) | 16 to 35 K, every model; PR 27 K | 1.0; the paper contradicts others (D180) |
| TEG in dry methane | 67 % | 30 % |
| Benzene, toluene in TEG at infinite dilution | 27 to 60 % | 20 % |
| Methane dissolved in MEG | 21 and 26 % | 15 % |
| Water in methane over MEG (Kruger) | 20 % | 10 % |
| DEG, TEG sets of 2003: density; TEG below 1 kPa | 4.2, 4.6 %; 37 % | 3 %; 10 % |
| MEA + water, boiling T | 1.43 K | 1.0 K |
| Water in CO2 | 13.4 % | 10 % |
| Water in cyclohexane, m-xylene, decane | 43, 35, 17 % | 20, 11, 5 % |
| Hexane, heptane, octane in water | 33 % to a factor 3 | 40 % |
| MEG and PG with the CR-1 rule | a_w 0.049, 0.051 | 0.02 |
| Methanol with the CR-1 rule and its published k -0.094 | 1.71 K, y 0.024 | 1.0, 0.02 |
| PG set of 2003 against the paper's own vapour pressure error | 1.9 against 4.8 % printed | 0.5 points |
| V051 with CPA's a_w: CH4, C2H6 at 20 wt %; H2S at 10; CO2 | +1.45, +1.33; +1.01; +4.0 to +4.9 K | 1.0 K |

Not done: own CPA sets on the gas of Qvistgaard 2023; MEA, DEA, MDEA with Avlund's sets; sulfolane; GERG coded; LKP bubble points against measured data; ternary methanol systems.

## 9. Where each number comes from

| Constant | Source | Kind |
|---|---|---|
| Form of the equation, simplified g | Kontogeorgis et al. 1999, Eq. 2 and 3 | published, read |
| Water, methanol: 5 constants each | Kontogeorgis et al. 1999, Table 1 | published, read |
| MEG, DEG, TEG, PG: 5 constants each | Derawi et al. 2003, *Fluid Phase Equilib.* 209, 163, Table 5 | published, read |
| Methanol + water: Elliott, -0.09 | Kontogeorgis et al. 2006, Part 2, Table 2 (298 to 523 K) | published, read |
| TEG + water: CR-1, -0.211 | Derawi et al. 2003, *Ind. Eng. Chem. Res.* 42, 1470, Table 3 (fitted at 297.6 K) | published, read |
| MEG + water: Elliott, -0.1155 | **own fit** | agrees with Derawi 2003, Table 4: -0.115 |
| DEG + water: CR-1, -0.1153 | **own fit** | agrees with Derawi 2003, Table 3: -0.115 |
| PG + water: Elliott, -0.1483 | **own fit** | **not confirmed**: in none of the papers |
| Ethanol: 5 constants, and k -0.0983 with water | **own fit** | better out of sample than the published set (Part 1, Table 4) with -0.11 (Part 2, Table 2) |
| MEA: 5 constants, and k with water | **own fit** | to be scored against Avlund 2008, Tables 2, 4, 5 (read) |
| DEA, MDEA: 5 constants, and k with water | Avlund et al. 2008, *Ind. Eng. Chem. Res.* 47, 7441, Tables 2, 4, 5 | published, read; not scored yet |
| All other k and every solvation beta | **own fit** | to be scored against Qvistgaard 2023, Table 2: k of water and of TEG with CO2, methane, ethane, propane, butanes, n-pentane, n-hexane; the solvation of CO2 (read). H2S and CO2 also against Tsivintzelis 2010, 2011 |
| Hydrocarbons, gases | the engine's Tc, pc, omega in SRK | alternative in Part 1, Table A2 (3.4) |
| Solvation: energy half of the partner's | Raghunanan 2024, Eq. A-63, after Kontogeorgis and Folas 2010 | second-hand |
| Sulfolane | **nothing** | - |

Equations and tables were read from page images: Kontogeorgis et al. 1996 (*Ind. Eng. Chem. Res.* 35, 4310; the original CPA with another g, not used), Kontogeorgis et al. 1999 (*Fluid Phase Equilib.* 158-160, 201), Derawi et al. 2003 (both papers), Kontogeorgis et al. 2006 (*Ind. Eng. Chem. Res.* 45, 4855 and 4869), Avlund et al. 2008, Qvistgaard et al. 2023 (*Fluid Phase Equilib.* 565, 113660, CC BY; its Table 1 prints the names of three TEG schemes in the wrong rows, so only its 4C set is usable as printed), Lee and Kesler 1975 (*AIChE J.* 21, 510), Plöcker, Knapp and Prausnitz 1978 (*Ind. Eng. Chem. Process Des. Dev.* 17, 324),
Kunz and Wagner 2012 (*J. Chem. Eng. Data* 57, 3032), Liu 2020 (PhD thesis, DTU; parts) and Raghunanan 2024 (MSc thesis, University of KwaZulu-Natal, Appendix B). Lee and Kesler's Tables 8 to 14 were not read. Not read: Michelsen and Hendriks 2001 (*Fluid Phase Equilib.* 180, 165), whose method for the derivatives (3.1) was derived and tested here. NIST's GERG test values: public repository `usnistgov/AGA8`, its test file only.

## 10. Papers wanted

None of them blocks a task.

| Paper | DOI | For | Access |
|---|---|---|---|
| Trancoso et al. 2024, TEG systems (*J. Chem. Eng. Data* 69, 3544) | 10.1021/acs.jced.4c00141 | more measured gas over TEG, with methane and ethane | paid |
| Tsivintzelis et al. 2010, 2011 | 10.1002/aic.12207, 10.1016/j.fluid.2011.02.006 | solvation of H2S and CO2 | paid |

DOIs were checked at Crossref. "Paid" is expected from the publishers, not tested one by one.
