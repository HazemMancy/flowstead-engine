#!/usr/bin/env python3
"""V059 reference values (task M5-3, D146 Q7): thermal conductivity, its critical-enhancement part and the molar
density of pure fluids from CoolProp 8.0.0 (MIT; version pinned and checked).

Gases: V055's seven gases and grid (250 to 500 K by 25 K x 0.1, 0.5, 1, 2, 5, 10, 20, 30 MPa; gas side only below Tc,
P < 0.95 Psat), plus carbon dioxide at 300.65 K (Chung et al. 1988 Table V's only CO2 temperature; D146 Q7) at 0.6, 1,
2, 3, 4, 5 MPa. Liquids: V057's four liquids and grid (280, 300, 340, 380, 400 K; saturated liquid, 10 and 50 MPa).

`lambda_critical` is CoolProp's critical-enhancement part (AbstractState.conductivity_contributions); `separated` is 0
where CoolProp's model does not split the conductivity into parts (its dilute and residual parts both 0: methane), and
the critical part is then unknown. Hydrogen sulfide has no conductivity model in CoolProp 8.0.0: its rows carry the density
only (the engine refuses it, no dipole moment). The conductivity correlation of each fluid is named per row (CoolProp's BibTeX key).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root: python3 -I validation/reference/coolprop_conductivity.py
Writes validation/reference/coolprop-8.0.0-conductivity.csv.
"""
import csv
import os

import CoolProp
import CoolProp.CoolProp as CP

assert CoolProp.__version__ == "8.0.0", CoolProp.__version__
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-conductivity.csv")
GASES = [("methane", "Methane"), ("ethane", "Ethane"), ("propane", "Propane"), ("n-butane", "n-Butane"),
         ("nitrogen", "Nitrogen"), ("carbon-dioxide", "CarbonDioxide"), ("hydrogen-sulfide", "HydrogenSulfide")]
LIQUIDS = [("n-hexane", "n-Hexane"), ("n-heptane", "n-Heptane"), ("n-decane", "n-Decane"), ("toluene", "Toluene")]
GAS_TS = [250.0 + 25 * i for i in range(11)]
GAS_PS = [0.1e6, 0.5e6, 1e6, 2e6, 5e6, 10e6, 20e6, 30e6]
CO2_EXTRA = (300.65, [0.6e6, 1e6, 2e6, 3e6, 4e6, 5e6])
LIQ_TS = [280.0, 300.0, 340.0, 380.0, 400.0]
LIQ_PS = [10e6, 50e6]


def row(w, key, phase, state, a, ref, p):
    if not ref:
        # No conductivity model in CoolProp (hydrogen sulfide): the density only; the engine refuses H2S (D143 Q3).
        w.writerow([key, phase, state, repr(a.T()), repr(p), "%.10g" % a.rhomolar(), "", "", 0, ""])
        return
    c = a.conductivity_contributions()
    sep = 0 if c["dilute"] == 0.0 and c["residual"] == 0.0 else 1
    w.writerow([key, phase, state, repr(a.T()), repr(p), "%.10g" % a.rhomolar(), "%.10g" % a.conductivity(),
                "%.10g" % c["critical"] if sep else "", sep, ref])


def main():
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["compound", "phase", "state", "t_K", "p_Pa", "rho_mol_per_m3", "lambda_W_per_m_K",
                    "lambda_critical", "separated", "conductivity_reference"])
        for key, cp in GASES:
            a = CP.AbstractState("HEOS", cp)
            tc = a.T_critical()
            ref = "" if key == "hydrogen-sulfide" else CP.get_fluid_param_string(cp, "BibTeX-CONDUCTIVITY")
            grid = [(t, GAS_PS) for t in GAS_TS]
            if key == "carbon-dioxide":
                grid.insert(2, CO2_EXTRA)
            for t, ps in grid:
                psat = CP.PropsSI("P", "T", t, "Q", 1, cp) if t < tc else None
                for p in ps:
                    if psat is not None and p >= 0.95 * psat:
                        continue
                    a.update(CP.PT_INPUTS, p, t)
                    row(w, key, "vapour", "gas", a, ref, p)
        for key, cp in LIQUIDS:
            a = CP.AbstractState("HEOS", cp)
            ref = CP.get_fluid_param_string(cp, "BibTeX-CONDUCTIVITY")
            for t in LIQ_TS:
                a.update(CP.QT_INPUTS, 0.0, t)
                row(w, key, "liquid", "saturated", a, ref, a.p())
                for p in LIQ_PS:
                    a.update(CP.PT_INPUTS, p, t)
                    row(w, key, "liquid", "compressed", a, ref, p)


if __name__ == "__main__":
    main()
