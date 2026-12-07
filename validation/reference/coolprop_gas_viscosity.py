#!/usr/bin/env python3
"""V055 reference values (task M5-1, D143 Q10): viscosity and molar density of seven pure gases from CoolProp 8.0.0
(MIT; version pinned and checked), on the grid 250 to 500 K by 25 K x 0.1, 0.5, 1, 2, 5, 10, 20, 30 MPa, gas side
only below Tc (P < 0.95 Psat). The viscosity correlation of each fluid is named per row (CoolProp's BibTeX key).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root: python3 -I validation/reference/coolprop_gas_viscosity.py
Writes validation/reference/coolprop-8.0.0-gas-viscosity.csv.
"""
import csv
import os

import CoolProp
import CoolProp.CoolProp as CP

assert CoolProp.__version__ == "8.0.0", CoolProp.__version__
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-gas-viscosity.csv")
FLUIDS = [("methane", "Methane"), ("ethane", "Ethane"), ("propane", "Propane"), ("n-butane", "n-Butane"),
          ("nitrogen", "Nitrogen"), ("carbon-dioxide", "CarbonDioxide"), ("hydrogen-sulfide", "HydrogenSulfide")]
TS = [250.0 + 25 * i for i in range(11)]
PS = [0.1e6, 0.5e6, 1e6, 2e6, 5e6, 10e6, 20e6, 30e6]


def main():
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["compound", "t_K", "p_Pa", "rho_mol_per_m3", "eta_Pa_s", "viscosity_reference"])
        for key, cp in FLUIDS:
            tc = CP.PropsSI("Tcrit", cp)
            ref = CP.get_fluid_param_string(cp, "BibTeX-VISCOSITY")
            for t in TS:
                psat = CP.PropsSI("P", "T", t, "Q", 1, cp) if t < tc else None
                for p in PS:
                    if psat is not None and p >= 0.95 * psat:
                        continue
                    d = CP.PropsSI("Dmolar", "T", t, "P", p, cp)
                    v = CP.PropsSI("V", "T", t, "P", p, cp)
                    w.writerow([key, repr(t), repr(p), "%.10g" % d, "%.10g" % v, ref])


if __name__ == "__main__":
    main()
