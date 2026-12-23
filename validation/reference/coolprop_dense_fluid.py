#!/usr/bin/env python3
"""V077 reference values (D171): viscosity and thermal conductivity of dense carbon dioxide and ethane on both sides of the
critical temperature from CoolProp 8.0.0 (MIT; version pinned and checked), at about 1.5 and 3 times the critical pressure.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root: python3 -I validation/reference/coolprop_dense_fluid.py
Writes validation/reference/coolprop-8.0.0-dense-fluid.csv.
"""
import csv
import os

import CoolProp
import CoolProp.CoolProp as CP

assert CoolProp.__version__ == "8.0.0", CoolProp.__version__
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-dense-fluid.csv")
FLUIDS = [("carbon-dioxide", "CarbonDioxide", [11e6, 22e6]), ("ethane", "Ethane", [7.3e6, 14.6e6])]
TS = [280.0, 292.0, 301.0, 307.0, 320.0, 350.0]

with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["compound", "t_K", "p_Pa", "eta_Pa_s", "lambda_W_mK"])
    for key, name, ps in FLUIDS:
        for p in ps:
            for t in TS:
                w.writerow([key, t, p] + [f"{CP.PropsSI(q, 'T', t, 'P', p, name):.10g}" for q in ("V", "L")])
