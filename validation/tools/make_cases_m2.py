#!/usr/bin/env python3
"""Write the milestone-2 case files validation/cases/m2/*.json (task M2-1: Z of the cubic).

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Run from the repository root:  python3 -I validation/tools/make_cases_m2.py

Every number is copied from docs/VALIDATION.md (section 2 constants; V008 to V018). Task M2-2 adds ln phi and the
residual properties to the same cases (target thermo.phase_props).
"""
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m2")

# VALIDATION section 2: Tc K, Pc Pa, omega, M kg/kmol.
K = {
    "Methane": (190.564, 4599200, 0.01142, 16.0428),
    "Ethane": (305.322, 4872200, 0.0995, 30.069),
    "Propane": (369.89, 4251200, 0.1521, 44.0956),
    "n-Butane": (425.125, 3796000, 0.201, 58.1222),
    "Carbon dioxide": (304.1282, 7377300, 0.22394, 44.0098),
    "Nitrogen": (126.192, 3395800, 0.0372, 28.0134),
}
SCRIPT = "validation/reference/cubic_reference.py"
REFEOS = {
    "Methane": "Setzmann and Wagner (1991), reference EOS via CoolProp 8.0.0",
    "Ethane": "Buecker and Wagner (2006), reference EOS via CoolProp 8.0.0",
    "Propane": "Lemmon, McLinden and Wagner (2009), reference EOS via CoolProp 8.0.0",
    "Carbon dioxide": "Span and Wagner (1996), reference EOS via CoolProp 8.0.0",
    "Nitrogen": "Span et al. (2000), reference EOS via CoolProp 8.0.0",
}


def comp(name):
    tc, pc, w, m = K[name]
    return {"name": name, "tc": tc, "pc": float(pc), "omega": w, "molarMass": m}


def exact(z, family):
    return {"path": "z", "expected": z, "tol": {"rel": 1e-8}, "tier": "exact", "blocking": True,
            "source": f"{SCRIPT} ({family})", "tolReason": "same model, two independent implementations agree to 1e-12"}


def accuracy(z, source, tol, reason):
    return {"path": "z", "expected": z, "tol": {"rel": tol}, "tier": "accuracy", "blocking": True,
            "source": source, "tolReason": reason}


def case(fname, vid, part, title, eos, names, x, t, p, checks, kij=()):
    c = {"id": vid}
    if part:
        c["part"] = part
    c.update({"title": title, "milestone": 2, "target": "thermo.cubic",
              "input": {"model": {"eos": eos, "kij": [list(k) for k in kij]}, "components": [comp(n) for n in names],
                        "composition": x, "state": {"t": t, "p": p}},
              "checks": checks})
    with open(os.path.join(OUT, fname), "w", encoding="utf-8") as fh:
        json.dump(c, fh, indent=2)
        fh.write("\n")


# (id, slug, fluid, T, P, PR Z, reference Z, PR tolerance, reason, SRK Z, SRK tolerance)
PURE = [
    ("V008", "methane-300k-5mpa", "Methane", 300.0, 5e6, 0.9018278227, 0.919550, 0.025,
     "PR without volume shift over-predicts gas density by about 2 % here (V009: -1.93 %)", 0.9239109106, 0.01),
    ("V010", "methane-200k-5mpa", "Methane", 200.0, 5e6, 0.5234362129, 0.549626, 0.055,
     "near-critical region (PR -4.77 %)", 0.5534696886, 0.015),
    ("V011", "methane-250k-10mpa", "Methane", 250.0, 10e6, 0.6693885210, 0.686495, 0.03, "PR -2.49 %",
     0.7089217426, 0.04),
    ("V012", "ethane-300k-3mpa", "Ethane", 300.0, 3e6, 0.7065514929, 0.725896, 0.032, "PR -2.66 %",
     0.7282920404, 0.01),
    ("V013", "propane-350k-1mpa", "Propane", 350.0, 1e6, 0.8883133697, 0.896979, 0.015, "PR -0.97 %",
     0.8975829763, 0.005),
    ("V014", "co2-320k-10mpa", "Carbon dioxide", 320.0, 10e6, 0.3905871799, 0.368991, 0.07,
     "limit of a cubic near the critical point (PR +5.85 %)", 0.4168593252, 0.14),
    ("V015", "nitrogen-150k-5mpa", "Nitrogen", 150.0, 5e6, 0.6391034741, 0.664917, 0.045, "PR -3.88 %",
     0.6729442306, 0.02),
]


def main():
    os.makedirs(OUT, exist_ok=True)
    for old in os.listdir(OUT):
        if old.endswith(".json"):
            os.remove(os.path.join(OUT, old))
    for vid, slug, fluid, t, p, zpr, zref, tpr, why, zsrk, tsrk in PURE:
        state = f"{fluid}, {t:g} K, {p / 1e6:g} MPa"
        acc = accuracy(zref, REFEOS[fluid], tpr, why)
        if vid == "V008":
            # V009 is the real-fluid comparison of V008's state, a case of its own; for the others it is part of
            # the case.
            case(f"{vid}-{slug}.json", vid, None, f"PR, {state}: Z", "PR", [fluid], [1.0], t, p, [exact(zpr, "PR")])
            case("V009-methane-300k-5mpa-real-fluid.json", "V009", None, f"PR, {state}, against the real fluid: Z",
                 "PR", [fluid], [1.0], t, p, [acc])
        else:
            case(f"{vid}-{slug}.json", vid, None, f"PR, {state}: Z", "PR", [fluid], [1.0], t, p, [exact(zpr, "PR"), acc])
        case(f"V016-{slug}.json", "V016", fluid.lower() + f" {t:g} K", f"SRK, {state}: Z", "SRK", [fluid], [1.0], t, p,
             [exact(zsrk, "SRK"), accuracy(zref, REFEOS[fluid], tsrk, "SRK against the same reference (V016)")])
    case("V017-methane-butane.json", "V017", None, "PR, methane / n-butane 0.5 / 0.5, k_ij 0.0133, 400 K, 6.895 MPa: Z",
         "PR", ["Methane", "n-Butane"], [0.5, 0.5], 400.0, 6.895e6, [exact(0.6872593566, "PR")], kij=[(0, 1, 0.0133)])
    lean = ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"]
    x = [0.01, 0.02, 0.88, 0.06, 0.03]
    gerg = "GERG-2008 (Kunz and Wagner 2012) via CoolProp 8.0.0"
    for eos, z, tol, why in (("PR", 0.8565191337, 0.032, "PR density +2.6 %"), ("SRK", 0.8857013916, 0.015, "SRK density -0.78 %")):
        case(f"V018-lean-gas-{eos.lower()}.json", "V018", eos, f"{eos}, lean natural gas, 313.15 K, 7.0 MPa: Z", eos, lean, x,
             313.15, 7.0e6, [exact(z, eos), accuracy(0.878833, gerg, tol, why)])
    print(f"case files written to {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
