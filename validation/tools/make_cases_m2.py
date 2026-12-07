#!/usr/bin/env python3
"""Write the milestone-2 case files validation/cases/m2/*.json (tasks M2-1 and M2-2).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/tools/make_cases_m2.py

Every number is copied from docs/VALIDATION.md (section 2 constants; V008 to V018), except the ideal-gas Cp
`cp0` of each state, which VALIDATION prints to 7 digits: the cases carry the full value of the same reference
equation (CoolProp 8.0.0 Cp0molar, 2026-11-13; D45), so derived values can be checked at 1e-7.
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
GERG = "GERG-2008 (Kunz and Wagner 2012) via CoolProp 8.0.0"
# Ideal-gas Cp of the reference equation at the case temperature, J/(mol K) (VALIDATION prints 7 digits).
CP0 = {("Methane", 300.0): 35.77751627968782, ("Methane", 200.0): 33.51304184538255,
       ("Methane", 250.0): 34.26748602598714, ("Ethane", 300.0): 52.69762366969565,
       ("Propane", 350.0): 83.66105482191533, ("Carbon dioxide", 320.0): 38.12115919646856}


def comp(name):
    tc, pc, w, m = K[name]
    return {"name": name, "tc": tc, "pc": float(pc), "omega": w, "molarMass": m}


def chk(path, value, tier, source, reason, rel):
    return {"path": path, "expected": value, "tol": {"rel": rel}, "tier": tier, "blocking": True, "source": source,
            "tolReason": reason}


def exact(path, value, family, rel=1e-8, reason="same model, two independent implementations agree to 1e-12"):
    return chk(path, value, "exact", f"{SCRIPT} ({family})", reason, rel)


def derived_exact(path, value, family, digits):
    return exact(path, value, family, rel=10.0 ** (1 - digits),
                 reason=f"derived value printed to {digits} digits in VALIDATION")


def case(fname, vid, part, title, eos, names, x, t, p, checks, kij=(), cp0=None):
    c = {"id": vid}
    if part:
        c["part"] = part
    inp = {"model": {"eos": eos, "kij": [list(k) for k in kij]}, "components": [comp(n) for n in names],
           "composition": x, "state": {"t": t, "p": p}}
    if cp0 is not None:
        inp["cp0"] = cp0
    c.update({"title": title, "milestone": 2, "target": "thermo.phase_props", "input": inp, "checks": checks})
    with open(os.path.join(OUT, fname), "w", encoding="utf-8") as fh:
        json.dump(c, fh, indent=2)
        fh.write("\n")


# PR exact: Z, ln phi, H^r, S^r, Cp^r, Cv^r (V008, V010 to V015).
PR = {
    "V008": ("methane-300k-5mpa", "Methane", 300.0, 5e6,
             [0.9018278227, -0.1038378299, -902.357957, -2.14450410, 5.66931949, 0.59911316]),
    "V010": ("methane-200k-5mpa", "Methane", 200.0, 5e6,
             [0.5234362129, -0.4037938020, -2526.344397, -9.27439351, 75.19871352, 1.75858913]),
    "V011": ("methane-250k-10mpa", "Methane", 250.0, 10e6,
             [0.6693885210, -0.3702189821, -2697.194890, -7.71060767, 29.56015597, 1.91512043]),
    "V012": ("ethane-300k-3mpa", "Ethane", 300.0, 3e6,
             [0.7065514929, -0.2653309822, -2211.877688, -5.16684110, 21.85644224, 1.27874434]),
    "V013": ("propane-350k-1mpa", "Propane", 350.0, 1e6,
             [0.8883133697, -0.1080198446, -952.722890, -1.82393844, 5.04778994, 0.51745837]),
    "V014": ("co2-320k-10mpa", "Carbon dioxide", 320.0, 10e6,
             [0.3905871799, -0.5044664208, -6854.805249, -17.22689921, 227.64985409, 6.03565951]),
    "V015": ("nitrogen-150k-5mpa", "Nitrogen", 150.0, 5e6,
             [0.6391034741, -0.3551261844, -1574.784039, -7.54587688, 34.88079923, 1.83576795]),
}
# PR derived values printed in VALIDATION (path, value, digits), and real-fluid checks (path, reference, tol, reason).
PR_DERIVED = {
    "V008": [("cp", 41.446836, 8), ("cv", 28.062167, 8), ("speed_of_sound", 434.96817, 8),
             ("joule_thomson", 4.31824053e-6, 9), ("density", 35.659160, 8)],
    "V010": [("cp", 108.7118, 7), ("speed_of_sound", 298.7886, 7)],
    "V011": [("cp", 63.8276, 6), ("speed_of_sound", 395.4646, 7)],
    "V012": [("speed_of_sound", 249.6789, 7)],
    "V013": [("joule_thomson", 1.18022638e-5, 9)],
    "V014": [("cp", 265.7710, 7), ("speed_of_sound", 260.9717, 7)],
}
ACC = {
    "V009": [("z", 0.919550, 0.025, "PR without volume shift over-predicts gas density by about 2 % here"),
             ("density", 34.97171, 0.025, "as Z"), ("cp", 41.23421, 0.01, "PR +0.52 %"),
             ("cv", 28.26156, 0.015, "PR -0.71 %"), ("speed_of_sound", 439.2547, 0.015, "PR -0.98 %"),
             ("joule_thomson", 3.942829e-6, 0.11, "a derivative property; known weakness of two-parameter cubics (PR +9.5 %)")],
    "V010": [("z", 0.549626, 0.055, "near-critical region (PR -4.77 %)"), ("cp", 116.67265, 0.08, "PR -6.8 %"),
             ("speed_of_sound", 291.2934, 0.035, "PR +2.6 %")],
    "V011": [("z", 0.686495, 0.03, "PR -2.49 %"), ("cp", 66.87411, 0.055, "PR -4.6 %"),
             ("speed_of_sound", 392.2183, 0.015, "PR +0.83 %")],
    "V012": [("z", 0.725896, 0.032, "PR -2.66 %"), ("speed_of_sound", 254.1104, 0.025, "PR -1.7 %")],
    "V013": [("z", 0.896979, 0.015, "PR -0.97 %"), ("joule_thomson", 1.182395e-5, 0.02, "PR -0.18 %")],
    "V014": [("z", 0.368991, 0.07, "limit of a cubic near the critical point (PR +5.85 %)"),
             ("cp", 335.24445, 0.23, "PR -20.7 %"), ("speed_of_sound", 219.1440, 0.21, "PR +19.1 %")],
    "V015": [("z", 0.664917, 0.045, "PR -3.88 %")],
}
# SRK (V016): Z, ln phi, H^r; real-fluid Z reference and SRK tolerance.
SRK = [("Methane", 300.0, 5e6, 0.9239109106, -0.0799379328, -831.398528, 0.919550, 0.01),
       ("Methane", 200.0, 5e6, 0.5534696886, -0.3674246584, -2480.859478, 0.549626, 0.015),
       ("Methane", 250.0, 10e6, 0.7089217426, -0.3176224888, -2608.616315, 0.686495, 0.04),
       ("Ethane", 300.0, 3e6, 0.7282920404, -0.2422589589, -2158.268328, 0.725896, 0.01),
       ("Propane", 350.0, 1e6, 0.8975829763, -0.0985934442, -927.281041, 0.896979, 0.005),
       ("Carbon dioxide", 320.0, 10e6, 0.4168593252, -0.4622964934, -6834.986575, 0.368991, 0.14),
       ("Nitrogen", 150.0, 5e6, 0.6729442306, -0.3132027238, -1529.024063, 0.664917, 0.02)]


def ident(path, tol, source, reason, expected=0.0):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": "identity", "blocking": True,
            "source": source, "tolReason": reason}


def identities():
    """V019 and V020 (task M2-3): property checks on 500 random states per equation of state, fixed seed."""
    inp = {"states": 500, "seed": 20261114}
    fd = "central differences, steps and rounding-noise rule of VALIDATION V019 (amended 2026-11-14)"
    law = "thermodynamic identity (THERMO-DESIGN section 12)"
    write_identity("V019-analytical-derivatives.json", {
        "id": "V019", "title": "Derivatives through the reduced Helmholtz function: PR, PR78, SRK, 500 random states each",
        "milestone": 2, "target": "thermo.derivatives", "input": inp,
        "checks": [
            ident("closed forms worst rel", 1e-12, "closed forms of task M2-2 (THERMO-DESIGN 2 and 3.6)",
                  "STATUS M2-3: the Helmholtz route must reproduce the closed forms to 1e-12"),
            ident("F first derivatives worst rel", 1e-6, fd, "first derivatives: 1e-6 (section 12 item 4)"),
            ident("F second derivatives worst rel", 1e-5, fd, "second derivatives: 1e-5 (section 12 item 4)"),
            ident("ln phi and v derivatives worst rel", 1e-6, fd, "first derivatives at T, P: 1e-6"),
            ident("Cp^r against dH^r/dT worst rel", 1e-6, fd, "first derivative of H^r (item 5)"),
            ident("Cv^r against dU^r/dT worst rel", 1e-6, fd, "first derivative of U^r (item 5)"),
            ident("gibbs-duhem worst abs", 1e-9, law, "Gibbs-Duhem sum below 1e-9 (V019)"),
            ident("symmetry worst rel", 1e-10, law, "symmetry of d ln phi_i / d n_j to 1e-10 (V019)"),
            ident("sum x dlnphi/dP worst rel", 1e-9, law, "item 3; same band as Gibbs-Duhem"),
            ident("sum x dlnphi/dT worst rel", 1e-9, law, "item 3; same band as Gibbs-Duhem"),
            ident("G^r from ln phi worst rel", 1e-9, law, "G^r = R T sum x ln phi (item 5)"),
            ident("states", 0.0, "the case input", "500 states for each of PR, PR78, SRK", expected=1500.0),
        ]})
    virial = "second virial limit of the cubic (VALIDATION V020, amended 2026-11-14)"
    write_identity("V020-limits.json", {
        "id": "V020", "title": "Limits and consistency: closed-form Gibbs energy, 1 Pa, pure-fluid limit, component order",
        "milestone": 2, "target": "thermo.limits", "input": inp,
        "checks": [
            ident("sum x ln phi against the closed form worst rel", 1e-12, law, "item 1, closed form of section 1.6"),
            ident("1 Pa: Z - 1 against the second virial term worst rel", 1e-3, virial,
                  "the next virial term is of relative order A + B, below 1e-4 at 1 Pa"),
            ident("1 Pa: ln phi against the second virial term worst rel", 1e-3, virial, "as Z - 1"),
            ident("1 Pa: H^r against the second virial term worst rel", 1e-3, virial, "as Z - 1"),
            ident("pure-fluid limit worst rel", 1e-9, law, "item 7: x_1 = 1 - 1e-13 gives the pure results to 1e-9"),
            ident("component order worst rel", 1e-12, law, "item 8: 1e-12 (summation order changes the last bits)"),
            ident("states", 0.0, "the case input", "500 states for each of PR, PR78, SRK", expected=1500.0),
        ]})


def write_identity(fname, c):
    with open(os.path.join(OUT, fname), "w", encoding="utf-8") as fh:
        json.dump(c, fh, indent=2)
        fh.write("\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    for old in os.listdir(OUT):
        if old.endswith(".json"):
            os.remove(os.path.join(OUT, old))
    paths = ["z", "ln_phi[0]", "h_res", "s_res", "cp_res", "cv_res"]
    for vid, (slug, fluid, t, p, vals) in PR.items():
        state = f"{fluid}, {t:g} K, {p / 1e6:g} MPa"
        checks = [exact(path, v, "PR") for path, v in zip(paths, vals)]
        checks += [derived_exact(path, v, "PR", d) for path, v, d in PR_DERIVED.get(vid, [])]
        acc_id = "V009" if vid == "V008" else vid
        acc = [chk(path, v, "accuracy", REFEOS[fluid], why, tol) for path, v, tol, why in ACC[acc_id]]
        title = f"PR, {state}: Z, ln phi, residual and derived properties"
        if vid == "V008":
            case(f"{vid}-{slug}.json", vid, None, title, "PR", [fluid], [1.0], t, p, checks, cp0=CP0[(fluid, t)])
            case("V009-methane-300k-5mpa-real-fluid.json", "V009", None, f"PR, {state}, against the real fluid", "PR",
                 [fluid], [1.0], t, p, acc, cp0=CP0[(fluid, t)])
        else:
            case(f"{vid}-{slug}.json", vid, None, title, "PR", [fluid], [1.0], t, p, checks + acc,
                 cp0=CP0.get((fluid, t)))
    for fluid, t, p, z, lp, h, zref, tol in SRK:
        slug = [v[0] for v in PR.values() if v[1] == fluid and v[2] == t][0]
        state = f"{fluid}, {t:g} K, {p / 1e6:g} MPa"
        case(f"V016-{slug}.json", "V016", f"{fluid.lower()} {t:g} K", f"SRK, {state}: Z, ln phi, H^r", "SRK", [fluid],
             [1.0], t, p, [exact("z", z, "SRK"), exact("ln_phi[0]", lp, "SRK"), exact("h_res", h, "SRK"),
                           chk("z", zref, "accuracy", REFEOS[fluid], "SRK against the same reference (V016)", tol)])
    case("V017-methane-butane.json", "V017", None,
         "PR, methane / n-butane 0.5 / 0.5, k_ij 0.0133, 400 K, 6.895 MPa: Z, ln phi, H^r, S^r", "PR",
         ["Methane", "n-Butane"], [0.5, 0.5], 400.0, 6.895e6,
         [exact("z", 0.6872593566, "PR"), exact("ln_phi[0]", 0.1239847110, "PR"),
          exact("ln_phi[1]", -0.7733839483, "PR"), exact("h_res", -4058.456758, "PR"),
          exact("s_res", -7.44643905, "PR")], kij=[(0, 1, 0.0133)])
    lean = ["Nitrogen", "Carbon dioxide", "Methane", "Ethane", "Propane"]
    x = [0.01, 0.02, 0.88, 0.06, 0.03]
    for eos, z, rho, tol, why, extra in (
            ("PR", 0.8565191337, 57.771047, 0.032, "PR density +2.6 %",
             [exact("h_res", -1437.42757, "PR"), derived_exact("molar_mass", 18.405002, "PR", 8)]),
            ("SRK", 0.8857013916, 55.867596, 0.015, "SRK density -0.78 %", [])):
        case(f"V018-lean-gas-{eos.lower()}.json", "V018", eos,
             f"{eos}, lean natural gas, 313.15 K, 7.0 MPa: Z, density, H^r", eos, lean, x, 313.15, 7.0e6,
             [exact("z", z, eos), derived_exact("density", rho, eos, 8)] + extra
             + [chk("z", 0.878833, "accuracy", GERG, why, tol), chk("density", 56.3042, "accuracy", GERG, why, tol)])
    identities()
    print(f"case files written to {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
