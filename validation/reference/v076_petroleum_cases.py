"""Cases V076 (D166): the oils of V073 through the default liquid viscosity and through the cut-by-cut method by name. The inputs are
V073's, and live oils and jet fuels transcribed below; the locks are the engine's own values: run once, then `fs-validate --dump FILE` and `python v076_petroleum_cases.py --locks FILE`.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import json, re, sys
from pathlib import Path

CASES = Path(__file__).resolve().parents[1] / "cases/m5"


PSI, ATM = 6894.757293168, 101325.0
LIGHT = ["nitrogen", "carbon dioxide", "methane", "ethane", "propane", "isobutane", "n-butane", "isopentane", "n-pentane", "n-hexane"]


def live(name, title, source, light, cuts, plus, t, points, single=False, c_max=None):
    """One reservoir fluid: mol % of LIGHT, (carbon number, mol %, M, density at 15 C g/cm3), points of (Pa, mPa s)."""
    frac = lambda n, a, m, d: {"carbonNumber": n, "amount": a, "molecularWeight": m, "density15c": round(d * 1000, 4)}
    req = {"propertyPackage": "srk", "fluids": [{"name": name, "defined": [{"compound": c, "amount": a} for c, a in zip(LIGHT, light)],
                                                 "carbonNumbers": [frac(*c) for c in cuts], "plus": frac(*plus)}]}
    if c_max:
        req["cMax"] = c_max
    return name, title, source, {"fluid": {"characterizeFluid": req}, "package": "srk", "singleLiquid": single,
                                 "points": [{"t": round(t + 273.15, 4), "p": round(p, 1), "measured": m} for p, m in points]}


def jet(name, density, head, points, source):
    """A jet fuel: density at 15 C, head temperatures (C) at 10, 30, 50, 70 and 85 % as an ASTM D86 curve, (K, mPa s) at 83 kPa."""
    req = {"name": name, "curveType": "d86", "basis": "volume", "points": [{"percent": p, "value": round(c + 273.15, 2)} for p, c in zip((10, 30, 50, 70, 85), head)],
           "bulkSpecificGravity": round(density / 999.016, 6), "cuts": 10, "methods": {"ends": "riazi"}}
    return name, f"Jet fuel {name} at 83 kPa, characterised from its distillation curve", source, {
        "fluid": {"assay": req}, "package": "pr", "singleLiquid": True, "points": [{"t": t, "p": 83000.0, "measured": m} for t, m in points]}


def extra():
    bar = lambda ps, ms: [(p * 1e5, m) for p, m in zip(ps, ms)]
    gulf_light = [.123, .066, 37.769, 5.435, 5.88, .726, 3.285, .728, 2.232, 2.669]
    groups = [(10, 5.438, 139.2, .7852, 2), (12, 5.444, 175, .8154, 3), (15, 4.589, 212.2, .8461, 3), (18, 3.038, 254.5, .8645, 3),
              (21, 2.838, 313.7, .8884, 5), (26, 1.694, 350, .9035, 5), (31, 1.763, 434.2, .9240, 5)]
    gulf = [(7, 4.025, 92.9, .7188), (8, 4.029, 106.6, .7416), (9, 3.355, 120.5, .7619)]
    # A printed group of carbon numbers in equal parts, each with the group's M and density.
    gulf += [(c + i, round(a / n, 9), m, d) for c, a, m, d, n in groups for i in range(n)]
    whitson = [(5000, .450), (4000, .418), (3000, .385), (2620, .373), (2100, .417), (1600, .469), (1100, .542), (600, .654), (159, .855), (0, 1.286)]
    yield live("whitson-well-4", "Good Oil Co. Well 4 at 220 F, flashed at each pressure (measured by differential liberation)",
               "Whitson and Brule 2000 Tables 6.4 and 6.11 pp. 91, 101", [.16, .91, 36.47, 9.67, 6.95, 1.44, 3.93, 1.44, 1.41, 4.33], [], (7, 33.29, 218, .8515),
               220 / 1.8 - 32 / 1.8, [(p * PSI + ATM, m) for p, m in whitson])
    yield live("pcs24-table-10-5", "Oil of PCS24 Table 10.5 at 164 C, flashed at each pressure", "PCS24 Tables 10.5 and 10.7 pp. 289-290",
               [.69, 3.14, 52.81, 8.87, 6.28, 1.06, 2.48, .87, 1.17, 1.45],
               [(7, 2.40, 91.7, .741), (8, 2.67, 104.7, .767), (9, 1.83, 119.2, .787), (10, 1.77, 134, .790), (11, 1.19, 148, .796), (12, 1.16, 161, .811),
                (13, 1.01, 172, .826), (14, 1.04, 190, .837), (15, .89, 204, .844), (16, .73, 217, .854), (17, .63, 233, .843), (18, .71, 248, .848),
                (19, .59, 264, .859)], (20, 4.57, 425, .909), 164,
               bar((466, 387, 330.1, 275, 207.3, 154, 107.5, 49.2, 11.4, 1), (.237, .200, .180, .221, .296, .352, .433, .579, .815, 1.034)))
    yield live("pcs24-reservoir-1", "North Sea reservoir 1 at its reference depth, 94 C", "PCS24 Tables 14.8 and 14.9 p. 405",
               [.42, .71, 49.88, 7.77, 6.74, 1.03, 3.21, 1.16, 1.55, 1.88], [], (7, 25.64, 197, .848), 94, bar((286,), (.204,)))
    for added, mu in ((0, (2.026, 1.865, 1.706)), (18, (1.407, 1.295, 1.194))):
        yield live(f"gulf-of-mexico-n2-{added}", f"Gulf of Mexico reservoir fluid with {added} mol of nitrogen added per 100, 94 C, as one liquid",
                   "PCS24 Tables 10.14 and 10.15 p. 298", [gulf_light[0] + added] + gulf_light[1:], gulf, (36, 4.872, 808, 1.0093), 94,
                   bar((1034, 940, 840), mu), True, 95)
    t = (373.15, 343.15, 313.15, 293.15, 273.15)
    yield jet("jet-a-3638", 797.139, (184.2, 191.6, 199.8, 207.6, 215.3), list(zip(t, (.47418, .65078, .95426, 1.3041, 1.9134))),
              "NISTIR 6659 Tables 13 and 25 pp. 39, 72; density at 15 C from Table 21 (D164)")
    yield jet("jet-a-4658", 807.975, (183.3, 192.8, 205.4, 216.6, 224.1), list(zip(t, (.53287, .74245, 1.1136, 1.5608, 2.3878))),
              "NISTIR 6659 Tables 13 and 26 pp. 39, 73; density at 15 C from Table 22 (D164)")


def checks_of(part, source, locks):
    checks = []
    for name in ("default", "twu1985"):
        checks.append({"path": f"rms_factor({name})", "expected": 1.0, "tol": {"abs": 1.0}, "tier": "accuracy", "blocking": False,
                       "source": source, "tolReason": "report-only (D166); band: a factor of 2; absent where the default refuses every state"})
    for k, v in locks.get(part, {}).items():
        if re.match(r"(default|twu1985|gas|default_refused|share_above_1000_k)\(", k):
            checks.append({"path": k, "expected": float(v), "tol": {"rel": 1e-6, "abs": 1e-9}, "tier": "identity", "blocking": True,
                           "source": "the engine's own value (D166)", "tolReason": "regression lock, not an accuracy claim"})
    if locks and "rms_factor(default)" not in locks.get(part, {}):
        checks = [c for c in checks if c["path"] != "rms_factor(default)"]
    return checks


def write(part, title, data, checks):
    case = {"id": "V076", "part": part, "title": "Default liquid viscosity and the cut-by-cut method (D166): " + title,
            "milestone": 5, "target": "transport.petroleum_viscosity", "input": data, "checks": checks}
    (CASES / f"V076-{part}.json").write_text(json.dumps(case, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")


def main():
    locks = {}
    if "--locks" in sys.argv:
        for line in open(sys.argv[sys.argv.index("--locks") + 1], encoding="utf-8"):
            m = re.match(r"V076 \((.+?)\) \| \S+ \| (.+) = (\S+)$", line.rstrip("\n"))
            if m:
                locks.setdefault(m.group(1), {})[m.group(2)] = m.group(3)
    n = 0
    for f in sorted(CASES.glob("V073-*.json")):
        d = json.loads(f.read_text("utf-8"))
        part = d["part"]
        # Ronningsen's oils are in V073 as one table; Hondo beside HYSYS is not a measurement.
        if d["target"] != "transport.heavy_oil_viscosity" or part == "hondo-hysys":
            continue
        write(part, "the oil of V073: " + d["title"], d["input"], checks_of(part, d["checks"][0]["source"], locks))
        n += 1
    for part, title, source, data in extra():
        write(part, title, data, checks_of(part, source, locks))
        n += 1
    print(n, "cases")


if __name__ == "__main__":
    main()
