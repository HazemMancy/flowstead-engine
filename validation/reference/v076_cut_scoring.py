"""Scores the prototype of D166 (viscosity cut by cut) against the present methods. Written before its first run.

Usage: python v076_cut_scoring.py fluids OUT.json          the V073 oils as input for score-viscosity
       python v076_cut_scoring.py report ADIOS_DIR V073.json V073_SCORED.json
ADIOS_DIR is the work folder of v073_adios_scoring.py, with scored.json from the scorer that has the prototype.

The new scheme: corresponding states from T0 = 75 K up, a weight linear in T0 to 65 K, the prototype below (D166 Q6). `default` is the
present default (Lindeloff 2004 from API 20 up; refused below where T0 is under 61.37 K).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import json, math, random, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation/reference"))
# Crudes named in Twu 1985's own data (p. 1289): Boscan, Minas, Safaniya, Arabian, Brass River, Tia Juana, Midway Special.
TWU_FIT = ("boscan", "minas", "safaniya", "arabian", "arab ", "brass river", "tia juana", "midway")
KEYS = ("new", "default", "l04", "p24", "cs", "cut", "wv", "wm")


def rms(v):
    return math.exp(math.sqrt(sum(x * x for x in v) / len(v)))


def values(p):
    w = min(max((p["t0"] - 65.0) / 10.0, 0.0), 1.0)
    return {"new": w * p["cs"] + (1 - w) * p["cut"], "default": p.get("default"), "l04": p.get("l04"), "p24": p.get("p24"), "cs": p["cs"],
            "cut": p["cut"], "wv": w * p["cs"] + (1 - w) * p["cutWaltherVolume"], "wm": w * p["cs"] + (1 - w) * p["cutWaltherMass"]}


def per_fluid(name, points, measured, keep=lambda p: True):
    logs, info = {k: [] for k in KEYS}, []
    for p, mu in zip(points, measured):
        if mu is None or not keep(p):
            continue
        info.append(p)
        for k, v in values(p).items():
            if v:
                logs[k].append(math.log(v / mu))
    if not info:
        return None
    n = len(info)
    p = info[0]
    return {"name": name, "n": n, "sg": p["sg"], "kw": p["watsonK"], "mn": p["mn"], "pd": p["mwOverMn"], "above": max(q["shareAbove1800R"] for q in info),
            "gas": max(q["gasFraction"] for q in info), "split": max(abs(math.log(q["cutSplit"] / q["cut"])) for q in info),
            # A method that refuses any state of the fluid has no score for it.
            **{k: (math.sqrt(sum(x * x for x in v) / n), sum(v) / n) if len(v) == n else None for k, v in logs.items()}}


def line(name, rows, keys=("new", "l04", "p24", "cs")):
    out = []
    for k in keys:
        r = [x[k] for x in rows if x[k]]
        out.append(f"{k} {rms([a for a, _ in r]):.2f} ({math.exp(sum(b for _, b in r) / len(r)):.2f}) {100 * sum(a <= math.log(2) for a, _ in r) / len(r):.0f}%"
                   + (f" n{len(r)}" if len(r) != len(rows) else "") if r else f"{k} refused")
    print(f"{name:52s} n {len(rows):3d} | " + " | ".join(out))


def api(x):
    return 141.5 / x["sg"] - 131.5


def cls(x):
    if api(x) < 20:
        return "heavy, API < 20"
    return "extrapolated" if not 115 <= x["mn"] <= 315 else "broad" if x["pd"] > 1.5 else "ordinary"


def resample(name, rows, against):
    both = [x for x in rows if x["new"] and x[against]]
    if len(both) < 2:
        return
    rng, n, wins = random.Random(1), 10000, 0
    for _ in range(n):
        d = [rng.choice(both) for _ in both]
        wins += sum(x["new"][0] ** 2 for x in d) < sum(x[against][0] ** 2 for x in d)
    print(f"    {name}: new better than {against} in {100 * wins / n:.1f} % of {n} resamplings (n {len(both)})")


def adios(folder):
    w = Path(folder)
    fluids = json.loads((w / "selected.json").read_text("utf-8"))
    scored = {x["id"]: x for x in json.loads((w / "scored.json").read_text("utf-8"))}
    out = []
    for r in fluids:
        res = next((scored[f"{q} {r['id']}"] for q in "AB" if "points" in scored[f"{q} {r['id']}"]), None)
        if res:
            out.append((r, res["points"], [m for _, m in r["mu"]]))
    return out


def report(folder, v073, v073_scored):
    data = adios(folder)
    warm = lambda p: p["t"] >= 303.1 and p.get("csWeight", 0) < 1
    main = [x for x in (per_fluid(r["name"], p, m, warm) for r, p, m in data) if x]
    print("== ADIOS, 30 C and above, T0 below 75 K: RMS factor (bias) share within 2x. Not blind for Twu (an exploratory run of the coordinator)")
    line("all", main)
    line("  the two Walther blends beside it", main, ("wv", "wm"))
    for c in ("ordinary", "broad", "extrapolated", "heavy, API < 20"):
        rows = [x for x in main if cls(x) == c]
        line(c, rows)
        for k in ("l04", "p24", "cs"):
            resample(c, rows, k)
    up = [x for x in main if api(x) >= 20]
    line("API 20 and above: the present default's scope", up, ("new", "default", "p24", "cs"))
    resample("API 20 and above", up, "l04")
    line("  without crudes named in Twu's fit", [x for x in main if not any(t in x["name"].lower() for t in TWU_FIT)])
    line("  the crudes named in Twu's fit", [x for x in main if any(t in x["name"].lower() for t in TWU_FIT)])
    print("-- volume share boiling above 1800 R")
    for lo, hi in ((0, 1e-9), (1e-9, 0.1), (0.1, 0.25), (0.25, 1.01)):
        line(f"  {lo:.2f} to {hi:.2f}", [x for x in main if lo <= x["above"] < hi])
    s = sorted(math.exp(x["split"]) for x in main)
    print(f"-- last cut split in two: factor median {s[len(s) // 2]:.3f}, 90th percentile {s[int(0.9 * len(s))]:.3f}, largest {s[-1]:.3f}")
    print("-- hand-over: the prototype alone against corresponding states, every state at 15 C and above")
    for lo, hi in ((61.37, 65), (65, 75), (75, 85), (85, 400)):
        rows = [x for x in (per_fluid(r["name"], p, m, lambda p: lo <= p["t0"] < hi) for r, p, m in data) if x]
        if rows:
            line(f"  T0 {lo} to {hi} K", rows, ("cut", "cs", "l04"))
    print("-- step at API 20: ADIOS crudes of API 18 to 22, new over default (or over l04)")
    near = [x for x in main if 17 <= api(x) <= 23]
    line("  API 17 to 20", [x for x in near if api(x) < 20])
    line("  API 20 to 23", [x for x in near if api(x) >= 20])
    print("== blind part: ADIOS 15 to 30 C (wax possible)")
    cool = lambda p: p["t"] < 303.1 and p.get("csWeight", 0) < 1
    cold = [(r, x) for r, x in ((r, per_fluid(r["name"], p, m, cool)) for r, p, m in data) if x]
    rest = [x for r, x in cold if "D2887" not in r["method"]]
    line("all but D2887 curves", rest)
    for c in ("ordinary", "broad", "extrapolated", "heavy, API < 20"):
        line("  " + c, [x for x in rest if cls(x) == c])
    line("D2887 curves (residue missing)", [x for r, x in cold if "D2887" in r["method"]])
    print("== V073 oils")
    inp = json.loads(Path(v073).read_text("utf-8"))
    res = {x["id"]: x for x in json.loads(Path(v073_scored).read_text("utf-8"))}
    groups = {}
    for f in inp:
        r = res[f["id"]]
        if "error" in r:
            print("  error", f["id"], r["error"])
            continue
        x = per_fluid(f["id"], r["points"], f["measured"])
        if x:
            groups.setdefault(f["group"], []).append(x)
    for g, rows in groups.items():
        line(g, rows, ("new", "default", "l04", "p24", "cs"))
        if len(rows) <= 14:
            for x in rows:
                line(f"    {x['name']} API {api(x):.0f} above {100 * x['above']:.0f}% gas {x['gas']:.2f}", [x], ("new", "default", "l04", "p24", "cs", "cut"))
    live = groups.get("lindeloff", [])
    line("Lindeloff oils 1 to 4 and 8", [x for x in live if x["name"][-1] in "12348"], ("new", "default", "l04", "p24", "cs", "cut"))


def fluids(out):
    items = []
    for f in sorted((ROOT / "validation/cases/m5").glob("V073-*.json")):
        d = json.loads(f.read_text("utf-8"))
        i, part = d["input"], d["part"]
        if d["target"] == "transport.heavy_oil_stabilised":
            for o in i["oils"]:
                fl = {"characterizeFluid": {"propertyPackage": "srk", "fluids": [{"name": o["name"], "defined": [], "carbonNumbers": [], "plus": {
                    "carbonNumber": 7, "amount": 1.0, "molecularWeight": o["mw"], "density15c": o["rho15"]}}]}}
                items.append({"id": f"{part} {o['name']}", "group": part, "package": "srk", "fluid": fl, "points": [t for t, _ in o["points"]],
                              "measured": [m for _, m in o["points"]]})
        elif part != "hondo-hysys":
            e = {"id": part, "group": "eccc" if part.startswith("eccc") else part.split("-")[0], "package": i["package"], "fluid": i["fluid"],
                 "flash": not i["singleLiquid"], "points": [[p["t"], p["p"]] for p in i["points"]], "measured": [p.get("measured") for p in i["points"]]}
            if "residueFrom" in i:
                e["residueFrom"] = i["residueFrom"]
            items.append(e)
    Path(out).write_text(json.dumps(items), "utf-8")
    print(len(items), "oils")


if __name__ == "__main__":
    if sys.argv[1:2] == ["fluids"]:
        fluids(sys.argv[2])
    elif sys.argv[1:2] == ["report"]:
        report(*sys.argv[2:5])
    else:
        sys.exit(__doc__)
