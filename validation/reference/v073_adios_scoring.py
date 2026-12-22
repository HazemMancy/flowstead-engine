"""Scores the engine's crude viscosity on the NOAA ADIOS oil database (D162). Aggregate statistics only: the database's
repository has no licence file, so none of its records is kept here; the Environment and Climate Change Canada records in it (prefix EC) are under
the Open Government Licence - Canada.

Rules fixed by the M5 coordinator on 2026-12-22, before any score was seen; the choices marked [here] were made by this task,
also before any score:
- crude oils (product type Crude Oil NOS, Tight Oil, Bitumen Blend, Bitumen [here]), fresh sample only;
- a density at 15 C or an API gravity; at least 5 distillation cuts reaching 40 % recovered; a viscosity at 15 C or above;
- one record per crude, the one with the most data: records with the same name after case, punctuation, years, bracketed
  text and what follows a comma (the company; added after the first run, which had counted BRENT, CITGO and BRENT, PHILLIPS twice) are dropped, or with identical density, viscosities and cuts [here], are one crude;
- excluded only for a stated fault: impossible units or values (the 0.1 mPa s bound was added after the first run showed one such record,
  NO00118, whose kinematic viscosity of 6e-6 cSt is m2/s mislabelled), density against API by more than 1 %, viscosity rising with
  temperature, a distillation curve that falls;
- [here] every curve is entered as a true boiling point curve on its stated basis: the records with a named method are simulated distillation by
  mass, the others name no method; the one marked ASTM D86 is entered as D86. No record gives a residue gravity or a 0 % point, which
  the engine's default needs. Route A takes the engine's own option `methods.ends` = "riazi"; it refuses 81 of 385 fluids, 25 of the 46 below
  API 20. Route B closes the curve as Riazi 2005 Table 4.3 closes Arabian Light and Hondo, 0 % at 68 F and 100 % at 1500 F (a linear
  extension of the nearest two points where the curve already passes these). Main score: A where accepted, else B; A alone and
  B alone are reported beside it. Peng-Robinson, 10 cuts, bulk SG = density at 15 C / 1000;
- [here] kinematic viscosities times the density at 15 C (under 3 % high at 50 C); several values at one temperature: their
  geometric mean.

Usage: python v073_adios_scoring.py select DATA_DIR WORK_DIR | report WORK_DIR | subset WORK_DIR
(`subset` writes validation/literature/eccc-2021: the first eight EC fluids by number whose curve includes the residue.)
Between the two: score-viscosity WORK_DIR/fluids.json WORK_DIR/scored.json

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import collections, glob, json, math, random, re, sys
from pathlib import Path

CRUDE = ("Crude Oil NOS", "Tight Oil", "Bitumen Blend", "Bitumen")
VISC = {"kg/(m s)": 1e3, "mPas": 1.0, "mPa.s": 1.0, "cP": 1.0}      # to mPa s
KIN = {"m^2/s": 1e6, "cSt": 1.0, "mm^2/s": 1.0}                      # to mm2/s
DENS = {"g/mL": 1e3, "g/cm^3": 1e3, "kg/m^3": 1.0}                   # to kg/m3


class Fault(Exception):
    pass


def kelvin(q):
    if q["unit"] == "C":
        return q["value"] + 273.15
    if q["unit"] == "K":
        return q["value"]
    raise Fault(f"temperature unit {q['unit']}")


def scaled(q, units, what):
    if q.get("value") is None:
        return None
    if q.get("unit") not in units:
        raise Fault(f"{what} unit {q.get('unit')}")
    v = q["value"] * units[q["unit"]]
    if not (math.isfinite(v) and v > 0):
        raise Fault(f"{what} {q['value']} {q['unit']}")
    return v


def key(name):
    n = re.sub(r"[\(\[].*?([\)\]]|$)", " ", name.lower().split(",")[0])
    n = re.sub(r"\b(19|20)\d\d\b", " ", n)
    n = re.sub(r"\b(crude|oil|blend|itopf|bp|shell|exxon|statoil)\b", " ", n)
    return re.sub(r"[^a-z0-9]+", " ", n).strip() or name.lower()


def read(d):
    """The record as a fluid; None when it is outside the set, with the reason."""
    m = d["metadata"]
    if m.get("product_type") not in CRUDE:
        return None, "not a crude"
    fresh = [s for s in d["sub_samples"] if (s["metadata"].get("fraction_evaporated") or {}).get("value") in (0, 0.0)
             or ((s["metadata"].get("fraction_evaporated") or {}).get("value") is None
                 and re.match(r"(fresh|whole crude)", s["metadata"].get("name", "").lower()))]
    if not fresh:
        return None, "no fresh sample"
    s = fresh[0]
    ph, dd = s.get("physical_properties", {}), s.get("distillation_data") or {}
    visc = [("dynamic", v) for v in ph.get("dynamic_viscosities", [])] + [("kinematic", v) for v in ph.get("kinematic_viscosities", [])]
    warm = [(k, v) for k, v in visc if v.get("ref_temp") and v["ref_temp"].get("value") is not None and kelvin(v["ref_temp"]) >= 288.1]
    cuts = [c for c in dd.get("cuts") or [] if c["fraction"].get("value") is not None and c["vapor_temp"].get("value") is not None]
    rho15 = [scaled(r["density"], DENS, "density") for r in ph.get("densities", [])
             if r["ref_temp"].get("value") is not None and abs(kelvin(r["ref_temp"]) - 288.15) <= 1.0]
    rho15 = [r for r in rho15 if r]
    if not warm:
        return None, "no viscosity at 15 C or above"
    if not rho15 and m.get("API") is None:
        return None, "no density at 15 C and no API"
    if len(cuts) < 5:
        return None, "fewer than 5 cuts"
    curve = sorted((kelvin(c["vapor_temp"]), c["fraction"]["value"] * (1.0 if c["fraction"]["unit"] == "%" else 100.0)) for c in cuts)
    if curve[-1][1] < 40.0:
        return None, "under 40 % recovered"
    api_rho = 141.5 / (131.5 + m["API"]) * 999.02 if m.get("API") is not None else None
    if rho15 and api_rho and abs(rho15[0] / api_rho - 1) > 0.01:
        raise Fault(f"density {rho15[0]:.1f} against API {m['API']}")
    rho = rho15[0] if rho15 else api_rho
    if not 600 < rho < 1200:
        raise Fault(f"density {rho}")
    if curve[-1][1] > 100.5 or curve[0][1] < 0 or any(b[1] < a[1] for a, b in zip(curve, curve[1:])):
        raise Fault("distillation curve falls or leaves 0 to 100 %")
    clean = []
    for t, f in curve:
        if not clean or (t > clean[-1][0] and f > clean[-1][1]):
            clean.append((t, min(f, 100.0)))
    if len(clean) < 5:
        return None, "fewer than 5 distinct cuts"
    by_t = collections.defaultdict(list)
    for kind, v in warm:
        x = scaled(v["viscosity"], VISC if kind == "dynamic" else KIN, "viscosity")
        if x:
            by_t[round(kelvin(v["ref_temp"]), 1)].append(x if kind == "dynamic" else x * rho / 1000)
    if not by_t:
        return None, "no viscosity at 15 C or above"
    if min(min(v) for v in by_t.values()) < 0.1:
        raise Fault("viscosity below 0.1 mPa s, thinner than any crude: impossible units")
    mu = sorted((t, math.exp(sum(map(math.log, v)) / len(v))) for t, v in by_t.items())
    if any(b[1] > a[1] for a, b in zip(mu, mu[1:])):
        raise Fault("viscosity rises with temperature")
    method = dd.get("method") or ""
    basis = {"volume fraction": "volume", "mass fraction": "mass"}.get((dd.get("type") or "").lower())
    spread = max(max(v) / min(v) for v in by_t.values())
    return {"id": "", "name": m["name"], "rho": rho, "curve": clean, "mu": mu, "basis": basis, "method": method, "spread": spread,
            "sara": s.get("SARA", {}), "size": len(clean) + len(mu)}, None


def closed(curve):
    """Route B: the curve with its 0 and 100 % points."""
    c = list(curve)
    if c[0][1] > 0:
        (t0, f0), (t1, f1) = c[0], c[1]
        c.insert(0, (293.15 if t0 > 293.15 else t0 - f0 * (t1 - t0) / (f1 - f0), 0.0))
    if c[-1][1] < 100:
        (t0, f0), (t1, f1) = c[-2], c[-1]
        end = 1500.0 / 1.8 + 255.372222
        c.append((end if t1 < end else t1 + (100 - f1) * (t1 - t0) / (f1 - f0), 100.0))
    return c


def select(data, work):
    kept, out, faults = [], collections.Counter(), []
    for f in sorted(glob.glob(str(Path(data) / "data/oil/*/*.json"))):
        d = json.loads(Path(f).read_text("utf-8"))
        try:
            r, why = read(d)
        except Fault as e:
            faults.append((d["metadata"].get("source_id"), str(e)))
            continue
        if r is None:
            out[why] += 1
        else:
            r["id"] = Path(f).stem
            kept.append(r)
    # Spread between laboratories: the same crude at the same temperature (within 0.6 K) in different records.
    named, ratios = collections.defaultdict(list), []
    for r in kept:
        named[key(r["name"])].append(r)
    for rs in named.values():
        pts = sorted((t, m, r["id"]) for r in rs for t, m in r["mu"])
        for a in range(len(pts)):
            for b in range(a + 1, len(pts)):
                (t0, m0, i0), (t1, m1, i1) = pts[a], pts[b]
                if t1 - t0 <= 0.6 and i0 != i1 and abs(m0 / m1 - 1) > 1e-3:
                    ratios.append(max(m0 / m1, m1 / m0))
    ratios.sort()
    if ratios:
        print(f"same crude, same temperature, different record: {len(ratios)} pairs, ratio median {ratios[len(ratios) // 2]:.2f}, "
              f"90 % below {ratios[int(0.9 * len(ratios))]:.2f}")
    best, dropped = {}, 0
    for r in sorted(kept, key=lambda r: (-r["size"], r["id"])):
        same = ("data", round(r["rho"], 1), tuple(round(m, 3) for _, m in r["mu"]), tuple(r["curve"]))
        k = ("name", key(r["name"]))
        if same in best or k in best:
            dropped += 1
            continue
        best[same] = best[k] = r
    fluids = sorted({id(r): r for r in best.values()}.values(), key=lambda r: r["id"])
    reqs = []
    for r in fluids:
        a = {"name": r["id"], "curveType": "d86" if "D86" in r["method"] else "tbp",
             "points": [{"percent": f, "value": t} for t, f in r["curve"]], "bulkSpecificGravity": r["rho"] / 1000.0, "cuts": 10,
             "methods": {"ends": "riazi"}}
        if a["curveType"] == "tbp" and r["basis"]:
            a["basis"] = r["basis"]
        b = {**a, "points": [{"percent": f, "value": t} for t, f in closed(r["curve"])]}
        del b["methods"]
        for route, q in (("A", a), ("B", b)):
            reqs.append({"id": f"{route} {r['id']}", "package": "pr", "fluid": {"assay": q}, "points": [t for t, _ in r["mu"]]})
    w = Path(work)
    w.mkdir(parents=True, exist_ok=True)
    (w / "fluids.json").write_text(json.dumps(reqs), "utf-8")
    (w / "selected.json").write_text(json.dumps(fluids), "utf-8")
    print("outside the set:", dict(out))
    print(f"excluded for a fault: {len(faults)}")
    for i, why in faults:
        print("  ", i, why)
    print(f"in the set {len(kept)}, repeated records of one crude {dropped}, fluids {len(fluids)};",
          collections.Counter((r["basis"], "named method" if r["method"] else "no method named", r["id"][:2]) for r in fluids))


def subset(work):
    """The blocking suite's small set: chosen by number, not by result; the values as the records give them."""
    w = Path(work)
    scored = {x["id"]: x for x in json.loads((w / "scored.json").read_text("utf-8"))}
    ec = [r for r in json.loads((w / "selected.json").read_text("utf-8"))
          if r["id"].startswith("EC") and "D2887" not in r["method"] and "points" in scored[f"A {r['id']}"]][:8]
    lit = Path(__file__).resolve().parents[1] / "literature/eccc-2021"
    lit.mkdir(exist_ok=True)
    oils, cuts = ["record,name,density_15c_kg_per_m3,t_k,viscosity_mpa_s,distillation_method"], ["record,t_k,cumulative_mass_percent"]
    for r in ec:
        for t, m in r["mu"]:
            oils.append(f"{r['id']},\"{r['name']}\",{r['rho']:g},{t:g},{m:g},{r['method']}")
        cuts += [f"{r['id']},{t:g},{f:g}" for t, f in r["curve"]]
    (lit / "eccc-2021-crudes.csv").write_text("\n".join(oils) + "\n", "utf-8", newline="\n")
    (lit / "eccc-2021-distillation.csv").write_text("\n".join(cuts) + "\n", "utf-8", newline="\n")
    print(len(ec), "EC fluids written")


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "select":
        select(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 3 and sys.argv[1] == "report":
        report(sys.argv[2])
    elif len(sys.argv) == 3 and sys.argv[1] == "subset":
        subset(sys.argv[2])
    else:
        sys.exit(__doc__)


KEYS = ("l04", "p24", "cs")


def rms(logs):
    return math.exp(math.sqrt(sum(x * x for x in logs) / len(logs)))


def api_of(r):
    return 141.5 / (r["rho"] / 999.02) - 131.5


def band(a):
    return "API > 30" if a > 30 else "API 20 to 30" if a >= 20 else "API < 20"


def scores(fluids, scored, routes, keep, heavy_only=True):
    """Per fluid: RMS and mean of ln(calculated / measured) of each method over the states `keep` takes."""
    out = []
    for r in fluids:
        res = next((scored[f"{q} {r['id']}"] for q in routes if "points" in scored[f"{q} {r['id']}"]), None)
        if res is None:
            continue
        logs = collections.defaultdict(list)
        for p, (t, mu) in zip(res["points"], r["mu"]):
            if keep(t) and all(p.get(k) for k in KEYS) and not (heavy_only and p["csWeight"] >= 1.0):
                for k in KEYS:
                    logs[k].append(math.log(p[k] / mu))
        if logs:
            q = res["points"][0]
            out.append({"r": r, "mn": q["mn"], "pd": q["mwOverMn"], "kw": q["watsonK"], "sg": q["sg"],
                        **{k: (math.sqrt(sum(x * x for x in v) / len(v)), sum(v) / len(v), max(map(abs, v))) for k, v in logs.items()}})
    return out


def line(name, rows):
    if not rows:
        return f"{name:46s} n   0"
    cells = []
    for k in KEYS:
        n = len(rows)
        within = 100 * sum(x[k][0] <= math.log(2) for x in rows) / n
        ordered = sorted(math.exp(x[k][1]) for x in rows)
        cells.append(f"{k}: rms {rms([x[k][0] for x in rows]):6.2f} bias {math.exp(sum(x[k][1] for x in rows) / n):5.2f} "
                     f"p10-p90 {ordered[int(0.1 * (n - 1))]:.2f}-{ordered[round(0.9 * (n - 1))]:.2f} worst {math.exp(max(x[k][2] for x in rows)):8.1f} in 2x {within:3.0f} %")
    return f"{name:46s} n {len(rows):3d} | " + " | ".join(cells)


def shares(rows, k):
    n, logs = len(rows), sorted(x[k][0] for x in rows)
    if not n:
        return "none"
    return (f"rms {rms(logs):.2f} median {math.exp(logs[n // 2]):.2f} " +
            " ".join(f"in {f}x {100 * sum(v <= math.log(f) for v in logs) / n:.0f} %" for f in (2, 3, 5)) +
            f" bias {math.exp(sum(x[k][1] for x in rows) / n):.2f} low {sum(x[k][1] < -math.log(2) for x in rows)} "
            f"high {sum(x[k][1] > math.log(2) for x in rows)}")


def report(work):
    w = Path(work)
    fluids = json.loads((w / "selected.json").read_text("utf-8"))
    scored = {x["id"]: x for x in json.loads((w / "scored.json").read_text("utf-8"))}
    warm, cool = (lambda t: t >= 303.1), (lambda t: t < 303.1)
    print("refused:", {q: sum("error" in scored[f"{q} {r['id']}"] for r in fluids) for q in "AB"},
          "by both:", sum(all("error" in scored[f"{q} {r['id']}"] for q in "AB") for r in fluids))
    main_rows = scores(fluids, scored, "AB", warm)
    for name, routes in (("A, else B", "AB"), ("A alone", "A"), ("B alone", "B")):
        for label, keep in (("30 C and above", warm), ("15 to 30 C", cool)):
            print(line(f"{name}, {label}", scores(fluids, scored, routes, keep)))
    print("-- main score (A, else B; 30 C and above; heavy-oil weight above zero)")
    for b in ("API > 30", "API 20 to 30", "API < 20"):
        print(line(b, [x for x in main_rows if band(api_of(x["r"])) == b]))
    groups = {"simulated distillation, mass": lambda r: bool(r["method"]) and r["basis"] == "mass",
              "no method named, mass": lambda r: not r["method"] and r["basis"] == "mass",
              "no method named, volume": lambda r: not r["method"] and r["basis"] == "volume"}
    for g, f in groups.items():
        print(line(g, [x for x in main_rows if f(x["r"])]))

    def cls(x):
        if 141.5 / x["sg"] - 131.5 < 20:
            return "heavy, API < 20"
        return "extrapolated" if not 115 <= x["mn"] <= 315 else "broad" if x["pd"] > 1.5 else "ordinary"
    print("-- classes of the accuracy statement; in 2x, 3x, 5x: share of fluids; low, high: by more than 2 on average")
    for c in ("ordinary", "broad", "extrapolated", "heavy, API < 20"):
        rows = [x for x in main_rows if cls(x) == c]
        for k in KEYS:
            print(f"  {c:16s} n {len(rows):3d} {k}: {shares(rows, k)}")
    changed = [x for x in main_rows if (141.5 / x["sg"] - 131.5 < 20) != (api_of(x["r"]) < 20)]
    print(f"API class of the engine's pseudo-components differs from the whole crude's: {len(changed)} of {len(main_rows)}",
          [(x["r"]["id"], round(api_of(x["r"]), 2), round(141.5 / x["sg"] - 131.5, 2)) for x in changed])
    ruled = [x for x in main_rows if 141.5 / x["sg"] - 131.5 >= 20]
    print(line("engine API 20 and above (the default's scope)", ruled))
    print(line("engine API below 20 (refused by default)", [x for x in main_rows if 141.5 / x["sg"] - 131.5 < 20]))
    rng, n = random.Random(1), 10000
    wins = collections.Counter()
    for _ in range(n):
        draw = [rng.choice(ruled) for _ in ruled]
        r = {k: sum(x[k][0] ** 2 for x in draw) for k in KEYS}
        wins["cs better than l04"] += r["cs"] < r["l04"]
        wins["p24 better than l04"] += r["p24"] < r["l04"]
    print("resampled", n, "times, engine API 20 and above:", {k: f"{100 * v / n:.1f} %" for k, v in wins.items()})
    print("-- Watson K of the pseudo-components: fluids low by more than 2 on average")
    for lo, hi in ((0, 11.2), (11.2, 11.5), (11.5, 99)):
        rows = [x for x in main_rows if lo <= x["kw"] < hi]
        print(f"  {lo} to {hi}: n {len(rows)}", {k: sum(x[k][1] < -math.log(2) for x in rows) for k in KEYS})
    cold = scores(fluids, scored, "AB", cool)
    for name, d in (("15 to 30 C, ASTM D2887 (residue not in curve)", True), ("15 to 30 C, all others", False)):
        print(line(name, [x for x in cold if ("D2887" in x["r"]["method"]) == d]))
    print(line("all with any part, 30 C and above", scores(fluids, scored, "AB", warm, heavy_only=False)))


if __name__ == "__main__":
    main()
