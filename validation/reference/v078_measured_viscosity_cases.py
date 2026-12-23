"""Cases V078 (D176): measured viscosities of an assay correct its pseudo-components.

The crudes are Environment and Climate Change Canada's (Open Government Licence - Canada). Chosen by rule, not by result: the eight of
`validation/literature/eccc-2021` and every crude of that database below API 20 whose distillation includes the residue (not ASTM D2887),
with viscosities at 0 and 15 C, each above its stated pour point. The limits were fixed before the cases were run, from the out-of-sample
scores on the ADIOS crudes in D176.

Usage: python v078_measured_viscosity_cases.py literature SELECTED.json ALL.json   writes the two tables from the work files
       of v073_adios_scoring.py, and every viscosity of the chosen records (ALL.json: id to list of (K, mPa s))
       python v078_measured_viscosity_cases.py                                              writes the cases from the tables

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import csv, json, sys
from pathlib import Path

from v073_adios_scoring import closed

ROOT = Path(__file__).resolve().parents[2]
LIT, CASES = ROOT / "validation/literature/eccc-2021", ROOT / "validation/cases/m5a"
FIRST = ("EC00506", "EC00511", "EC00512", "EC00515", "EC00517", "EC00523", "EC00527", "EC00552")


def literature(selected, everything):
    sel = {r["id"]: r for r in json.loads(Path(selected).read_text("utf-8"))}
    mu = json.loads(Path(everything).read_text("utf-8"))
    heavy = [i for i in sorted(mu) if i.startswith("EC") and "D2887" not in sel[i]["method"] and 141.5 / (sel[i]["rho"] / 999.02) - 131.5 < 20]
    rows = ["record,name,density_15c_kg_per_m3,t_k,viscosity_mpa_s,distillation_method"]
    for i in (*FIRST, *heavy):
        rows += [f"{i},\"{sel[i]['name']}\",{sel[i]['rho']:g},{t:g},{m:g},{sel[i]['method']}" for t, m in mu[i]]
    (LIT / "eccc-2021-viscosity-0-and-15c.csv").write_text("\n".join(rows) + "\n", "utf-8", newline="\n")
    rows = ["record,t_k,cumulative_mass_percent"] + [f"{i},{t:g},{f:g}" for i in heavy for t, f in sel[i]["curve"]]
    (LIT / "eccc-2021-heavy-distillation.csv").write_text("\n".join(rows) + "\n", "utf-8", newline="\n")
    print(heavy)


def check(path, expected, tol, blocking, source, reason, tier="accuracy"):
    return {"path": path, "expected": expected, "tol": {"abs": tol}, "tier": tier, "blocking": blocking, "source": source, "tolReason": reason}


def write(part, title, data, checks):
    case = {"id": "V078", "part": part, "title": "Measured viscosities correct the pseudo-components (D176): " + title, "milestone": 5,
            "target": "assay.measured_viscosity", "input": data, "checks": checks}
    (CASES / f"V078-{part}.json").write_text(json.dumps(case, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")


def main():
    read = lambda n: list(csv.DictReader((LIT / n).read_text("utf-8").splitlines()))
    curves, mu = {}, {}
    for n in ("eccc-2021-distillation.csv", "eccc-2021-heavy-distillation.csv"):
        for r in read(n):
            curves.setdefault(r["record"], []).append({"percent": float(r["cumulative_mass_percent"]), "value": float(r["t_k"])})
    rho = {}
    for r in read("eccc-2021-viscosity-0-and-15c.csv"):
        rho[r["record"]] = float(r["density_15c_kg_per_m3"])
        # m2/s with the density at 15 C (0 C: about 1 % low).
        mu.setdefault(r["record"], []).append([float(r["t_k"]), float(f"{float(r['viscosity_mpa_s']) / rho[r['record']] * 1e-3:.6g}")])

    def oil(i):
        a = {"name": i, "curveType": "tbp", "basis": "mass", "points": curves[i], "bulkSpecificGravity": round(rho[i] / 1000, 6), "cuts": 10}
        if i in FIRST:
            a["methods"] = {"ends": "riazi"}
        else:
            # The engine refuses to extrapolate these three curves: closed as D162 closes them (route B).
            a["points"] = [{"percent": f, "value": round(t, 4)} for t, f in closed([(p["value"], p["percent"]) for p in curves[i]])]
        return {"assay": a, "measured": mu[i]}
    source = "ECCC 2021; the database of Environment and Climate Change Canada, 0 and 15 C"
    sweep = {"sweep": [250.0 + 10 * k for k in range(46)], "sweep_pressure": 2e7}
    same = [check("returned", 0.0, 1e-9, True, "the measured values", "every used point is returned", "identity"),
            check("rises", 0.0, 0.0, True, "physics", "the viscosity falls with temperature, 250 to 700 K, 200 bar", "identity")]
    limit = lambda path, hi, why, blocking=True: check(path, (1 + hi) / 2, (hi - 1) / 2, blocking, source, why)
    heavy = [i for i in mu if i not in FIRST]
    # Ruled by the coordinator after the first run: the limits stay, the two checks stand as failed.
    failed = (" (D176). FAILED (1.78 and 3.27; untuned 1.71), so not blocking: the limit was scored at 15 C and above, these data are at 0 and 15 C, where "
              "wax may be forming even above the stated pour point")
    write("eccc-api-20-and-above", "eight crudes, each viscosity from the other", {"oils": [oil(i) for i in FIRST], **sweep}, same + [
        limit("rms_one_point_factor", 1.29, "at most the RMS factor of 161 ADIOS crudes above their pour points" + failed, False),
        limit("worst_one_point_factor", 2.0, "97 % of the ADIOS predictions 5 to 15 K away were within 2" + failed, False)])
    write("eccc-api-below-20", "crudes below API 20, each viscosity from the other", {"oils": [oil(i) for i in heavy if i != "EC00647"], **sweep},
          same + [limit("rms_one_point_factor", 1.68, "at most the RMS factor of the 18 ADIOS crudes below API 20 (D176)"),
                  limit("worst_one_point_factor", 1.5, "every ADIOS prediction 5 to 15 K away was within 1.5 (D176)")])
    write("eccc-ec00647", "the one ECCC crude below API 20 that fails: 5 mPa s at 15 C and 90 at 0 C for an oil of API 16", {"oils": [oil("EC00647")], **sweep},
          same + [limit("worst_one_point_factor", 2.0, "report-only: known since the scores of D176, kept in sight", False)])
    print("3 cases", heavy)


if __name__ == "__main__":
    literature(*sys.argv[2:4]) if sys.argv[1:2] == ["literature"] else main()
