#!/usr/bin/env python3
"""Molar masses of the 18 Q12 compounds from their formulas (DATA_SOURCES section 3: class A, computed from the
formula), for docs/Q12_CHECKLIST.md. Not part of the engine; the compounds enter the database only with Tc, Pc and
the acentric factor as well (D36).

Formula: NASA thermo.inp's (via data/components.csv) where it has the compound, else Wikidata's 'chemical formula'
(P274, CC0) on the item that carries the compound's CAS number, recorded with the item: Wikidata identifies the
formula only (owner's ruling, D78). Atomic weights: the IUPAC abridged standard atomic weights, CIAAW 2024
(data/atomic_weights/ciaaw-abridged-2024.csv), as the build uses since D78. The formula mass is the build's own
dq_checks.formula_mass.

Run from the repository root:  python3 -I data/tools/q12_molar_mass.py   (needs query.wikidata.org)
Writes data/q12_molar_mass.csv.
"""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

TOOLS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(TOOLS))
sys.path.insert(0, TOOLS)
import dq_checks  # noqa: E402  (the build's own formula parser)

SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def wikidata_formulas(cas_list):
    values = " ".join(f'"{c}"' for c in cas_list)
    q = f"""SELECT ?cas ?item ?formula WHERE {{
  VALUES ?cas {{ {values} }}
  ?prop rdfs:label "CAS Registry Number"@en ; wikibase:directClaim ?direct .
  ?item ?direct ?cas ; wdt:P274 ?formula .
}}"""
    url = "https://query.wikidata.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
    req = urllib.request.Request(url, headers={"User-Agent": "flowstead-engine-data-tools/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = json.loads(r.read().decode("utf-8"))
    out = {}
    for b in data["results"]["bindings"]:
        out.setdefault(b["cas"]["value"], set()).add((b["item"]["value"], b["formula"]["value"].translate(SUB)))
    time.sleep(1.0)
    return out


def main():
    rows = list(csv.DictReader(open(os.path.join(ROOT, "data", "components.csv"), encoding="utf-8")))
    missing = [r for r in rows if not r["tc_K"]]
    weights = {r["symbol"]: float(r["abridged_standard_atomic_weight"]) for r in csv.DictReader(
        open(os.path.join(ROOT, "data", "atomic_weights", "ciaaw-abridged-2024.csv"), encoding="utf-8"))}
    wd = wikidata_formulas([r["cas"] for r in missing])
    out = []
    for r in missing:
        if r["formula"]:
            formula, src = r["formula"], r["formula_source"]
        else:
            found = sorted(wd.get(r["cas"], set()))
            formulas = {f for _, f in found}
            if len(formulas) != 1:
                formula, src = "", f"none: Wikidata gives {sorted(formulas) or 'no formula'} for CAS {r['cas']}"
            else:
                formula = formulas.pop()
                src = "Wikidata " + ", ".join(i for i, _ in found) + " (P274, chemical formula; CC0), by CAS " + r["cas"]
        mw = dq_checks.formula_mass(formula, weights) if formula else None
        out.append({
            "name": r["name"], "cas": r["cas"], "formula": formula, "formula_source": src,
            "mw_kg_per_kmol": "" if mw is None else f"{mw:.4f}",
            "mw_source": "" if mw is None else "computed from the formula with the IUPAC abridged standard atomic "
                                               "weights (CIAAW 2024)",
        })
    path = os.path.join(ROOT, "data", "q12_molar_mass.csv")
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for o in out:
        print(f"{o['name']:24s} {o['formula']:10s} {o['mw_kg_per_kmol']:>10s}  {o['formula_source'][:70]}")


if __name__ == "__main__":
    main()
