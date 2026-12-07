"""D131: the owner's rulings on D130's open questions, applied with the engine.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Standard library only; uses `fit_water_pairs.py` (the engine binary `eval-water-pairs` must be built). Run from the
repository root:
    python validation/literature/water-pairs/review_d131.py [--out d131_results.json]

Rule 2 (owner, 2026-11-19): a hydrocarbon or gas pair that failed D130 only through the 2 x fit factor, i.e. some
form tried in D130 meets the absolute limit (out-of-sample AAD <= 20 % SDS-81, <= 10 % gases, every point solved),
adopts that fitted value if it also beats the currently shipped value on the same out-of-sample set. The form is
chosen as in D130: the constant if it meets the absolute limit, otherwise, of the two-parameter forms that meet it,
the lower fit objective. Label "tested; below the 2x standard (D130)".
Rule 3: ethanol, MEA, MDEA adopt their D130 constants; this script checks that they beat k = 0 on every measure
(fit-set bubble P and y, out-of-sample bubble T and y) and that k = 0 does not.
"""

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_water_pairs as F  # noqa: E402

SHIPPED = {"Carbon dioxide": (0.1896, 0.0, 0.0), "N-octane": (0.5, 0.0, 0.0), "N-decane": (0.5, 0.0, 0.0),
           "m-Xylene": (0.5, 0.0, 0.0), "N-pentane": (0.5, 0.0, 0.0)}
POLAR = ("Ethanol", "Monoethanolamine", "Methyl diethanolamine")


def main():
    out_path = None
    if "--out" in sys.argv:
        out_path = sys.argv[sys.argv.index("--out") + 1]
    with open(os.path.join(F.HERE, "fit_results.json"), encoding="utf-8") as f:
        d130 = json.load(f)["pairs"]
    pts = F.load()
    eng = F.Engine(pts)
    res = {"rule2": {}, "rule3": {}}
    for pair, r in d130.items():
        if r.get("adopted") or pair in F.POLAR or r.get("split") != "fit/oos":
            continue
        oos = [p for p in pts if p["pair"] == pair and p["role"] == "oos"]
        cap = F.limits(pair)
        meeting = [t for t in r["tried"] if t["k"] is not None and t["oos"]["solved"] == t["oos"]["n"]
                   and t["oos"]["aad"] <= cap]
        const = [t for t in meeting if t["form"] == "const"]
        chosen = const[0] if const else (min(meeting, key=lambda t: t["obj"]) if meeting else None)
        shipped = SHIPPED[pair]
        ms = eng.run(pair, [shipped])[0]
        s_oos = F.stats(oos, ms)
        entry = {"cap": cap, "shipped": list(shipped), "shipped_oos": s_oos,
                 "tried": [{"form": t["form"], "k": t["k"], "fit_aad": t["fit"]["aad"], "oos_aad": t["oos"]["aad"]}
                           for t in r["tried"] if t["k"] is not None]}
        if chosen is None:
            entry.update({"adopt": False, "why": f"no form meets the absolute limit {cap:.0f} %"})
        else:
            beats = chosen["oos"]["aad"] < s_oos["aad"]
            entry.update({"chosen": {"form": chosen["form"], "k": chosen["k"], "fit": chosen["fit"],
                                     "oos": chosen["oos"]},
                          "adopt": beats,
                          "why": (f"{chosen['form']} out-of-sample {chosen['oos']['aad']:.2f} % <= {cap:.0f} %; "
                                  f"shipped {s_oos['aad']:.2f} % on the same set")})
        res["rule2"][pair] = entry
    for pair in POLAR:
        k = tuple(d130[pair]["tried"][0]["k"])
        fit_all = [p for p in pts if p["pair"] == pair and p["role"] == "fit"]
        oos = [p for p in pts if p["pair"] == pair and p["role"] == "oos"]
        m0, mk = eng.run(pair, [(0.0, 0.0, 0.0), k])
        e = {"k": list(k)}
        for name, model in (("k0", m0), ("fitted", mk)):
            e[name] = {"fit": F.by_kind(fit_all, model), "oos": F.by_kind(oos, model)}
        better = all(e["fitted"][g][kind]["aad"] < e["k0"][g][kind]["aad"]
                     and e["fitted"][g][kind]["solved"] >= e["k0"][g][kind]["solved"]
                     for g in ("fit", "oos") for kind in e["fitted"][g])
        e["beats_k0_on_every_measure"] = better
        res["rule3"][pair] = e
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(res, f, indent=1)
    for pair, e in res["rule2"].items():
        print(f"rule 2 {pair:16s} adopt={e['adopt']} "
              f"{e.get('chosen', {}).get('form', '-')} {e.get('chosen', {}).get('k', '')} [{e['why']}]")
    for pair, e in res["rule3"].items():
        line = "; ".join(
            f"{g} {kind} {e['k0'][g][kind]['aad']:.3g} -> {e['fitted'][g][kind]['aad']:.3g}"
            for g in ("fit", "oos") for kind in e["fitted"][g])
        print(f"rule 3 {pair:22s} k {e['k'][0]:+.4f} beats k=0 on every measure: "
              f"{e['beats_k0_on_every_measure']} ({line})")


if __name__ == "__main__":
    main()
