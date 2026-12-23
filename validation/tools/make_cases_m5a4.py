#!/usr/bin/env python3
"""Validation case files V068, characterised fluids in use (task M5A-4, D156), and V072 (D159).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Fluids: the gas condensate of Pedersen, Christensen and Shaikh (2024) [PCS24] Table 5.4 (p. 131), SRK and PR,
unlumped (C_max 80) and lumped into three C7+ groups (the V066 lumping); the Hondo Monterey crude of Riazi (2005)
Table 4.3 (V069) as an `assay` fluid, PR. Each fluid is characterised through the API and carried into a flowsheet
as `hypotheticals` (D156 Q-G1).

The lumped-against-unlumped band is set first, on the V067 gas (Table 5.11) and oil (Table 3.6), and ruled by the
coordinator (D156 Q-G5); only then is Table 5.4 run against it (out of sample for the band).

Run from the repository root: python3 -I validation/tools/make_cases_m5a4.py
"""
import csv
import json
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5a")
FLUIDS = os.path.join(ROOT, "validation", "fluids")
BOOK = "Pedersen, Christensen and Shaikh (2024)"

DB = {"N2": "nitrogen", "CO2": "carbon dioxide", "C1": "methane", "C2": "ethane", "C3": "propane",
      "iC4": "isobutane", "nC4": "n-butane", "iC5": "isopentane", "nC5": "n-pentane", "C6": "n-hexane"}

# The lumped-against-unlumped band (D156 Q-G5): None until the coordinator rules it from the V067 measurement.
BAND = None


def rows(name):
    with open(os.path.join(FLUIDS, name), encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def reservoir_fluid(table, name):
    """A `characterizeFluid` fluid from validation/fluids/<table>."""
    defined, scns, plus = [], [], None
    for r in rows(table):
        c = r["component"]
        if c in DB:
            defined.append({"compound": DB[c], "amount": float(r["mol_percent"])})
            continue
        e = {"carbonNumber": int(c[1:].rstrip("+")), "amount": float(r["mol_percent"]),
             "molecularWeight": float(r["molar_mass_g_per_mol"]),
             "density15c": round(float(r["density_g_per_cm3_15C"]) * 1000.0, 6)}
        if c.endswith("+"):
            plus = e
        else:
            scns.append(e)
    return {"name": name, "defined": defined, "carbonNumbers": scns, "plus": plus}


def characterize(table, name, package, groups=None):
    req = {"propertyPackage": package, "fluids": [reservoir_fluid(table, name)]}
    if groups is not None:
        req["groups"] = groups
    return {"characterizeFluid": req}


def hondo():
    """Hondo Monterey, Riazi (2005) Table 4.3, from the V069 case: TBP by volume, closed at 1500 F."""
    return crude_assay("Hondo Monterey")


def crude_assay(name, cuts=10):
    """A closed crude of Riazi (2005) Table 4.3, from the V069 case: TBP by volume."""
    with open(os.path.join(ROOT, "validation", "cases", "m5a", "V069-table-4.3-crude-assays.json"), encoding="utf-8") as fh:
        crude = next(c for c in json.load(fh)["input"]["crudes"] if c["name"] == name)
    total = sum(crude["yields"])
    points, cum = [{"percent": 0.0, "value": crude["startK"]}], 0.0
    for t, y in zip(crude["endsK"], crude["yields"]):
        cum += y
        points.append({"percent": 100.0 * cum / total, "value": t})
    points[-1]["percent"] = 100.0
    return {"assay": {"name": name, "curveType": "tbp", "basis": "volume", "points": points,
                      "bulkSpecificGravity": crude["bulkSg"], "cuts": cuts}}


def v064_blend():
    src = "D156 Q-G7, Q-G8 (blending), on Riazi (2005) Table 4.3 (V069)"
    strip = lambda r: {k: v for k, v in r["assay"].items() if k != "cuts"}
    checks = [
        check("one.max_rel", 0.0, {"abs": 0.0}, src, "a blend of one assay at fraction 1 is that assay, bit for bit"),
    ]
    for basis in ("volume", "mass", "mole"):
        checks.append(check(f"self.{basis}.max_rel", 0.0, {"abs": 1e-12}, src,
                            "an assay blended half and half with itself is the assay within round-off"))
    for basis in ("volume", "mass", "mole"):
        k = f"pair.{basis}"
        checks += [
            check(f"{k}.vol_sum_dev", 0.0, {"abs": 1e-13}, src, "the cuts' volume fractions sum to 1 (round-off)"),
            check(f"{k}.mole_sum_dev", 0.0, {"abs": 1e-13}, src, "the cuts' mole fractions sum to 1 (round-off)"),
            check(f"{k}.sg_rel", 0.0, {"abs": 1e-4 if basis == "mole" else 1e-12}, src,
                  "bulk SG is the mass-over-volume blend of the two assays' (on the mole basis the masses follow "
                  "each assay's MW, which depends on its cutting: 1e-4)" if basis == "mole" else
                  "bulk SG is the mass-over-volume blend of the two assays' (round-off)"),
            check(f"{k}.mw_self_rel", 0.0, {"abs": 1e-12}, src, "bulk MW is the mole average of its own cuts"),
            check(f"{k}.tb_order", 0.0, {"abs": 0.0}, src, "cut NBPs rise and lie inside their slices"),
            report(f"{k}.mw_alone_rel", src, "report-only: a cut's MW depends on where it is cut"),
        ]
    write("V064-blend-table-4.3.json", {
        "id": "V064",
        "part": "blend identities",
        "title": "Assay blending on two closed crudes of Riazi (2005) Table 4.3 (Arabian Light, Hondo Monterey): a "
                 "blend of one, a blend with itself, and the two blended on the volume, mass and mole bases",
        "milestone": 5,
        "target": "fluids.blend",
        "input": {"a": strip(crude_assay("Arabian Light")), "b": strip(crude_assay("Hondo Monterey")), "cuts": 10,
                  "fractions": [["volume", 0.6], ["mass", 0.35], ["mole", 0.5]]},
        "checks": checks,
    })


def check(path, expected, tol, source, reason, tier="identity", blocking=True):
    c = {"path": path, "expected": expected, "tol": tol, "tier": tier, "blocking": blocking, "source": source,
         "tolReason": reason}
    return c


def report(path, source, reason="report-only (D156 Q-G5, Q-G6)", expected=0.0, tol=None):
    """A report-only value: no band is claimed (a label of 1e12, above any pressure in Pa, so that the value is
    printed, never judged)."""
    return check(path, expected, tol or {"abs": 1e12}, source, reason + "; no band", tier="black-box", blocking=False)


def write(name, case):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")


ID_SRC = "D156 Q-G5 (a): identities, ruled before the run"
CONDENSATE_STATES = [[250.0, 5.0e6], [300.0, 1.0e7], [330.0, 2.0e7], [380.0, 3.0e7], [300.0, 4.0e7],
                     [420.0, 5.0e6], [280.0, 1.0e5], [350.0, 2.5e7]]
CRUDE_STATES = [[300.0, 1.01325e5], [450.0, 1.01325e5], [600.0, 1.0e6], [700.0, 2.0e5], [500.0, 5.0e6],
                [650.0, 1.01325e5]]


D161 = "D161 (the coordinator's rulings, 2026-12-22)"


def identity_checks(envelope, open_line=False, critical=True):
    cs = [
        check("max_ph_dt", 0.0, {"abs": 1e-8}, ID_SRC, "PT -> PH round trip: T within 1e-8 K"),
        check("max_ps_dt", 0.0, {"abs": 1e-8}, ID_SRC, "PT -> PS round trip: T within 1e-8 K"),
        check("max_ph_dbeta", 0.0, {"abs": 1e-10}, ID_SRC, "PT -> PH round trip: phase fractions within 1e-10"),
        check("max_ps_dbeta", 0.0, {"abs": 1e-10}, ID_SRC, "PT -> PS round trip: phase fractions within 1e-10"),
    ]
    if envelope and open_line:
        # D156 Q-H1 (a), the coordinator's: the Table 5.4 dew line does not close (real EOS behaviour, proven by the
        # checks below); complete, critical point and cricondenbar are report-only, the saturation identities blocking.
        src = "D156 Q-H1 (a)"
        cs += [
            check("max_incipient_tm", 0.0, {"abs": 1e-9}, ID_SRC,
                  "each envelope point is a saturation point: tm of the incipient phase within 1e-9"),
            check("min_stability_tm", 0.0, {"abs": 1e-10}, ID_SRC,
                  "stable side: no trial below -1e-10 at the envelope points (a value above 0 passes too)"),
        ]
        for mpa in (10, 100, 1000):
            k = f"dew[{mpa}]"
            cs += [
                check(f"{k}.stable_hi", 1.0, {"abs": 0.0}, src,
                      "open dew line: the feed is stable 0.05 K above the traced dew point (stability test)"),
                check(f"{k}.stable_lo", 0.0, {"abs": 0.0}, src,
                      "open dew line: the feed is unstable 0.05 K below the traced dew point (stability test)"),
                check(f"{k}.dt_flash", 0.0, {"abs": 1e-6}, src,
                      "open dew line: an independent P-VF flash finds the dew point within 1e-6 K of the trace"),
            ]
        for p in ("complete", "ends_at_p_max", "low_end.t", "low_end.p", "dew[10].t", "dew[100].t", "dew[1000].t",
                  "dew[1000].p"):
            cs.append(report(p, src))
    elif envelope:
        cs.append(check("complete", 1.0, {"abs": 0.0}, ID_SRC, "the envelope comes back to p_min"))
        cs += [
            check("max_incipient_tm", 0.0, {"abs": 1e-9}, ID_SRC,
                  "each envelope point is a saturation point: tm of the incipient phase within 1e-9"),
            check("min_stability_tm", 0.0, {"abs": 1e-10}, ID_SRC,
                  "stable side: no trial below -1e-10 at the envelope points (a value above 0 passes too)"),
        ]
    if envelope and not open_line and critical:
        cs += [
            check("d_critical.t", 0.0, {"abs": 0.05}, ID_SRC,
                  "the envelope's critical point against Heidemann-Khalil, the V026 tolerance (0.05 K)"),
            check("d_critical.p", 0.0, {"abs": 500.0}, D161,
                  "the envelope's critical point against Heidemann-Khalil, the V026 tolerance (0.5 kPa)"),
            check("critical.heidemann_khalil", 1.0, {"abs": 0.0}, D161, "the critical point reported is Heidemann-Khalil's"),
            check("d_crossing.t", 0.0, {"abs": 0.05}, D161,
                  "where the traced line crosses against that critical point, V026's 0.05 K"),
            check("d_crossing.p", 0.0, {"abs": 500.0}, D161,
                  "where the traced line crosses against that critical point, V026's 0.5 kPa"),
        ]
    return cs


# D156 Q-H3: every transport case of V068 computed, warned or refused with its reason, measured 2026-12-10 under
# the ruled bounds (the Table 5.4 counts re-measured 2026-12-15 with Pedersen et al.'s k_ij, D156 option (a)) (blocking: a change in any count is a change in behaviour).
# Counts that changed for a reason of their own, stated in the case.
COUNT_REASONS = {
    ("hondo-assay-pr", "warned[thermalConductivity.liquid.chung]"):
        "count, 1 before D164: with its right density (881, not 787 kg/m3) the lighter liquid at 300 K, 1 atm has a reduced "
        "density of 2.705, above the 2.5 of Chung et al. 1988, p. 673",
}
TRANSPORT_COUNTS = {
    "hondo-assay-pr": {
        "computed[surfaceTension.liquid.macleodSugden]": 5.0,
        "computed[thermalConductivity.liquid.chung]": 7.0,
        "computed[thermalConductivity.liquid.pedersenCs]": 2.0,
        "computed[thermalConductivity.vapour.chung]": 4.0,
        "computed[thermalConductivity.vapour.pedersenCs]": 4.0,
        "computed[viscosity.liquid.lbc]": 7.0,
        "computed[viscosity.liquid.pedersenCs]": 3.0,
        "computed[viscosity.vapour.chung]": 4.0,
        "computed[viscosity.vapour.leeGonzalezEakin]": 4.0,
        "n_states": 6.0,
        "non_positive": 0.0,
        "reason[surfaceTension.liquid.macleodSugden.notApplicable]": 2.0,
        "reason[thermalConductivity.liquid.pedersenCs.outOfRange]": 5.0,
        "reason[thermalConductivity.liquid.riceTeja.outOfRange]": 7.0,
        "reason[viscosity.liquid.pedersenCs.outOfRange]": 4.0,
        "refused[surfaceTension.liquid.macleodSugden]": 2.0,
        "refused[thermalConductivity.liquid.pedersenCs]": 5.0,
        "refused[thermalConductivity.liquid.riceTeja]": 7.0,
        "refused[viscosity.liquid.pedersenCs]": 4.0,
        "warned[thermalConductivity.liquid.chung]": 2.0,  # 1 before D164, see COUNT_REASONS
        "warned[thermalConductivity.liquid.pedersenCs]": 2.0,
        "warned[viscosity.liquid.lbc]": 5.0,
        "warned[viscosity.vapour.leeGonzalezEakin]": 4.0
    },
    "table-5.4-pr-lumped": {
        "computed[surfaceTension.liquid.macleodSugden]": 7.0,
        "computed[thermalConductivity.liquid.chung]": 11.0,
        "computed[thermalConductivity.liquid.pedersenCs]": 10.0,
        "computed[thermalConductivity.vapour.chung]": 4.0,
        "computed[thermalConductivity.vapour.pedersenCs]": 4.0,
        "computed[viscosity.liquid.lbc]": 11.0,
        "computed[viscosity.liquid.pedersenCs]": 10.0,
        "computed[viscosity.vapour.chung]": 4.0,
        "computed[viscosity.vapour.leeGonzalezEakin]": 4.0,
        "n_states": 8.0,
        "non_positive": 0.0,
        "reason[surfaceTension.liquid.macleodSugden.notApplicable]": 4.0,
        "reason[thermalConductivity.liquid.pedersenCs.outOfRange]": 1.0,
        "reason[thermalConductivity.liquid.riceTeja.outOfRange]": 11.0,
        "reason[viscosity.liquid.pedersenCs.outOfRange]": 1.0,
        "refused[surfaceTension.liquid.macleodSugden]": 4.0,
        "refused[thermalConductivity.liquid.pedersenCs]": 1.0,
        "refused[thermalConductivity.liquid.riceTeja]": 11.0,
        "refused[viscosity.liquid.pedersenCs]": 1.0,
        "warned[thermalConductivity.liquid.chung]": 2.0,
        "warned[thermalConductivity.liquid.pedersenCs]": 3.0,
        "warned[thermalConductivity.vapour.chung]": 2.0,
        "warned[thermalConductivity.vapour.pedersenCs]": 2.0,
        "warned[viscosity.liquid.lbc]": 3.0,
        "warned[viscosity.vapour.leeGonzalezEakin]": 3.0,
    },
    "table-5.4-srk-c80": {
        "computed[surfaceTension.liquid.macleodSugden]": 8.0,
        "computed[thermalConductivity.liquid.chung]": 12.0,
        "computed[thermalConductivity.liquid.pedersenCs]": 11.0,
        "computed[thermalConductivity.vapour.chung]": 4.0,
        "computed[thermalConductivity.vapour.pedersenCs]": 4.0,
        "computed[viscosity.liquid.lbc]": 12.0,
        "computed[viscosity.liquid.pedersenCs]": 11.0,
        "computed[viscosity.vapour.chung]": 4.0,
        "computed[viscosity.vapour.leeGonzalezEakin]": 4.0,
        "n_states": 8.0,
        "non_positive": 0.0,
        "reason[surfaceTension.liquid.macleodSugden.notApplicable]": 4.0,
        "reason[thermalConductivity.liquid.pedersenCs.outOfRange]": 1.0,
        "reason[thermalConductivity.liquid.riceTeja.outOfRange]": 12.0,
        "reason[viscosity.liquid.pedersenCs.outOfRange]": 1.0,
        "refused[surfaceTension.liquid.macleodSugden]": 4.0,
        "refused[thermalConductivity.liquid.pedersenCs]": 1.0,
        "refused[thermalConductivity.liquid.riceTeja]": 12.0,
        "refused[viscosity.liquid.pedersenCs]": 1.0,
        "warned[thermalConductivity.liquid.chung]": 2.0,
        "warned[thermalConductivity.liquid.pedersenCs]": 3.0,
        "warned[thermalConductivity.vapour.chung]": 2.0,
        "warned[thermalConductivity.vapour.pedersenCs]": 2.0,
        "warned[viscosity.liquid.lbc]": 3.0,
        "warned[viscosity.vapour.leeGonzalezEakin]": 3.0,
    }
}


def v068():
    t54 = "pedersen-2024-table-5.4.csv"
    for package in ("srk", "pr"):
        for groups in (None, 3):
            lump = "unlumped" if groups is None else "three groups"
            write(f"V068-identities-table-5.4-{package}-{'c80' if groups is None else 'lumped'}.json", {
                "id": "V068",
                "part": f"identities, Table 5.4 condensate, {package.upper()}, {lump}",
                "title": f"The gas condensate of {BOOK} Table 5.4 through characterizeFluid and a flowsheet "
                         f"({package.upper()}, {lump}): PT -> PH -> PS round trips, the phase envelope as "
                         "saturation points, the critical point",
                "milestone": 5,
                "target": "fluids.identities",
                # With Pedersen et al.'s k_ij (D156, option (a)) the Table 5.4 envelopes close; points inside the three-phase region the tracer
                # flags are counted, not tested.
                "input": {"fluid": characterize(t54, "table-5.4", package, groups), "package": package,
                          "states": CONDENSATE_STATES, "envelope": True, "stabilityStride": 5},
                "checks": identity_checks(True, critical=(package, groups) != ("srk", None))
                          + [report("n_three_phase", "D156"), report("cricondenbar.p", "D156"),
                             report("cricondentherm.t", "D156"),
                             check("cricondenbar.unstable_above", 0.0, {"abs": 0.0}, "D156 (k_ij (a)), the coordinator's",
                                   "the cricondenbar is the top of the two-phase region: the feed is stable 0.1 % above it"),
                             check("cricondenbar.unstable_below", 1.0, {"abs": 0.0}, "D156 (k_ij (a)), the coordinator's",
                                   "the feed is unstable 0.1 % below the cricondenbar pressure, at its temperature")],
            })
    crude_src = "Riazi (2005) Table 4.3 (V069), D156 Q-G5 (a)"
    checks = identity_checks(True) + [
        check("basis_d_duty", 0.0, {"abs": 1e-9}, "D150 Q-A17 on assay cuts (D156)",
              "a heater's duty is the same on the formation and IdealGas298 bases (pseudo hf = s0 = 0), J/mol"),
        check("basis_d_split", 0.0, {"abs": 0.0}, "D150 Q-A17 on assay cuts (D156)",
              "the outlet's phase split does not depend on the enthalpy basis"),
    ]
    for p in ("cricondentherm.t", "cricondenbar.p", "critical.t", "critical.p", "heater_duty"):
        checks.append(report(p, crude_src))
    write("V068-identities-hondo-assay-pr.json", {
        "id": "V068",
        "part": "identities, Hondo Monterey assay, PR",
        "title": "The Hondo Monterey crude (Riazi 2005 Table 4.3) through assay and a flowsheet (PR): round trips, "
                 "envelope, critical point, and the Q-A17 basis identity on assay cuts",
        "milestone": 5,
        "target": "fluids.identities",
        "input": {"fluid": hondo(), "package": "pr", "states": CRUDE_STATES, "envelope": True,
                  "stabilityStride": 5, "basisHeater": [350.0, 650.0, 2.0e5]},
        "checks": checks,
    })

    # Transport (D156 Q-G6 (a)): counts per property, phase kind and method, refusals by reason.
    tsrc = "D156 Q-G6 (a)"
    for label, fluid_src, package, states in (
            ("table-5.4-srk-c80", characterize(t54, "table-5.4", "srk"), "srk", CONDENSATE_STATES),
            ("table-5.4-pr-lumped", characterize(t54, "table-5.4", "pr", 3), "pr", CONDENSATE_STATES),
            ("hondo-assay-pr", hondo(), "pr", CRUDE_STATES)):
        write(f"V068-transport-{label}.json", {
            "id": "V068",
            "part": f"transport, {label}",
            "title": f"Transport properties of the characterised fluid ({label}) through api.solve with every method: "
                     "computed and refused counts by property, phase and method, refusal reasons",
            "milestone": 5,
            "target": "fluids.transport",
            "input": {"fluid": fluid_src, "package": package, "states": states},
            "checks": [check("non_positive", 0.0, {"abs": 0.0}, tsrc, "every computed value finite and positive")]
                      + [check(k, v, {"abs": 0.0}, "D156 Q-H3",
                               COUNT_REASONS.get((label, k), "count of computed, warned or refused transport values, "
                                                             "measured under the ruled bounds"))
                         for k, v in sorted(TRANSPORT_COUNTS[label].items()) if k != "non_positive"],
        })

    # The band measurement (D156 Q-G5): report-only, on the V067 fluids.
    band_src = "D156 Q-G5 (a): the V067 fluids, lumped against unlumped, measured before the band is ruled"
    for label, table in (("gas", "pedersen-2024-table-5.11.csv"), ("oil", "pedersen-2024-table-3.6.csv")):
        for package in ("srk", "pr"):
            write(f"V068-lumping-v067-{label}-{package}.json", {
                "id": "V068",
                "part": f"lumping band measurement, V067 {label}, {package.upper()}",
                "title": f"The V067 {label} lumped into three against unlumped ({package.upper()}): saturation "
                         "pressures at fixed T, cricondentherm, cricondenbar, critical point",
                "milestone": 5,
                "target": "fluids.lumping",
                "input": {"unlumped": characterize(table, label, package),
                          "lumped": characterize(table, label, package, 3), "package": package},
                "checks": [report(p, band_src, "report-only: sets the band (D156 Q-G5)") for p in
                           ("max_dt", "n_compared_t", "n_mismatch_t", "max_rel_dp", "n_compared", "n_mismatch",
                            "d_cricondentherm")
                           # With Pedersen et al.'s k_ij (D156) the V067 gas lines close (cricondenbar); no critical
                           # point.
                           + ("rel_d_cricondenbar", "hot_bracket.max_dt_interp")
                           + (("d_critical.t", "rel_d_critical.p") if label == "oil" else ())]
                          + band_checks(label, package)
                          + [check("hot_bracket.n", 20.0, {"abs": 0.0}, "D156 (the coordinator's)",
                                   "a hot-branch dew point at each of the ten window pressures, on both lines"),
                             check("hot_bracket.n_fail", 0.0, {"abs": 0.0}, "D156 (the coordinator's)",
                                   "each hot-branch dew point (independent P-VF flash) is the model's: the feed is stable "
                                   "0.05 K above it and unstable (tm < -1e-7) 0.05 K below it")],
            })


# D156 Q-H2 band (the coordinator's ruling under the owner's delegation, 2026-12-15): measured 2026-12-15 on
# flash-refined saturation temperatures with Pedersen et al.'s k_ij; band = 1.5 x the measured max, rounded up to
# 0.01 K. (cold max, hot max, cold included, cold excluded as three-phase).
BAND = {
    ("gas", "pr"): (7.3500440153894715, 82.28179483434081, 8, 2),  # excluded 1 -> 2: D159
    ("gas", "srk"): (6.416708843774302, 62.63247179295058, 9, 1),
    ("oil", "pr"): (9.958764722747674, 30.327080385956492, 7, 3),
    ("oil", "srk"): (10.82333838871773, 42.103268912481894, 10, 0),
}
BAND_SRC = "D156 Q-H2 band (the coordinator's, under the owner's delegation 2026-12-15)"


def band_checks(label, package):
    cold, hot, n_inc, n_exc = BAND[(label, package)]
    up = lambda v: math.ceil(1.5 * v * 100.0) / 100.0
    return [
        check("band.cold.max_dt", 0.0, {"abs": up(cold)}, BAND_SRC,
              f"lumping accuracy, cold or bubble branch: |T_lumped - T_unlumped| on flash-refined saturation points, "
              f"1.5 x the measured max {cold:.2f} K; points flagged three-phase (metastable VLE boundaries) excluded",
              tier="accuracy"),
        check("band.hot.max_dt", 0.0, {"abs": up(hot)}, BAND_SRC,
              f"regression lock, hot dew branch: the measured lumping effect on the dew side at low pressure, not an "
              f"accuracy claim; 1.5 x the measured max {hot:.2f} K", tier="black-box"),
        check("band.cold.n_fail", 0.0, {"abs": 0.0}, BAND_SRC,
              "every included cold point refined and bracketed: the feed's stability changes between T - 0.05 K and "
              "T + 0.05 K (tm < -1e-7 on the unstable side)"),
        check("band.cold.n_included", float(n_inc), {"abs": 0.0}, BAND_SRC,
              "cold points tested (at least 5, else the fluid is reported untested)"),
        check("band.cold.n_excluded", float(n_exc), {"abs": 0.0}, BAND_SRC,
              "cold points on segments flagged three-phase: counted, not tested"),
        check("band.hot.n", 10.0, {"abs": 0.0}, BAND_SRC, "a hot-branch point at each window pressure on both lines"),
        report("band.cold.n_mismatch", BAND_SRC, "report-only: pressures where the lines differ in cold crossings"),
        report("band.cold.n_bisected", BAND_SRC, "report-only: cold points refined by bisecting the stability change "
               "(the flash's nearest saturation point more than 6 K from the crossing)"),
    ]


LIT = os.path.join(ROOT, "validation", "literature")
RD86 = "Riazi and Daubert (1986), Ind. Eng. Chem. Process Des. Dev. 25, 1009-1015"
G10 = ("reproduction of the paper's own statistics on its fitting bank (consistency), not out-of-sample validation "
       "(D156 Q-G10)")


def lit_rows(folder, name):
    with open(os.path.join(LIT, folder, name), encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def v070():
    rows = [{"no": int(r["no"]), "m": float(r["molar_mass"]), "tbF": float(r["tb_f"]), "s": float(r["sg"]),
             "mParam": float(r["m"]), "p": float(r["p_vol_pct"]), "n": float(r["n_vol_pct"]),
             "a": float(r["a_vol_pct"])} for r in lit_rows("riazi-daubert-1986", "riazi-daubert-1986-table-i-light.csv")]
    src = f"{RD86}, Table III (p. 1013), row 'eq 15, 16, 10'"
    tol = ("to the printed digit (0.05 vol %) plus one fraction's share of an average: Table III counts 85 rows, the "
           "print has 84 (no. 65 absent), so an average may move by up to max / 85 = 0.25; " + G10)
    checks = []
    for k, (av, mx) in (("p", (5.3, 16.3)), ("n", (8.6, 20.7))):
        checks.append(check(f"eq15.{k}.av", av, {"abs": 0.25}, src, tol, tier="exact"))
        checks.append(check(f"eq15.{k}.max", mx, {"abs": 0.05}, src, "to the printed digit; " + G10, tier="exact"))
    checks.append(check("eq15.a.av", 5.5, {"abs": 0.25}, src, tol, tier="exact"))
    checks.append(check("eq15.a.max", 14.0, {"abs": 0.05}, src,
                        "to the printed digit; " + G10 + ". Not reproduced: no. 42 (M 214, above the light range) "
                        "gives 23.9, and without it the largest is 14.2 (no. 84); recorded in D156",
                        tier="exact", blocking=False) | {"status": "known-failure"})
    checks.append(check("n_rows", 84.0, {"abs": 0.0}, f"{RD86}, Table I", "the rows as printed", tier="exact"))
    for k in ("p", "n", "a"):
        for s in ("av", "max"):
            checks.append(report(f"pipeline.{k}.{s}", f"{RD86}, Table I",
                                 "report-only (D156 Q-G10): the engine's pipeline, m from Tb and SG ([R05] Eq. 2.115)"))
    checks.append(report("pipeline.count", f"{RD86}, Table I", "report-only: fractions with M <= 200"))
    write("V070-riazi-daubert-1986-table-iii.json", {
        "id": "V070",
        "part": "Table I against Table III",
        "title": "Riazi and Daubert (1986) Eqs. 15, 16, 10 (the engine's [R05] Eqs. 3.77-3.78) on the paper's Table I "
                 "light fractions, against its Table III statistics",
        "milestone": 5,
        "target": "pna.table_iii",
        "input": {"rows": rows},
        "checks": checks,
    })
    ex = "[R05] Example 3.16, p. 126"
    exr = "the printed digits of the worked example (D156 Q-G10)"
    write("V070-r05-example-3.16.json", {
        "id": "V070",
        "part": "[R05] Example 3.16",
        "title": "[R05] section 3.5.1 worked example (Example 3.16): Tb 50.5 C, SG 0.646, M 84.3 through the engine's "
                 "PNA route",
        "milestone": 5,
        "target": "pna.example_3_16",
        "input": {"tb": 323.65, "sg": 0.646, "m": 84.3},
        "checks": [
            check("i", 0.2216, {"abs": 5e-5}, ex, exr, tier="exact"),
            check("n", 1.3616, {"abs": 5e-5}, ex, exr, tier="exact"),
            check("m", -9.562, {"abs": 1e-3}, ex,
                  exr + "; m = M (n - 1.475) is carried from the rounded n, so one unit of the last printed digit "
                  "(the engine gives -9.5627 from the unrounded n)", tier="exact"),
            check("xp_raw", 0.96, {"abs": 5e-3}, ex, exr, tier="exact"),
            check("xn_raw", 0.083, {"abs": 5e-4}, ex, exr, tier="exact"),
            check("xa_raw", -0.043, {"abs": 5e-4}, ex, exr + " (printed -4.3 %)", tier="exact"),
            check("xp", 0.92, {"abs": 5e-3}, ex, exr, tier="exact"),
            check("xn", 0.08, {"abs": 5e-3}, ex, exr, tier="exact"),
            check("xa", 0.0, {"abs": 0.0}, ex, exr, tier="exact"),
        ],
    })
    rd80 = []
    for r in lit_rows("riazi-daubert-1980", "riazi-daubert-1980-tables-ii-iii-pna.csv"):
        rd80.append({"m": float(r["molar_mass"]), "tbF": float(r["tb_f"]), "n20": float(r["n20"]),
                     "sg": float(r["sg_60_60"]), "xp": float(r["x_p"]), "xn": float(r["x_n"]), "xa": float(r["x_a"])})
    rsrc = "Riazi and Daubert (1980) Tables II, III (the D154 transcription)"
    write("V070-rd80-report.json", {
        "id": "V070",
        "part": "Riazi and Daubert (1980), report",
        "title": "The engine's PNA on Riazi and Daubert (1980) Table II, and [RD86] Eqs. 19-20 (as printed in the paper "
                 "and as reprinted in [R05] Eq. 3.81) on Table III",
        "milestone": 5,
        "target": "pna.rd80",
        "input": {"rows": rd80},
        "checks": [report(f"{w}.{k}", rsrc, "report-only (D156 Q-G10); the heavy rows are in the 1986 bank")
                   for w in ("engine", "eq19_rd86", "eq19_r05") for k in ("p", "n", "a")]
                  + [report("engine.count", rsrc), report("heavy.count", rsrc)],
    })


D159 = "D159 (the coordinator's rulings, 2026-12-22)"


def v072():
    """The envelope across its critical point (D159)."""
    t54, gas = "pedersen-2024-table-5.4.csv", "pedersen-2024-table-5.11.csv"
    zero = {"abs": 0.0}
    fluids = [
        # name, table, fluid, package, groups, critical points, critical point metastable
        ("table-5.4-pr-c80", t54, "table-5.4", "pr", None, 1, False),
        ("v067-gas-pr", gas, "gas", "pr", None, 1, True),
        ("v067-gas-srk", gas, "gas", "srk", None, 0, False),
        ("table-5.4-srk-lumped", t54, "table-5.4", "srk", 3, 1, False),
        ("table-5.4-pr-lumped", t54, "table-5.4", "pr", 3, 1, False),
    ]
    for name, table, label, package, groups, n_crit, metastable in fluids:
        cs = [
            check("complete", 1.0, zero, D159, "the line comes back to p_min"),
            check("n_stops", 0.0, zero, D159, "no stop by a failed step"),
            check("end.p_before", 1e6, {"abs": 9e5}, D159,
                  "the line ends by the normal rule: its last point but one is above p_min (0.1 MPa)"),
            check("end.p", 5e4, {"abs": 4.9999e4}, D159, "and its last converged point is below p_min"),
            check("n_critical", float(n_crit), zero, D159, "critical points on the line"),
            check("max_residual", 0.0, {"abs": 1e-10}, D159,
                  "every point, across the critical point too, solves the same equations within the corrector's 1e-10 "
                  "(evaluated again here)"),
            check("n_metastable_unflagged", 0.0, zero, D159,
                  "every point with a phase off its root of lowest Gibbs energy is flagged metastable"),
            check("limit.n_critical", float(n_crit), zero, D159,
                  "critical points at positive pressure on the stability limit (181 volumes), found without the envelope"),
        ]
        for by in ("half", "double"):
            cs += [check(f"{by}.complete", 1.0, zero, D159, f"the line closes with critical_step x {0.5 if by == 'half' else 2}"),
                   check(f"{by}.n_critical", float(n_crit), zero, D159, "and has as many critical points")]
        if n_crit:
            cs += [
                check("critical.heidemann_khalil", 1.0, zero, D161,
                      "the critical point reported is Heidemann-Khalil's, confirmed by the traced crossing"),
                check("critical.metastable", float(metastable), zero, D159,
                      "1: another phase is more stable at the critical point; 0: it is on the true phase boundary"),
                check("side.n", 16.0, zero, D159, "four temperatures at two points on each side of the crossing"),
                check("side.n_wrong", 0.0, zero, D159,
                      "tangent plane distance of the incipient phase: positive 0.01 and 0.1 K outside the line, negative "
                      "0.01 and 0.1 K inside"),
            ]
            for by in ("half", "double"):
                cs += [check(f"{by}.dt", 0.0, {"abs": 1e-6}, D159, "the critical point does not depend on critical_step, K"),
                       check(f"{by}.dp", 0.0, {"abs": 0.1}, D159, "the same, Pa")]
            got = {"table-5.4-pr-c80": "2.0e-5 K, 9.6 Pa", "v067-gas-pr": "3.3e-6 K, 1.2 Pa",
                   "table-5.4-srk-lumped": "4.0e-5 K, 10.0 Pa", "table-5.4-pr-lumped": "2.7e-6 K, 0.9 Pa"}[name]
            cs += [check("crossing.dt", 0.0, {"abs": 0.05}, D159,
                         f"the traced crossing against Heidemann-Khalil, V026's 0.05 K; measured {got}"),
                   check("crossing.dp", 0.0, {"abs": 500.0}, D159,
                         f"the traced crossing against Heidemann-Khalil, V026's 0.5 kPa; measured {got}"),
                   check("limit.dt", 0.0, {"abs": 1e-6}, D159, "the same critical point from the stability limit, K"),
                   check("limit.dp", 0.0, {"abs": 0.1}, D159, "the same critical point from the stability limit, Pa")]
        else:
            cs.append(check("min_max_ln_k", 1e3, {"abs": 999.0}, D159,
                            "no point of the line comes near a critical point: the largest |ln K| stays above 1"))
        cs += [report(p, D159, "report-only") for p in
               ("n_metastable", "n_three_phase", "n_three_phase_failed", "n_failed_trials", "end.t")
               + (("critical.t", "critical.p") if n_crit else ("min_max_ln_k",))]
        lump = "unlumped" if groups is None else "three groups"
        write(f"V072-critical-step-{name}.json", {
            "id": "V072",
            "part": f"critical point, {name}",
            "title": f"The phase envelope across its critical point: the {label} fluid of {BOOK}, {package.upper()}, {lump}",
            "milestone": 5,
            "target": "fluids.critical_step",
            "input": {"fluid": characterize(table, label, package, groups), "package": package},
            "checks": cs,
        })


if __name__ == "__main__":
    v068()
    v072()
    v070()
    v064_blend()
