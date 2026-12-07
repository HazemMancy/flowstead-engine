#!/usr/bin/env python3
"""Basis check on the owner's HYSYS readouts (batch 1 R1, batch 2 R7; DECISIONS D62; docs/VALIDATION.md 8.6).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

HYSYS's ideal-gas mass enthalpy is a polynomial that is zero at 0 K, and each compound carries an "Enthalpy Basis
Offset" that moves it onto the heat-of-formation basis:

    offset = Hf(25 C) - MW * Hig(298.15 K),    Hig = a + bT + cT^2 + dT^3 + eT^4 + fT^5   (kJ/kg, T in K)

The test applies that rule to every compound of the stored readouts (the six of batch 1 and every entry of batch 2)
and compares with the offset HYSYS displays. Two cells of batch 2 are known to be stale (the owner's NOTES.md: the
R134a and SO2 views show another compound's offset); for those the rule value is used, and the test proves the cell
is stale by finding the displayed number in the other compound. HYSYS values are test references only (D25).
Standard library only; run in CI with the other data checks.
"""
import csv
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
B1 = os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1", "points.csv")
B2 = os.path.join(ROOT, "validation", "hysys", "2026-11-15-batch2", "raw")
T298 = 298.15
# kJ/kgmole. The owner's max difference over batch 2 is 0.01; batch 1 is within 0.004 (VALIDATION 8.4).
TOL = 0.02
# Entries whose displayed offset is a stale cell, (HYSYS name in the archive) -> (compound the number belongs to).
STALE = {"R134a": "n-Decane", "SO2": "Methanol"}
# The same R134a numbers in the older library entry, whose displayed offset is not stale.
R134A_TWIN = "1112-F-C2"


def hig(c, T=T298):
    return sum(c[k] * T ** i for i, k in enumerate("abcdef"))


def rule_offset(d):
    return d["hf"] - d["mw"] * hig(d)


def batch1():
    """name -> dict(mw, hf, a..f, offset or None)."""
    out = {}
    with open(B1, newline="") as f:
        for r in csv.DictReader(f):
            if r["Request"] != "R1":
                continue
            p, v = r["Property"], r["HYSYS value"]
            d = out.setdefault(r["Component"], {"offset": None})
            if p == "Molecular weight":
                d["mw"] = float(v)
            elif p == "Heat of formation (25 C)":
                d["hf"] = float(v)
            elif p.startswith("Ideal gas enthalpy coefficient "):
                d[p[-1]] = float(v)
            elif p == "Enthalpy Basis Offset":
                d["offset"] = float(v)
    return out


def batch2():
    """name -> dict, from the archive (one row per displayed value)."""
    out = {}
    with open(os.path.join(B2, "hysys-archive-batch2.csv"), newline="") as f:
        for r in csv.DictReader(f):
            d = out.setdefault(r["Component (HYSYS name)"], {"offset": None})
            tab, p, v = r["Tab"], r["Field"], r["Value"]
            try:
                x = float(v)
            except ValueError:
                continue
            if tab == "Critical" and p == "Molecular Weight":
                d["mw"] = x
            elif p == "Heat of Form (25 C) [kJ/kgmole]":
                d["hf"] = x
            elif p == "Enthalpy Basis Offset [kJ/kgmole]":
                d["offset"] = x
            elif tab.startswith("TDep IdealH") and p.startswith("coeff ") and p[-1] in "abcdef":
                d[p[-1]] = x
    return out


class BasisRule(unittest.TestCase):
    def test_batch1_six_compounds(self):
        data = batch1()
        # the Enthalpy Basis Offset of batch 1 sits in the extra R1 rows of points.csv under the same component names
        self.assertEqual(len(data), 6)
        n = 0
        for name, d in data.items():
            if d["offset"] is None:
                continue
            n += 1
            self.assertLess(abs(rule_offset(d) - d["offset"]), TOL, name)
        self.assertEqual(n, 6)

    def test_batch2_every_compound(self):
        data = batch2()
        self.assertEqual(len(data), 58)
        checked = 0
        for name, d in data.items():
            for k in ("mw", "hf", "offset", *"abcdef"):
                self.assertIn(k, d, f"{name}: {k} missing")
            if name in STALE:
                continue
            checked += 1
            self.assertLess(abs(rule_offset(d) - d["offset"]), TOL, name)
        self.assertEqual(checked, 56)

    def test_stale_cells_are_another_compounds_values(self):
        data = batch2()
        for name, other in STALE.items():
            self.assertAlmostEqual(data[name]["offset"], data[other]["offset"], places=2, msg=name)
            # the displayed number does not satisfy the rule for its own compound
            self.assertGreater(abs(rule_offset(data[name]) - data[name]["offset"]), 1000.0, name)

    def test_stale_values_replaced_by_the_rule(self):
        data = batch2()
        # SO2: no second view to compare with; the rule value is the owner's -306776.13
        self.assertAlmostEqual(rule_offset(data["SO2"]), -306776.13, delta=0.02)
        # R134a: the rule value equals the displayed offset of the library twin (same numbers, not stale)
        self.assertAlmostEqual(rule_offset(data["R134a"]), -911166.83, delta=0.02)
        self.assertAlmostEqual(rule_offset(data["R134a"]), data[R134A_TWIN]["offset"], delta=0.02)
        self.assertAlmostEqual(data["R134a"]["mw"], data[R134A_TWIN]["mw"], places=4)

    def test_rule_is_not_vacuous(self):
        # a wrong digit in any input moves the rule value far outside the tolerance
        d = dict(batch2()["Ethanol"])
        base = rule_offset(d)
        for k, bump in (("mw", 0.01), ("hf", 1.0), ("b", 1e-4)):
            e = dict(d)
            e[k] += bump
            self.assertGreater(abs(rule_offset(e) - base), 10 * TOL, k)


class R9(unittest.TestCase):
    def test_matrix_symmetric_and_equals_pairs(self):
        with open(os.path.join(B2, "R9-kij-matrix.csv"), newline="") as f:
            rows = list(csv.reader(f))
        names = rows[0][1:]
        self.assertEqual(len(names), 16)
        m = {}
        for r in rows[1:]:
            for j, v in zip(names, r[1:]):
                if v != "":
                    m[(r[0], j)] = float(v)
        self.assertEqual(len(m), 16 * 15)
        for (i, j), v in m.items():
            self.assertEqual(m[(j, i)], v, (i, j))
        with open(os.path.join(B2, "R9-kij-pairs.csv"), newline="") as f:
            pairs = list(csv.DictReader(f))
        self.assertEqual(len(pairs), 120)
        for p in pairs:
            self.assertEqual(float(p["kij"]), m[(p["component i"], p["component j"])])


if __name__ == "__main__":
    unittest.main()
