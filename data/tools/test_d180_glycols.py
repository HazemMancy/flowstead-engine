#!/usr/bin/env python3
"""Checks of the glycols' constants (task D180): python3 -I data/tools/test_d180_glycols.py"""
import csv
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d180_glycols as g  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
LIT = os.path.join(ROOT, "validation", "literature", "glycols")


def rows(name):
    with open(os.path.join(LIT, name), encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


class Glycols(unittest.TestCase):
    def test_shipped_values_follow_from_the_equation(self):
        shipped = {(r["name"], r["column"]): r["value"]
                   for r in csv.DictReader(open(os.path.join(ROOT, "data", "literature", "critical-overrides.csv"), encoding="utf-8"))}
        for name, (_, _, _, w, tb) in g.VP.items():
            self.assertLess(abs(g.omega(name) - w), 6e-5, name)
            self.assertLess(abs(g.boiling_point(name) - tb), 0.02, name)
            self.assertEqual(float(shipped[name, "omega"]), w)
            self.assertEqual(float(shipped[name, "tb_K"]), tb)

    def test_equation_against_the_measured_vapour_pressures(self):
        for name in g.VP:
            err = [abs(g.pressure(name, float(r["t_k"])) / float(r["p_pa"]) - 1) for r in rows("vapour-pressure.csv")
                   if r["compound"] == name and float(r["p_pa"]) >= 1e3]
            self.assertTrue(err)
            self.assertLess(sum(err) / len(err), 0.03, name)

    def test_cp_constants_reproduce_the_table(self):
        for name in g.VP:
            for t, want in g.cp_table(name):
                self.assertLess(abs(g.cp(name, t) / want - 1), 1e-3, (name, t))


if __name__ == "__main__":
    unittest.main()
