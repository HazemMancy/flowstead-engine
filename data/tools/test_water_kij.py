"""D130: the water k_ij shipped in crates/thermo/src/kij.rs are exactly the adopted results of
validation/literature/water-pairs/fit_water_pairs.py (fit_results.json), and nothing that failed is shipped.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""

import json
import os
import re
import unittest

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


def shipped():
    with open(os.path.join(ROOT, "crates", "thermo", "src", "kij.rs"), encoding="utf-8") as f:
        src = f.read()
    table = src.split("const D130: &[(&str, f64, f64, &str, &str, &str)] = &[", 1)[1].split("];", 1)[0]
    rows = re.findall(r'\(\s*"([^"]+)",\s*(-?[0-9.]+),\s*(-?[0-9.]+),', table)
    d131 = src.split("const D131: &[BelowStandardRow] = &[", 1)[1].split("];", 1)[0]
    rows131 = re.findall(r'\(\s*"([^"]+)",\s*\[(-?[0-9.e-]+),\s*(-?[0-9.e-]+),\s*(-?[0-9.e-]+)\]', d131)
    failed = re.search(r"const D130_FAILED: &\[&str\] = &\[([^\]]*)\]", src).group(1)
    polar = re.search(r"const D130_FAILED_POLAR: &\[&str\] = &\[([^\]]*)\]", src).group(1)
    return (
        {n: (float(a), float(b)) for n, a, b in rows},
        {n: (float(a), float(b), float(c)) for n, a, b, c in rows131},
        set(re.findall(r'"([^"]+)"', failed)),
        set(re.findall(r'"([^"]+)"', polar)),
    )


def d131():
    with open(os.path.join(ROOT, "validation", "literature", "water-pairs", "d131_results.json"), encoding="utf-8") as f:
        return json.load(f)


def results():
    with open(os.path.join(ROOT, "validation", "literature", "water-pairs", "fit_results.json"), encoding="utf-8") as f:
        return json.load(f)["pairs"]


class WaterKij(unittest.TestCase):
    def test_shipped_equals_adopted(self):
        table, below, failed, polar = shipped()
        res = results()
        adopted = {p for p, r in res.items() if r.get("adopted")}
        self.assertEqual(set(table), adopted)
        for p, (k0, k2) in table.items():
            k = res[p]["k"]
            self.assertEqual(k[1], 0.0, p)
            self.assertAlmostEqual(k0, k[0], places=4, msg=p)
            self.assertAlmostEqual(k2, k[2], places=4, msg=p)
        for p in failed | polar:
            self.assertFalse(res[p]["adopted"], p)
        not_adopted = {p for p, r in res.items() if "adopted" in r and not r["adopted"]}
        # D131: every fitted pair that was not adopted in D130 is shipped below the standard, on a failed list, or
        # ruled out by the owner (n-C16).
        self.assertEqual(not_adopted - failed - polar - set(below), {"N-hexadecane"})
        r131 = d131()
        rule2 = {p for p, e in r131["rule2"].items() if e["adopt"]}
        rule3 = {p for p, e in r131["rule3"].items() if e["beats_k0_on_every_measure"]}
        self.assertEqual(set(below), rule2 | rule3)
        for p in rule2:
            k = r131["rule2"][p]["chosen"]["k"]
            for a, b in zip(below[p], k):
                self.assertAlmostEqual(a, b, places=6, msg=p)
        for p in rule3:
            for a, b in zip(below[p], r131["rule3"][p]["k"]):
                self.assertAlmostEqual(a, b, places=6, msg=p)


if __name__ == "__main__":
    unittest.main()
