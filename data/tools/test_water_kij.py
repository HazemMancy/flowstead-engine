"""D130: the water k_ij shipped in crates/thermo/src/kij.rs are exactly the adopted results of
validation/literature/water-pairs/fit_water_pairs.py (fit_results.json), and nothing that failed is shipped.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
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
    failed = re.search(r"const D130_FAILED: &\[&str\] = &\[([^\]]*)\]", src).group(1)
    polar = re.search(r"const D130_FAILED_POLAR: &\[&str\] = &\[([^\]]*)\]", src).group(1)
    return (
        {n: (float(a), float(b)) for n, a, b in rows},
        set(re.findall(r'"([^"]+)"', failed)),
        set(re.findall(r'"([^"]+)"', polar)),
    )


def results():
    with open(os.path.join(ROOT, "validation", "literature", "water-pairs", "fit_results.json"), encoding="utf-8") as f:
        return json.load(f)["pairs"]


class WaterKij(unittest.TestCase):
    def test_shipped_equals_adopted(self):
        table, failed, polar = shipped()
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
        # Every fitted pair that was not adopted is either on a failed list or ruled out by the owner (n-C16, CO2
        # keeps its SW92 value).
        self.assertEqual(not_adopted - failed - polar, {"N-hexadecane", "Carbon dioxide"})


if __name__ == "__main__":
    unittest.main()
