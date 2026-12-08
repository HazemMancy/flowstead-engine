"""D149: the n-eicosane Vc estimate and the n-alkane Vc series of the compound database.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run: python -m unittest discover -s data/tools -p "test_*.py"
"""

import os
import sys
import tomllib
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d149_constants as d149  # noqa: E402

COMPOUNDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compounds")
N_ALKANES = {8: "n-octane", 9: "n-nonane", 10: "n-decane", 11: "n-undecane", 12: "n-dodecane", 13: "n-tridecane",
             14: "n-tetradecane", 16: "n-hexadecane", 20: "n-eicosane"}


def vc(name):
    with open(os.path.join(COMPOUNDS, name + ".toml"), "rb") as f:
        return tomllib.load(f)["vc"]["value"] * 1e6


class EicosaneVc(unittest.TestCase):
    def test_out_of_sample(self):
        # Fitted to C8-C16 only; the paper's own C17 and C18 values are the test (owner's rule: no unverified fits).
        _, miss = d149.eicosane_vc()
        self.assertAlmostEqual(miss[17], 0.0040, delta=0.0005)
        self.assertAlmostEqual(miss[18], -0.0070, delta=0.0005)
        for r in miss.values():
            self.assertLess(abs(r), 0.01)

    def test_database_value_is_the_estimate(self):
        v20, _ = d149.eicosane_vc()
        self.assertAlmostEqual(vc("n-eicosane"), round(v20), delta=1e-6)

    def test_estimate_continues_its_series(self):
        # Coordinator's ruling (D149 Q4, corrected): on the series the estimate comes from, AT95's C8-C18 Vc plus the
        # C20 estimate, both Vc and Vc / n rise with n.
        v20, _ = d149.eicosane_vc()
        series = dict(d149.AT95_VC)
        series[20] = v20
        ns = sorted(series)
        for a, b in zip(ns, ns[1:]):
            self.assertGreater(series[b], series[a], f"Vc C{b}")
            self.assertGreater(series[b] / b, series[a] / a, f"Vc/n C{b}")

    def test_database_vc_rises(self):
        # The database's Vc rises at every step C8-C20. Its Vc / n dips at C9-C11 (CoolProp reducing densities within
        # 1 u of AT95, kept under rule R-C; a D149 finding, not tested).
        ns = sorted(N_ALKANES)
        v = [vc(N_ALKANES[n]) for n in ns]
        for i in range(1, len(ns)):
            self.assertGreater(v[i], v[i - 1], f"Vc C{ns[i]}")


if __name__ == "__main__":
    unittest.main()
