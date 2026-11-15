#!/usr/bin/env python3
"""HYSYS batch 2 R8 (VALIDATION 8.9): the documented subset of the 172,144-point grid kept in the repository.

Not part of the engine. Standard library only. The full grid (hysys-batch2-R8-grid.csv, 18,958,938 bytes,
SHA-256 c742d0d66e812822c6ae72b0302afcd5df466a0ee2a78ff7140976c744a76346) is not committed: it would add 19 MB.

Selection rule: every component; T = 25, 100, 175, 250, 300 C (both ends of the grid and three between);
P = 0.01 kPa (ideal gas), 2.01, 50.01 and 104 kPa (the highest). 20 points per component, 1,160 rows, copied
unchanged (the displayed strings are kept, they set the tolerances). Kept small so the case files and
validation/REPORT.md stay small (owner's R8 rule 6).

Run:  python3 -I validation/reference/hysys_r8_subset.py PATH/TO/hysys-batch2-R8-grid.csv
"""
import csv
import hashlib
import os
import sys

FULL_SHA = "c742d0d66e812822c6ae72b0302afcd5df466a0ee2a78ff7140976c744a76346"
T_KEEP = {"25", "100", "175", "250", "300"}
P_KEEP = {"0.01", "2.01", "50.01", "104"}
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "hysys", "2026-11-15-batch2",
                   "r8-subset.csv")

if __name__ == "__main__":
    src = sys.argv[1]
    if hashlib.sha256(open(src, "rb").read()).hexdigest() != FULL_SHA:
        sys.exit("not the R8 grid of 2026-11-15 (checksum differs)")
    with open(src, newline="", encoding="utf-8") as f:
        rd = csv.reader(f)
        head = next(rd)
        ti, pi = head.index("T [C]"), head.index("P [kPa]")
        rows = [r for r in rd if r[ti] in T_KEEP and r[pi] in P_KEEP]
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    print(OUT, len(rows))
