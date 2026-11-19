"""Qian, Privat, Jaubert, Ind. Eng. Chem. Res. 52 (2013) 16457-16490, doi:10.1021/ie402541h, Table 1 (ASAP p. B),
the water row (group 21): A_k-21 / MPa and B_k-21 / MPa. Read from the embedded table image of the owner's copy.
Data only for a possible k_ij(T) option (PPR78, PR78 alpha); NOT wired into the engine (D129).
Usage: python build_qian2013_water.py
"""
import csv, os
ROWS = [
    (1, "CH3", "3557", "11195"), (2, "CH2", "4324", "12126"), (3, "CH", "971.4", "567.6"), (4, "C", "", ""),
    (5, "CH4", "2265", "4722"), (6, "C2H6", "2333", "5147"), (7, "CH_aro", "2268", "6218"), (8, "C_aro", "543.5", "411.8"),
    (9, "C_fused aromatic rings", "1340", "-65.88"), (10, "CH2_cyclic", "4211", "13031"), (11, "CH_cyclic or C_cyclic", "244.0", "-60.39"),
    (12, "CO2", "559.3", "277.9"), (13, "N2", "2574", "5490"), (14, "H2S", "603.9", "599.1"), (15, "SH", "30.88", "-113.6"),
    (16, "H2", "830.8", "-137.9"), (17, "C2H4", "1632", "1612"), (18, "CH2_alkenic or CH_alkenic", "2243", "5199"),
    (19, "C_alkenic", "", ""), (20, "CH_cycloalkenic or C_cycloalkenic", "", ""),
]
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "qian2013_table1_water_row.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["group_k", "group_name", "A_k_21_MPa", "B_k_21_MPa", "note", "source"])
    for k, n, a, b in ROWS:
        w.writerow([k, n, a, b, "" if a else "Not available (as printed)",
                    "Qian, Privat, Jaubert, Ind. Eng. Chem. Res. 52 (2013) 16457, Table 1 (ASAP p. B), water row"])
