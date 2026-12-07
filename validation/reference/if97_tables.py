"""IAPWS-IF97 coefficient tables (task M4-6, D125): from the release PDF to a CSV, and from the CSV to Rust.

    python3 -I if97_tables.py extract ../literature/iapws-if97/IF97-Rev.pdf ../literature/iapws-if97/if97-tables.csv
        (needs PyMuPDF: pip install pymupdf; reads the text of the PDF, nothing is typed by hand)
    python3 -I if97_tables.py rust ../literature/iapws-if97/if97-tables.csv ../../crates/thermo/src/if97/coeffs.rs
        (standard library only)

The release is IAPWS R7-97(2012); its SHA-256 and terms are in ../literature/iapws-if97/README.md. Each table is
parsed from the PDF's text spans (superscript exponents kept, Symbol-font minus signs mapped) and must give exactly
the row numbers 1..N the release prints; the coefficients are then checked by the engine's tests against every
verification table of the release (crates/thermo/tests/if97.rs).
"""

import re
import sys

# Tables built (Regions 1, 2 and 4, the B23 and B2bc boundaries, the backward equations of Regions 1 and 2) and
# the number of rows the release prints in each.
TABLES = {
    1: ("n", r"For computer-program", 5),
    2: ("IJn", r"^=== page 8", 34),
    6: ("IJn", r"Range of validity", 20),
    8: ("IJn", r"Range of validity", 20),
    10: ("Jn", r"^a If Eq", 9),
    11: ("IJn", r"^=== page 15", 43),
    16: ("IJn", r"All thermodynamic", 13),
    19: ("n", r"For computer-program", 5),
    20: ("IJn", r"^=== page 23", 34),
    21: ("IJn", r"The backward equation T", 38),
    22: ("IJn", r"Range of validity", 23),
    25: ("IJn", r"The backward equation T", 46),
    26: ("IJn", r"^=== page 28", 44),
    27: ("IJn", r"^=== page 29", 30),
    34: ("n", r"^=== page 34|Table 35", 10),
}
MANT = r"0\.\d{3} \d{3} \d{3} \d{3} \d{2}"
EXP = r"(?:\s*x 10 \^(-\s?\d+|\d+))?"


def page_lines(pdf):
    """The PDF's text as lines: spans grouped by baseline, superscripts (smaller font) written as ^x."""
    import warnings

    warnings.filterwarnings("ignore")
    import pymupdf

    out = []
    for pno, page in enumerate(pymupdf.open(pdf)):
        out.append(f"=== page {pno + 1}")
        spans = []
        for b in page.get_text("dict")["blocks"]:
            for line in b.get("lines", []):
                for s in line["spans"]:
                    t = "".join(chr(ord(c) - 0xF000) if 0xF000 <= ord(c) <= 0xF0FF else c for c in s["text"])
                    t = t.replace("´", "x").replace("×", "x").replace("−", "-").replace("–", "-")
                    if t.strip():
                        spans.append((round(s["origin"][1], 1), s["bbox"][0], s["size"], t))
        spans.sort(key=lambda r: (r[0], r[1]))
        rows = []
        for sp in spans:
            if rows and abs(sp[0] - rows[-1][0][0]) < 6.0:
                rows[-1].append(sp)
            else:
                rows.append([sp])
        for row in rows:
            row.sort(key=lambda r: r[1])
            base = max(r[2] for r in row)
            parts = []
            for r in row:
                parts.append("^" + r[3].replace(" ", "") if r[2] < base - 1.5 else r[3])
            out.append(re.sub(r"\s+", " ", " ".join(parts)).strip())
    return out


def number(sign, mantissa, exponent):
    e = (exponent or "0").replace(" ", "")
    return f"{'-' if sign else ''}{mantissa.replace(' ', '')}e{e}"


def extract(pdf, csv_path):
    lines = page_lines(pdf)
    text = "\n".join(lines)
    result = {}
    for t, (kind, end, n_rows) in TABLES.items():
        start = next(k for k, line in enumerate(lines) if re.match(rf"\s*Table {t}\. ", line))
        body = []
        for line in lines[start + 1 :]:
            if re.search(end, line):
                break
            body.append(line)
        sec = " ".join(body)
        if kind == "IJn":
            pat = rf"(?<![\d.])(\d+) (-\s?\d+(?:\.\d+)?|\d+(?:\.\d+)?) (-\s?\d+|\d+) (-\s?)?({MANT}){EXP}"
            rows = [(int(a), b.replace(" ", ""), c.replace(" ", ""), number(d, m, e)) for a, b, c, d, m, e in re.findall(pat, sec)]
        elif kind == "Jn":
            pat = rf"(?<![\d.])(\d+) (?:a )?(-\s?\d+|\d+) (-\s?)?({MANT}){EXP}"
            rows = [(int(a), "", b.replace(" ", ""), number(d, m, e)) for a, b, d, m, e in re.findall(pat, sec)]
        else:
            pat = rf"(?<![\d.])(\d+) (-\s?)?({MANT}){EXP}"
            rows = [(int(a), "", "", number(d, m, e)) for a, d, m, e in re.findall(pat, sec)]
        rows = sorted(dict((r[0], r) for r in rows).values())
        if [r[0] for r in rows] != list(range(1, n_rows + 1)):
            sys.exit(f"Table {t}: rows {[r[0] for r in rows]}, expected 1..{n_rows}")
        result[str(t)] = rows
    # Table 10, footnote a: n1 and n2 of the ideal-gas part when it is used in the metastable-vapour equation (18).
    m = re.search(rf"n \^o = (-?\s?)({MANT}) x 10 \^(-?\d+) , n \^2 \^o =(-?\s?)({MANT}) x 10 \^(-?\d+)", text)
    if not m:
        sys.exit("Table 10 footnote a not found")
    result["10a"] = [
        (1, "", "0", number(m.group(1).strip(), m.group(2), m.group(3))),
        (2, "", "1", number(m.group(4).strip(), m.group(5), m.group(6))),
    ]
    with open(csv_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("table,i,I,J,n\n")
        for t, rows in result.items():
            for i, big_i, j, n in rows:
                f.write(f"{t},{i},{big_i},{j},{n}\n")
    print(f"{sum(len(r) for r in result.values())} coefficients in {len(result)} tables written to {csv_path}")


NAMES = {
    "1": ("B23", "n", "Table 1: the B23 equation, Eqs. (5) and (6)"),
    "2": ("R1", "IJn", "Table 2: Region 1, Eq. (7)"),
    "6": ("R1_TPH", "IJn", "Table 6: Region 1, backward T(p,h), Eq. (11)"),
    "8": ("R1_TPS", "IJn", "Table 8: Region 1, backward T(p,s), Eq. (13)"),
    "10": ("R2_IDEAL", "Jn", "Table 10: Region 2, ideal-gas part, Eq. (16)"),
    "10a": ("R2_META_IDEAL_N12", "Jn", "Table 10, footnote a: n1 and n2 of Eq. (16) within Eq. (18)"),
    "11": ("R2_RES", "IJn", "Table 11: Region 2, residual part, Eq. (17)"),
    "16": ("R2_META_RES", "IJn", "Table 16: metastable vapour, residual part, Eq. (19)"),
    "19": ("B2BC", "n", "Table 19: the B2bc equation, Eqs. (20) and (21)"),
    "20": ("R2A_TPH", "IJn", "Table 20: subregion 2a, backward T(p,h), Eq. (22)"),
    "21": ("R2B_TPH", "IJn", "Table 21: subregion 2b, backward T(p,h), Eq. (23)"),
    "22": ("R2C_TPH", "IJn", "Table 22: subregion 2c, backward T(p,h), Eq. (24)"),
    "25": ("R2A_TPS", "IfJn", "Table 25: subregion 2a, backward T(p,s), Eq. (25)"),
    "26": ("R2B_TPS", "IJn", "Table 26: subregion 2b, backward T(p,s), Eq. (26)"),
    "27": ("R2C_TPS", "IJn", "Table 27: subregion 2c, backward T(p,s), Eq. (27)"),
}


def rust_float(s):
    mant, exp = s.split("e")
    sign = "-" if mant.startswith("-") else ""
    digits = mant.lstrip("-")[2:]
    groups = "_".join(digits[k : k + 3] for k in range(0, len(digits), 3))
    return f"{sign}0.{groups}e{exp}"


def rust(csv_path, rs_path):
    tables = {}
    with open(csv_path, encoding="utf-8") as f:
        next(f)
        for line in f:
            t, i, big_i, j, n = line.strip().split(",")
            tables.setdefault(t, []).append((int(i), big_i, j, n))
    out = [
        "//! IAPWS-IF97 coefficients (task M4-6, D125), generated by `validation/reference/if97_tables.py rust` from",
        "//! `validation/literature/iapws-if97/if97-tables.csv`, itself parsed from the text of the release",
        "//! IAPWS R7-97(2012) (`validation/literature/iapws-if97/IF97-Rev.pdf`). Do not edit by hand.",
        "//!",
        "//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).",
        "",
    ]
    for t, (name, kind, doc) in NAMES.items():
        rows = tables[t]
        out.append(f"/// {doc}.")
        if kind == "n":
            out.append(f"pub const {name}: [f64; {len(rows)}] = [")
            out += [f"    {rust_float(n)}," for _, _, _, n in rows]
        elif kind == "Jn":
            out.append(f"/// (J, n) per row.")
            out.append(f"pub const {name}: [(i32, f64); {len(rows)}] = [")
            out += [f"    ({j}, {rust_float(n)})," for _, _, j, n in rows]
        elif kind == "IfJn":
            out.append(f"/// (I, J, n) per row; I is fractional in this table.")
            out.append(f"pub const {name}: [(f64, i32, f64); {len(rows)}] = [")
            out += [f"    ({float(bi)!r}, {j}, {rust_float(n)})," for _, bi, j, n in rows]
        else:
            out.append(f"/// (I, J, n) per row.")
            out.append(f"pub const {name}: [(i32, i32, f64); {len(rows)}] = [")
            out += [f"    ({bi}, {j}, {rust_float(n)})," for _, bi, j, n in rows]
        out.append("];")
        out.append("")
    with open(rs_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out))
    print(f"{rs_path} written")


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("extract", "rust"):
        sys.exit(__doc__)
    (extract if sys.argv[1] == "extract" else rust)(sys.argv[2], sys.argv[3])
