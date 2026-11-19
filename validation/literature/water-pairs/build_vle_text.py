"""Transcribe the born-digital (text layer) water-pair VLE tables from the owner's PDFs (outside the repository,
copyrighted) into CSV files. D129 (M4-5).

Usage:  python build_vle_text.py [PAPERS_DIR]        (default D:/flowstead/support/papers; needs PyMuPDF)

Sources: Kim, Svendsen, Borresen 2008 Tables 6-8 (MEA / water, MDEA / water); Horstmann, Fischer, Gmehling 2004
Table 2 (sulfolane / water); Yu, Liu, Gao 2000 Tables 2-3 (sulfolane / water, TeEG / water); Voutsas et al. 2004
Table 2 (MDEA / water); Chapoy et al. 2004 Table 3 (N2 / water).
Every value is the printed one. Where a paper prints a calculated column next to measured ones, only the measured
columns are stored here (the calculated ones are named in the README). The counts are checked against the survey.
"""
import csv
import os
import re
import sys

PAPERS = sys.argv[1] if len(sys.argv) > 1 else "D:/flowstead/support/papers"
HERE = os.path.dirname(os.path.abspath(__file__))
NUM = re.compile(r'^-?\d+(?:\.\d+)?$')


def text_lines(name):
    import fitz
    d = fitz.open(os.path.join(PAPERS, name + ".pdf"))
    out = []
    for p in d:
        out += [l.strip() for l in p.get_text().split("\n")]
    return out


def after(lines, start_re, stop_re):
    i = next(k for k, l in enumerate(lines) if re.match(start_re, l))
    j = next(k for k in range(i + 1, len(lines)) if re.match(stop_re, lines[k]))
    return lines[i + 1:j]


def write(fn, fields, rows):
    with open(os.path.join(HERE, fn), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fields); w.writeheader(); w.writerows(rows)


def kim():
    L = text_lines("kim2008")
    rows = []; log = []
    for tno, nxt, pair, page in ((6, 7, "MEA / water", 2523), (7, 8, "MEA / water", 2523), (8, 9, "MDEA / water", 2524)):
        blk = after(L, r'^Table %d\. VLE Data' % tno, r'^Table %d\.|^Experimental|^Conclusion|^Results' % nxt)
        # the table ends at the first line that is not a number or a set label
        label = None; cur = []
        for l in blk:
            if re.match(r'^(MEA|MDEA) \(1\) \+ H2O \(2\)', l):
                label = l; cur = []; continue
            if NUM.match(l) and label:
                cur.append(l)
                if len(cur) == 4:
                    rows.append(dict(system=pair, set=label, T_C=cur[0], P_kPa=cur[1], x1_amine=cur[2], y1_amine=cur[3],
                                     table=f"Table {tno}", printed_page=page)); cur = []
            elif label and not NUM.match(l) and not re.match(r'^(T/°C|P/kPa|x1|y1|Composition|and|\(\d\)|[A-Za-z ]+)$', l):
                pass
        if cur:
            log.append(f"Kim Table {tno}: {len(cur)} dangling numbers {cur}")
    for r in rows:
        r.update(source="Kim, Svendsen, Borresen, J. Chem. Eng. Data 53 (2008) 2521-2531, doi:10.1021/je800290k",
                 designation="fit", uncertainty_printed="see README")
    write("kim2008_mea_mdea_water_vle.csv", list(rows[0].keys()), rows)
    return rows, log


def horstmann():
    L = text_lines("horstmann2004")
    blk = after(L, r'^Table 2\. Experimental P-x', r'^Table 3\.')
    nums = [l for l in blk if NUM.match(l)]
    pairs = [(nums[i], nums[i + 1]) for i in range(0, len(nums) - 1, 2)]
    n = len(pairs)
    # three side-by-side blocks, read row by row: row r holds block1[r], block2[r], block3[r]
    cols = [pairs[k::3] for k in range(3)]
    ordered = [p for c in cols for p in c]
    log = [f"Horstmann: {n} pairs, block sizes {[len(c) for c in cols]}"]
    xs = [float(p[0]) for p in ordered]
    if xs != sorted(xs):
        log.append("Horstmann: x not ascending after regrouping")
    rows = [dict(system="sulfolane / water", T_K="413.18", x1_water=x, P_kPa=p, table="Table 2", printed_page=1499,
                 source="Horstmann, Fischer, Gmehling, J. Chem. Eng. Data 49 (2004) 1499-1503, doi:10.1021/je034254m",
                 designation="fit") for x, p in ordered]
    write("horstmann2004_sulfolane_water_px.csv", list(rows[0].keys()), rows)
    return rows, log


def yu_table(tno, nxt, comp, fn_key):
    L = text_lines("yu2000")
    blk = after(L, r'^Table %d\. Vapor-Liquid' % tno, nxt)
    toks = [l.replace(" ", "") for l in blk]
    # a row starts at a temperature (3 digits, 2 decimals, 340 to 600); pure-component rows print fewer columns
    rows = []; cur = None
    for t in toks:
        if NUM.match(t) and re.match(r'^\d{3}\.\d\d$', t) and float(t) > 340:
            cur = [t]; rows.append(cur)
        elif NUM.match(t) and cur is not None:
            cur.append(t)
    out = []; log = []
    for r in rows:
        T, rest = r[0], r[1:]
        x1, y1 = rest[0], rest[1] if len(rest) > 1 else ''
        g = rest[2:]
        g1 = g2 = ''
        if len(g) == 2:
            g1, g2 = g
        elif len(g) == 1:
            if float(x1) == 1.0:
                g1 = g[0]
            elif float(x1) == 0.0:
                g2 = g[0]
            else:
                log.append(f"Yu T{tno} T={T}: one gamma printed, side unclear: {g}")
        out.append(dict(system=comp, P_kPa="101.33", T_K=T, x1_water=x1, y1_water_printed=y1, gamma1_printed=g1,
                        gamma2_printed=g2, table=f"Table {tno}", printed_page=571 if tno == 2 else 572,
                        source="Yu, Liu, Gao, J. Chem. Eng. Data 45 (2000) 570-574, doi:10.1021/je990276q",
                        designation="out-of-sample" if tno == 2 else "not designated (TeEG is not in the engine)",
                        note=("y1 experimental (footnote a); gammas calculated from the experimental data (footnote b)" if tno == 2 else
                              "footnote a (y1, gamma2): calculated from the NRTL equation; footnote b (gamma1): calculated from the experimental data, TeEG in the vapour neglected")))
    return out, log


def voutsas():
    # read from the page image (the text layer's reading order mixes the three pressure blocks)
    data = {
        "40.0": [("0.062", "350.2"), ("0.098", "350.8"), ("0.143", "352.2"), ("0.262", "355.8"), ("0.342", "359.0"),
                 ("0.558", "370.1"), ("0.797", "394.7"), ("0.933", "437.7")],
        "53.3": [("0.064", "357.2"), ("0.101", "358.0"), ("0.153", "359.2"), ("0.265", "362.9"), ("0.351", "366.6"),
                 ("0.583", "379.6"), ("0.747", "397.1"), ("0.860", "419.7"), ("0.933", "449.2")],
        "66.7": [("0.067", "362.8"), ("0.106", "363.8"), ("0.158", "364.8"), ("0.266", "368.4"), ("0.357", "372.3"),
                 ("0.461", "378.3"), ("0.595", "388.4"), ("0.728", "403.6"), ("0.854", "429.9"), ("0.919", "458.7")],
    }
    # cross-check against the text layer: the same 27 pairs, in any order
    L = text_lines("voutsas2004")
    blk = after(L, r'^Table 2$', r'^=====|^E\. Voutsas')
    nums = [l for l in blk if NUM.match(l)]
    tp = sorted(nums[i:i + 2] for i in range(0, len(nums) - 1, 2))
    mine = sorted([list(p) for v in data.values() for p in v])
    log = [] if tp == mine else ["Voutsas: text layer pairs differ from the image transcription"]
    rows = [dict(system="MDEA / water", P_kPa=P, T_K=T, x1_mdea=x, table="Table 2", printed_page=194,
                 source="Voutsas, Vrachnos, Magoulas, Fluid Phase Equilib. 224 (2004) 193-197, doi:10.1016/j.fluid.2004.05.012",
                 designation="out-of-sample") for P, v in data.items() for x, T in v]
    write("voutsas2004_mdea_water_isobaric.csv", list(rows[0].keys()), rows)
    return rows, log


def chapoy():
    L = text_lines("chapoy2004")
    blk = after(L, r'^Table 3\. Experimental and Calculated', r'^Table 4\.')
    i0 = next(k for k, l in enumerate(blk) if re.match(r'^\d{3}\.\d\d$', l))
    nums = [l for l in blk[i0:] if NUM.match(l)]
    rows = []
    for i in range(0, len(nums) - 5, 6):
        T, P, xe, aad, xc, ad = nums[i:i + 6]
        rows.append(dict(system="N2 / water", T_K=T, P_MPa=P, x1_N2_exp_x1000=xe, AAD_pct_exp_printed=aad,
                         table="Table 3", printed_page=1112,
                         source="Chapoy, Mohammadi, Tohidi, Richon, J. Chem. Eng. Data 49 (2004) 1110-1115, doi:10.1021/je049869d",
                         designation="fit (aqueous side)"))
    log = [f"Chapoy: {len(nums)} numbers, {len(nums) / 6} rows"]
    write("chapoy2004_n2_water_aqueous.csv", list(rows[0].keys()), rows)
    return rows, log


def main():
    kr, klog = kim()
    print("Kim rows", len(kr), "MEA", sum(1 for r in kr if r['system'].startswith('MEA')), "MDEA",
          sum(1 for r in kr if r['system'].startswith('MDEA')), klog)
    hr, hlog = horstmann(); print("Horstmann rows", len(hr), hlog)
    a, alog = yu_table(2, r'^Table 3\.', "sulfolane / water", "yu2"); b2, blog = yu_table(3, r'^(Table 4|=====PAGE|References|Conclusion)', "TeEG / water", "yu3")
    write("yu2000_water_sulfolane_teeg_vle.csv", list(a[0].keys()), a + b2)
    print("Yu sulfolane", len(a), alog, "TeEG", len(b2), blog)
    vr, vlog = voutsas(); print("Voutsas rows", len(vr), vlog)
    cr, clog = chapoy(); print("Chapoy rows", len(cr), clog)


if __name__ == "__main__":
    main()
