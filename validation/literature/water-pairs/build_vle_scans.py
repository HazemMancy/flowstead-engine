"""Write the CSV files for the scanned water-pair papers (values in scans_data.py, read from page images) and for
Kurihara, Minoura, Takeda, Kojima 1995 (read from the OCR word positions, one value corrected from the image).
D129 (M4-5).   Usage: python build_vle_scans.py [PAPERS_DIR]   (PyMuPDF needed only for Kurihara 1995)
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scans_data as S

PAPERS = sys.argv[1] if len(sys.argv) > 1 else "D:/flowstead/support/papers"


def write(fn, rows):
    with open(os.path.join(HERE, fn), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(fn, len(rows))


def kurihara1993():
    src = "Kurihara, Nakamichi, Kojima, J. Chem. Eng. Data 38 (1993) 446-449, doi:10.1021/je00011a031"
    unc = "T +-0.01 K; compositions +-0.001 mole fraction (p. 446)"
    rows = []
    for pair, data in (("methanol / water", S.K93_METHANOL_WATER), ("ethanol / water", S.K93_ETHANOL_WATER)):
        for x1, y1, T, g1, g2 in data:
            rows.append(dict(system=pair, P_kPa="101.3", T_K=T, x1_alcohol=x1, y1_alcohol=y1, gamma1_printed=g1,
                             gamma2_printed=g2, table="Table II", printed_page=446, source=src, uncertainty_printed=unc,
                             designation="out-of-sample"))
    write("kurihara1993_alcohol_water_isobaric.csv", rows)


def kurihara1995():
    import fitz
    d = fitz.open(os.path.join(PAPERS, "kurihara1995.pdf"))
    p = d[1]
    W = [(w[0], w[1], w[2], w[3], w[4]) for w in p.get_text("words")]
    hdr = sorted([(w[1], w[4]) for w in W if re.fullmatch(r'3\d\d\.\d\d', w[4]) and 280 < w[0] < 330])
    ytab3 = sorted(w[1] for w in W if w[4] == 'Table')[1]
    secs = [(hdr[0][0], hdr[1][0], hdr[0][1], 'methanol / water', 'Table 2'), (hdr[1][0], hdr[2][0], hdr[1][1], 'methanol / water', 'Table 2'),
            (hdr[2][0], ytab3 - 1, hdr[2][1], 'methanol / water', 'Table 2'),
            (hdr[3][0], hdr[4][0], hdr[3][1], 'ethanol / water', 'Table 3'), (hdr[4][0], hdr[5][0], hdr[4][1], 'ethanol / water', 'Table 3'),
            (hdr[5][0], 750, hdr[5][1], 'ethanol / water', 'Table 3')]
    rows = []
    for ya, yb, T, pair, tab in secs:
        blocks = [{}, {}, {}]
        for w in W:
            if not (ya + 4 <= w[1] < yb - 1 and w[3] - w[1] < 14):
                continue
            g = 0 if w[0] < 225 else (1 if w[0] < 395 else 2)
            blocks[g].setdefault(round((w[1] + w[3]) / 2), []).append((w[0], w[4]))
        for g in range(3):
            merged = []
            for k in sorted(blocks[g]):
                if merged and k - merged[-1][0] <= 2:
                    merged[-1][1].extend(blocks[g][k])
                else:
                    merged.append([k, list(blocks[g][k])])
            for k, ws in merged:
                toks = [t for x, t in sorted(ws)]
                if len(toks) == 5 and all(re.fullmatch(r'\d+\.\d+', t) for t in toks):
                    rows.append(dict(system=pair, T_K=T, P_kPa=toks[0], x1_alcohol=toks[1], y1_alcohol=toks[2],
                                     gamma1_printed=toks[3], gamma2_printed=toks[4], note='', table=tab,
                                     printed_page=680, _order=(g, k)))
    # one OCR error found by the implied-saturation-pressure check and corrected from the page image
    for r in rows:
        if r['system'] == 'methanol / water' and r['T_K'] == '323.15' and r['P_kPa'] == '42.049' and r['gamma1_printed'] == '1.6623':
            r['gamma1_printed'] = '1.0623'
            r['note'] = 'OCR read 1.6623; the page image prints 1.0623'
    # compare with the independent reading from the page images (S.K95_IMAGE): every value must agree
    import collections
    img = collections.defaultdict(list)
    for c, T, *v in S.K95_IMAGE:
        img[("methanol / water" if c == "M" else "ethanol / water", T)].append(v)
    ocr = collections.defaultdict(list)
    for r in sorted(rows, key=lambda r: r['_order']):
        ocr[(r['system'], r['T_K'])].append([r[c] for c in ('P_kPa', 'x1_alcohol', 'y1_alcohol', 'gamma1_printed', 'gamma2_printed')])
    diffs = [(k, a, b) for k in img for a, b in zip(img[k], ocr[k]) if a != b] + [k for k in img if len(img[k]) != len(ocr[k])]
    print("Kurihara 1995: image reading vs OCR rows, differences:", diffs if diffs else 0)
    order = {'323.15': 0, '328.15': 1, '333.15': 2}
    rows.sort(key=lambda r: (r['system'], order[r['T_K']], r['_order']))
    for r in rows:
        del r['_order']
        r.update(source="Kurihara, Minoura, Takeda, Kojima, J. Chem. Eng. Data 40 (1995) 679-684, doi:10.1021/je00019a033",
                 uncertainty_printed="T +-0.01 K; P +-0.03 kPa; compositions +-0.001 mole fraction (p. 680)",
                 designation="fit")
    write("kurihara1995_alcohol_water_isothermal.csv", rows)


def small():
    rows = [dict(system="water / MEA", P_kPa="atmospheric (value not printed)", T_K=T, x1_water=x, y1_water=y,
                 table="Table 2", printed_page=147,
                 source="Park and Lee, Korean J. Chem. Eng. 14 (1997) 146-148, doi:10.1007/bf02706075",
                 designation="out-of-sample") for T, x, y in S.PARK_WATER_MEA]
    write("park1997_water_mea_isobaric.csv", rows)
    rows = []
    for T, data in (("297.6", S.HERSKOWITZ_297_6), ("332.6", S.HERSKOWITZ_332_6)):
        for xw, m, pl, pt, aw, gw in data:
            rows.append(dict(system="TEG / water (isopiestic, LiCl reference)", T_K=T, x_water=xw, m_LiCl_mol_per_kg=m,
                             phi_LiCl=pl, phi_TEG=pt, a_water=aw, gamma_water=gw, table="Table I", printed_page=174,
                             source="Herskowitz and Gottlieb, J. Chem. Eng. Data 29 (1984) 173-175, doi:10.1021/je00036a023",
                             designation="out-of-sample (water activity)"))
    write("herskowitz1984_teg_water_isopiestic.csv", rows)
    rows = []
    for gas, sets in S.RIGBY.items():
        for T, pts, b12 in sets:
            for P, ye, yc in pts:
                rows.append(dict(gas=gas, T_C=T, P_atm=P, y_water_exptl=ye, y_water_calcd_printed=yc,
                                 B12_ml_per_mol_printed=b12, table="Table I", printed_page=332,
                                 source="Rigby and Prausnitz, J. Phys. Chem. 72 (1968) 330-334, doi:10.1021/j100847a064",
                                 designation="out-of-sample (gas side)" + ("; check of the CH4 k_ij (D90)" if gas == "CH4" else "")))
    write("rigby1968_water_in_gases.csv", rows)


def wiebe():
    src = "Wiebe and Gaddy, J. Am. Chem. Soc. %s, doi:%s"
    rows = []
    for P, *v in S.WIEBE1939:
        for T, x in zip(("50", "75", "100"), v):
            if x:
                rows.append(dict(paper="1939", T_C=T, P_atm=P, quantity="CO2 solubility, cc (N.T.P.) per g water", value=x,
                                 table="Table II", printed_page=316, source=src % ("61 (1939) 315-318", "10.1021/ja01871a025"),
                                 designation="fit"))
    for P, *v in S.WIEBE1940:
        for T, x in zip(("12", "18", "25", "31.04", "35", "40"), v):
            if x:
                rows.append(dict(paper="1940", T_C=T, P_atm=P, quantity="CO2 solubility, cc (S.T.P.) per g water", value=x,
                                 table="Table I", printed_page=815, source=src % ("62 (1940) 815-817", "10.1021/ja01861a033"),
                                 designation="fit or out-of-sample (survey 5.1)"))
    for P, *v in S.WIEBE1941_T1:
        for T, x in zip(("25", "31.04", "50", "75"), v):
            if x:
                rows.append(dict(paper="1941", T_C=T, P_atm=P, quantity="g water per litre of expanded gas at S.T.P., CO2-rich phase",
                                 value=x, table="Table I", printed_page=475, source=src % ("63 (1941) 475-477", "10.1021/ja01847a030"),
                                 designation="gas side"))
    for P, *v in S.WIEBE1941_T2:
        for T, x in zip(("25", "31.04", "50", "75"), v):
            if x:
                rows.append(dict(paper="1941", T_C=T, P_atm=P, quantity="ratio of water mole fractions, CO2-rich phase / aqueous phase (N2'/N2)",
                                 value=x, table="Table II", printed_page=475, source=src % ("63 (1941) 475-477", "10.1021/ja01847a030"),
                                 designation="gas side"))
    write("wiebe_gaddy_co2_water.csv", rows)


def selleck():
    src = "Selleck, Carmichael, Sage, Ind. Eng. Chem. 44 (1952) 2219-2226, doi:10.1021/ie50513a064"
    note_unc = "authors: uncertainty of the gas composition about 0.002 mole fraction H2S; ratios may be in error by 2 % (p. 2224); values smoothed"
    rows = []
    for T, rs in S.SELLECK_T3.items():
        for P, G, La, KH, KW, fl in rs:
            rows.append(dict(T_F=T, P_psia=P, y_H2S_gas=G, x_H2S_aqueous=La, K_H2S_printed=KH, K_water_printed=KW,
                             flag=fl, table="Table III", printed_page=2224, source=src, uncertainty_printed=note_unc,
                             designation="fit (the only H2S set; no out-of-sample set)"))
    write("selleck1952_h2s_water_two_phase.csv", rows)
    rows = [dict(P_psia=P, T_F=T, y_H2S_gas=G, x_H2S_Ls=Ls, x_H2S_aqueous=La, Y_over_Z=yz, Y_over_X=yx, note=n,
                 table="Table II", printed_page=2223, source=src, designation="fit (three-phase, H2S-rich liquid present)")
            for P, T, G, Ls, La, yz, yx, n in S.SELLECK_T2]
    write("selleck1952_h2s_water_three_phase_compositions.csv", rows)
    rows = []
    for locus, (left, right) in S.SELLECK_T1.items():
        for listing, blk in (("T round", left), ("P round", right)):
            for T, P, fl in blk:
                rows.append(dict(locus=locus, T_F=T, P_psia=P, flag=fl, listing=listing, table="Table I", printed_page=2223,
                                 source=src, designation="hydrate / three-phase loci (not a water-pair fit set)"))
    write("selleck1952_h2s_water_three_phase_loci.csv", rows)


if __name__ == "__main__":
    kurihara1993(); kurihara1995(); small(); wiebe(); selleck()
