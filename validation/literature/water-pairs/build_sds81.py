"""Transcribe the IUPAC-NIST Solubility Data Series 81 evaluation tables (mutual solubilities of hydrocarbons with
water) from the owner's PDFs (outside the repository, copyrighted) into sds81_evaluated.csv. D129 (M4-5).

Usage:  python -I build_sds81.py [PAPERS_DIR]        (default D:/flowstead/support/papers; needs PyMuPDF)

The PDFs have a text layer (not a scan). Its minus signs in exponents are lost or mapped to another character, so the
sign is restored by rule (every x is a mole fraction below 1, so every exponent is negative); this is stated in the README
and every table is checked: count of T values and of cited values against the survey, T ascending, x in (0,1),
the evaluators' reference value present at every T. Nothing is corrected: odd lines are listed in `sds81_odd.txt`.
"""
import csv, os, re, sys

PAPERS = sys.argv[1] if len(sys.argv) > 1 else "D:/flowstead/support/papers"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# (compound, file, part, citation, side, table, printed page (survey), survey T count, survey cited count)
PARTS = {
    "maczynski2005":   ("Part 1, C5", "Maczynski, Shaw, Goral, Wisniewska-Goclowska, J. Phys. Chem. Ref. Data 34 (2005) 441", "old"),
    "goral2005":       ("Part 2, benzene", "Goral, Wisniewska-Goclowska, Maczynski, J. Phys. Chem. Ref. Data 34 (2005) 477", "old"),
    "goral2005-1":     ("Part 3, C6H8-C6H12", "Goral, Maczynski, Shaw, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 34 (2005) 657", "old"),
    "maczynski2005-1": ("Part 4, C6H14", "Maczynski, Goral, Wisniewska-Goclowska, Shaw, J. Phys. Chem. Ref. Data 34 (2005) 709", "old"),
    "maczynski2005-2": ("Part 5, C7", "Maczynski, Shaw, Goral, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 34 (2005) 1399", "new"),
    "goral2005-2":     ("Part 6, C8H8-C8H10", "Goral, Maczynski, Shaw, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 34 (2005) 1489", "new"),
    "shaw2005":        ("Part 7, C8H12-C8H18", "Shaw, Maczynski, Goral, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 34 (2005) 2261", "new"),
    "goral2005-3":     ("Part 8, C9", "Goral, Maczynski, Shaw, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 34 (2005) 2299", "new"),
    "shaw2006":        ("Part 9, C10", "Shaw, Maczynski, Goral, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 35 (2006) 93", "new"),
    "shaw2006-1":      ("Part 10, C11-C12", "Shaw, Maczynski, Goral, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 35 (2006) 153", "new"),
    "shaw2006-2":      ("Part 11, C13-C36", "Shaw, Maczynski, Goral, Wisniewska-Goclowska et al., J. Phys. Chem. Ref. Data 35 (2006) 687", "new"),
}
# (compound, file, hc_in_water table, printed page, survey T/cited, water_in_hc table, page, survey T/cited)
TABLES = [
    ("2-methylbutane", "maczynski2005", 9, 461, (6, 8), 10, 462, (10, 18)),
    ("pentane", "maczynski2005", 11, 466, (21, 32), 12, 466, (5, 6)),
    ("cyclopentane", "maczynski2005", 5, 453, (16, 18), 6, 454, (5, 5)),
    ("benzene", "goral2005", 2, 484, (103, 219), 4, 488, (110, 220)),
    ("cyclohexane", "goral2005-1", 8, 671, (21, 40), 10, 673, (41, 81)),
    ("methylcyclopentane", "goral2005-1", 13, 702, (5, 7), 14, 702, (3, 3)),
    ("hexane", "maczynski2005-1", 6, 718, (29, 48), 8, 720, (28, 55)),
    ("toluene", "maczynski2005-2", 4, 1408, (75, 183), 6, 1411, (59, 119)),
    ("methylcyclohexane", "maczynski2005-2", 11, 1456, (11, 16), 12, 1456, (4, 5)),
    ("heptane", "maczynski2005-2", 16, 1466, (23, 34), 18, 1467, (10, 20)),
    ("ethylbenzene", "goral2005-2", 4, 1497, (49, 111), 6, 1499, (38, 56)),
    ("o-xylene", "goral2005-2", 8, 1519, (12, 20), 9, 1519, (2, 3)),
    ("m-xylene", "goral2005-2", 11, 1528, (32, 53), 13, 1529, (13, 15)),
    ("p-xylene", "goral2005-2", 15, 1540, (31, 48), 16, 1541, (9, 19)),
    ("octane", "shaw2005", 6, 2278, (26, 45), 8, 2279, (12, 18)),
    ("nonane", "goral2005-3", 11, 2337, (7, 9), 12, 2337, (2, 2)),
    ("decane", "shaw2006", 19, 139, (6, 17), 20, 139, (14, 27)),
    ("undecane", "shaw2006-1", 6, 168, (1, 2), 7, 168, (2, 2)),
    ("dodecane", "shaw2006-1", 17, 197, (1, 2), 18, 197, (2, 2)),
    ("tetradecane", "shaw2006-2", 4, 715, (None, 2), None, None, None),
    ("hexadecane", "shaw2006-2", 8, 736, (None, None), 9, 736, (None, None)),
]
NOISE = re.compile(r'^(J\. Phys\. Chem\. Ref\. Data|Downloaded |IUPAC-NIST|[A-Z]\. [A-Z. ]+AND [A-Z. ]+$|[A-Z]\. [A-Z]+, [A-Z]\. [A-Z]|=====PAGE)')
STOP = re.compile(r'^(Components:|Critical Evaluation|Rejected|References|Evaluation|High Pressure|TABLE |FIG\.|Original Measurements|Auxiliary)')


def norm(t):
    """Restore the exponent minus (a control character or the digit 2 in the text layer) and the ~ ! delimiters."""
    t = t.replace("\ufffd", "\u2022")
    t = re.sub(r'(\u2022\s*10)[\x00-\x08]', r'\1-', t)
    t = re.sub(r'(\u2022\s*10)2(\d)', r'\1-\2', t)
    return t.replace("\x01", "~").replace("\x02", "!")


def load(name):
    import fitz
    d = fitz.open(os.path.join(PAPERS, name + ".pdf"))
    out = []
    for i, p in enumerate(d):
        lines = norm(p.get_text()).split("\n")
        nums = [l for l in lines if re.fullmatch(r"\d{3,4}", l.strip())]
        out.append((i + 1, nums[-1] if nums else None, lines))
    return out


def table_block(pages, tno):
    title = re.compile(r'^TABLE %d\. ' % tno)
    for i, (n, pp, lines) in enumerate(pages):
        for j, l in enumerate(lines):
            if title.match(l):
                blk = []; k = j + 1; pi = i; ls = lines
                while True:
                    while k < len(ls):
                        s = ls[k]
                        if STOP.match(s) or s.startswith(('The ', 'Reference solubility', 'Equation')):
                            return pp, n, blk
                        blk.append(s); k += 1
                    pi += 1
                    if pi >= len(pages):
                        return pp, n, blk
                    ls = pages[pi][2]; k = 0
    raise KeyError(tno)


def recs_of(blk):
    B = [l.strip() for l in blk]
    B = [l for i, l in enumerate(B) if not (re.fullmatch(r'\d{3,4}', l) and ((i + 1 < len(B) and B[i + 1] == l) or (i > 0 and B[i - 1] == l)))]
    L = [l for l in B if l and not NOISE.match(l)]
    recs = []; cur = None
    for l in L:
        m = re.match(r'^(\d{3}(?:\.\s?\d)?)$', l)
        if m:
            cur = {'T': m.group(1).replace(' ', ''), 'txt': []}; recs.append(cur); continue
        if cur is not None:
            cur['txt'].append(l)
    return recs


M = r'(\d+(?:\.\d+)?)\s*•\s*10\s*-(\d+)'
EXP = re.compile(M + r'\s*(?:([RTD]);\s*)?~(?:([RTD]);\s*)?([^!~]*)!')
P_RE = re.compile(r'(?<![\d.\-])(\d+(?:\.\d+)?)\s*~Ref\.\s*(\d+)!')


def num(m, e):
    return "%se-%d" % (m, int(e))


def entries(rec, fmt=None):
    s = ' '.join(rec['txt'])
    ex = []
    for m in EXP.finditer(s):
        ref = m.group(5).strip(); fl = m.group(3) or m.group(4) or ''
        rn = re.search(r'(\d+)$', ref)          # "Ref. 23", "Franks1" or "Polak and Lu5": the list number
        ex.append((num(m.group(1), m.group(2)), fl, rn.group(1) if rn else '', ref))
    rest = EXP.sub(' ', s)
    for m in re.finditer(r'(?<![\d.\-])(\d+\.\d+)\s*~([^!~]*)!', rest):
        if not m.group(2).strip().startswith('Ref.'):          # a value printed without its exponent
            rn = re.search(r'(\d+)$', m.group(2).strip())
            ex.append(('', '', rn.group(1) if rn else '', m.group(2).strip() + ' |printed "%s" with no exponent' % m.group(1)))
    rv = [num(x, e) for x, e in re.findall(M, rest)]
    return ex, rv, P_RE.findall(s), s


def ref_lists(pages):
    """Every References list of a file, as (pdf page index, {number: text})."""
    res = []
    for i, (n, pp, lines) in enumerate(pages):
        for j, l in enumerate(lines):
            if re.match(r'^References:?$', l.strip()):
                d = {}; last = 0; pi = i; ls = lines; k = j + 1; done = False
                while not done:
                    while k < len(ls):
                        s = ls[k].strip(); k += 1
                        if not s or NOISE.match(s) or re.fullmatch(r'\d{3,4}', s):
                            continue
                        if re.match(r'^(Components:|TABLE |FIG\.|Critical|Rejected|High Pressure)', s):
                            done = True; break
                        m = re.match(r'^(\d+)\s?([A-Z\u00c0-\u00ff].*)$', s)
                        if m and int(m.group(1)) == last + 1:
                            last = int(m.group(1)); d[last] = m.group(2)
                        elif last:
                            d[last] += ' ' + s
                    if done:
                        break
                    pi += 1
                    if pi >= len(pages):
                        break
                    ls = pages[pi][2]; k = 0
                res.append((i, d))
    return res


def main():
    from sds81_part1_flags import part1_flag
    cache = {}
    rows = []; odd = []; report = []
    for comp, fn, t1, p1, s1, t2, p2, s2 in TABLES:
        if fn not in cache:
            pg = load(fn); cache[fn] = (pg, ref_lists(pg))
        pages, rl = cache[fn]
        part, cite, fmt = PARTS[fn]
        for side, tno, ppx, surv in (("hc_in_water", t1, p1, s1), ("water_in_hc", t2, p2, s2)):
            if tno is None:
                continue
            pp, n, blk = table_block(pages, tno)
            recs = recs_of(blk)
            used = set()
            for r in recs:
                used |= {int(e[2]) for e in entries(r, fmt)[0] if e[2]}
            cands = [(abs(i - (n - 1)), d) for (i, d) in rl if all(u in d for u in used)]
            best = min(cands, key=lambda z: z[0])[1] if cands else {}
            nT = nE = nP = 0; prevT = -1.0
            for r in recs:
                ex, rv, ps, s = entries(r, fmt)
                nT += 1; nE += len(ex); nP += len(ps)
                if float(r['T']) < prevT:
                    odd.append(f"{comp} {side}: T not ascending at {r['T']}")
                prevT = float(r['T'])
                if len(rv) != 1:
                    odd.append(f"{comp} {side} T={r['T']}: reference values found {rv}; text: {s}")
                if not ex:
                    odd.append(f"{comp} {side} T={r['T']}: no experimental value parsed; text: {s}")
                pq = {}
                for pv, pr in ps:
                    pq.setdefault(pr, []).append(pv)
                seen = {}
                for (x, flag, rn, rtxt) in ex:
                    k = seen.get(rn, 0); seen[rn] = k + 1
                    pl = pq.get(rn)
                    nv = sum(1 for e in ex if e[2] == rn)
                    P = ''
                    if pl and len(pl) == nv:
                        P = pl[k]
                    elif pl and len(pl) == 1:
                        P = pl[0]           # one pressure printed for the reference's values at this T
                    elif pl:
                        odd.append(f"{comp} {side} T={r['T']} Ref. {rn}: {len(pl)} pressure(s) {pl} for {nv} values; P left blank")
                    fsrc = 'table'
                    if not flag and fn == 'maczynski2005' and x != '':
                        flag = part1_flag(comp, side, float(r['T']), rtxt); fsrc = 'prose'
                    elif not flag and x != '':
                        fsrc = 'none in text layer'; odd.append(f"{comp} {side} T={r['T']} {rtxt}: no R/T/D flag in the text layer (check the page image)")
                    note = ''
                    if x == '':
                        rtxt, note = rtxt.split(' |')
                        odd.append(f"{comp} {side} T={r['T']}: {note}; x left blank")
                    elif not (0 < float(x) < 1):
                        odd.append(f"{comp} {side} T={r['T']}: x {x} outside (0,1)")
                    rows.append(dict(compound=comp, side=side, T_K=r['T'], P_kPa=P, x=x, flag=flag, flag_from=fsrc,
                                     ref_no=rn, note=note, ref_citation=best.get(int(rn), '') if rn else '',
                                     reference_value_x=rv[0] if rv else '', source=f"IUPAC-NIST SDS-81 {part}: {cite}",
                                     table=f"Table {tno}", printed_page=ppx,
                                     designation="fit and out-of-sample (survey 5.1); flag R/T/D per row"))
            okT = surv[0] is None or surv[0] == nT
            okC = surv[1] is None or surv[1] == nE + nP
            report.append(f"{comp:19s}{side:12s} T{tno:>2} p{ppx}: T {nT} (survey {surv[0]}); values {nE}+{nP}P={nE+nP} (survey {surv[1]}) {'OK' if okT and okC else 'DIFF'}")
    for r in rows:
        if r['flag'] in ('R', 'T') and r['x'] and r['reference_value_x']:
            q = float(r['x']) / float(r['reference_value_x'])
            if q > 8 or q < 1 / 8:
                odd.append(f"{r['compound']} {r['side']} T={r['T_K']} Ref. {r['ref_no']}: flag {r['flag']} but x {r['x']} is {q:.3g} times the reference value {r['reference_value_x']} (as printed; not corrected)")
    with open(os.path.join(HERE, "sds81_evaluated.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, "sds81_odd.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(odd) + "\n")
    print("\n".join(report)); print(len(rows), "rows;", len(odd), "odd lines (sds81_odd.txt)")


if __name__ == "__main__":
    main()
