"""Part 1 (C5) of SDS-81 prints no R/T/D flag in its tables; the evaluators state the category in the text, by author and
temperature (read from pp. 453-466 of the owner's copy). Rules below follow that prose; a value the prose does not
name falls under its 'all other data' sentence, where there is one."""
import re


def _au(txt):
    return re.sub(r'\d+$', '', txt.strip()).strip()


def part1_flag(comp, side, T, ref):
    a = _au(ref); t = round(T)
    if comp == "2-methylbutane" and side == "hc_in_water":
        if t == 298: return "R"
        if a.startswith("Polak") and t == 273: return "T"
        if a.startswith("Pavlova") and t in (293, 313): return "T"
        if a.startswith("Pavlova") and t in (323, 333): return "D"
    if comp == "2-methylbutane" and side == "water_in_hc":
        if (a.startswith("Black") and t == 293) or (a.startswith("Englin") and t in (283, 293)) or (a.startswith("Pavlova") and t in (293, 313)): return "T"
        return "D"
    if comp == "pentane" and side == "hc_in_water":
        if (a.startswith("Jonsson") or a.startswith("Nelson")) and t in (293, 303): return "R"
        if t == 298 and a.split()[0] in ("Barone", "Jonsson", "McAuliffe", "Polak", "Price", "Tewari", "Rudakov"): return "R"
        if (a.startswith("Jonsson") and t in (288, 308)) or (a.startswith("Nelson") and t in (277, 283)) or (a.startswith("Polak") and t == 273): return "T"
        return "D"
    if comp == "pentane" and side == "water_in_hc":
        return "T" if (a.startswith("Black") and t == 298) else "D"
    if comp == "cyclopentane" and side == "hc_in_water":
        if t == 298 and a.split()[0] in ("Groves", "McAuliffe", "Price"): return "R"
        if a.startswith("Price") and 313 <= t <= 426: return "T"
        if a.startswith(("Guseva", "Pierotti")): return "D"
    if comp == "cyclopentane" and side == "water_in_hc":
        return "D"
    return "?"
