#!/usr/bin/env python3
"""Rename sheets and cross-references of the supplementary tables to the names used in the manuscript.

Reads the workbook written by add_wensu_fiber_environments.py and writes Tables_S1_to_S19.xlsx. Sheets are
renamed to Table S1 ... Table S19, and references in titles, notes and cells are rewritten (table S4, fig. S2,
Fig. 2, B to D). No value is changed.
"""
import os
import re
import openpyxl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "output", "tables", "Supplementary_Tables_three_sites.xlsx")
OUT = os.path.join(ROOT, "output", "tables", "Tables_S1_to_S19.xlsx")

def cap_first(s):
    return s[0].upper() + s[1:]


def conv(t):
    """Cross-references in table titles and notes, as written by the table scripts -> as used in the manuscript."""
    def at_start(m, s):
        i = m.start()
        return i == 0 or t[max(0, i - 2):i] == ". "

    def ed(m):
        n, p = m.group(1), (m.group(2) or "").upper()
        s = f"fig. S{n}{p}"
        return cap_first(s) if at_start(m, t) else s
    out = re.sub(r"Extended Data Fig\. (\d+)([a-f])?(?![a-z])", ed, t)
    t2 = out

    def fg(m):
        n, a, sep, b = m.groups()
        if sep == "–":
            return f"Fig. {n}, {a.upper()} to {b.upper()}"
        return f"Fig. {n}{a.upper()}"
    out = re.sub(r"Fig\. (\d)([a-f])(?:(–)([a-f]))?(?![a-z])", fg, t2)

    def tb(m, plural=False):
        i = m.start()
        start = i == 0 or m.string[max(0, i - 2):i] == ". "
        if plural:
            s = f"tables S{m.group(1)} and S{m.group(2)}"
        else:
            s = f"table S{m.group(1)}"
        return cap_first(s) if start else s
    out = re.sub(r"Supplementary Tables (\d+[a-z]?) and (\d+[a-z]?)", lambda m: tb(m, True), out)
    out = re.sub(r"Supplementary Table (\d+[a-z]?)", tb, out)
    out = re.sub(r"(?<=\()Methods(?=[);])|(?<=; )Methods(?=[);])", "materials and methods", out)
    return out


if __name__ == "__main__":
    wb = openpyxl.load_workbook(SRC)
    for ws in wb:
        m = re.fullmatch(r"Supplementary Table (\d+[a-z]?)", ws.title)
        assert m, ws.title
        ws.title = f"Table S{m.group(1)}"
        for row in ws.iter_rows():
            for c in row:
                if isinstance(c.value, str):
                    c.value = conv(c.value)
    wb.save(OUT)
    print("saved", OUT)
