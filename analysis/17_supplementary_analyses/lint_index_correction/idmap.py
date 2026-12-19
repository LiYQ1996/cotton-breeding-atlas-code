"""Identifier map of the HZG486 lint index correction (rebuild_atlas.py -> id_map.tsv).

QMAP / PLMAP / LCMAP map an old identifier to its new one, or to None when the QTL was removed or the
hub / linkage cluster dissolved. remap_text() rewrites every identifier in a string at once, so that a
shifted number (PL080 -> PL079) is never rewritten twice.
"""
import re
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
_m = pd.read_csv(HERE / "id_map.tsv", sep="\t", dtype=str)
def _d(kind):
    s = _m[_m.kind == kind]
    return {o: (None if n in ("removed", "dissolved", ".") else n) for o, n in zip(s.old, s.new) if o != "(new)"}
QMAP, PLMAP, LCMAP = _d("QTL"), _d("hub"), _d("linkage_cluster")
REMOVED = [q for q, n in QMAP.items() if n is None]
NEW_QTL = "GH-A09-LI1"
assert len(REMOVED) == 5 and len(QMAP) == 876

_TOK = re.compile(r"GH-[AD]\d\d-[A-Za-z0-9_]+?\d+(?![0-9])|PL\d{3}|LC\d{3}")

def _one(t):
    if t.startswith("GH-"):
        return QMAP.get(t, t)
    if t.startswith("PL"):
        return PLMAP.get(t, t)
    return LCMAP.get(t, t)

def remap_text(s):
    """Rewrite identifiers in a string; removed ones become '.' (assert they do not occur if that matters)."""
    if not isinstance(s, str):
        return s
    return _TOK.sub(lambda m: _one(m.group(0)) or ".", s)

def touches_removed(s):
    return isinstance(s, str) and any(_one(t) is None for t in _TOK.findall(s))
