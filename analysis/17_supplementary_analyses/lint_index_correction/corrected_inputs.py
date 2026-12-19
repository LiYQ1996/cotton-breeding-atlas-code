"""v7 inputs of the atlas-level analyses after the HZG486 lint index correction.

ATLAS_DIR (data/assets/atlas_v7) holds v7 copies of the frozen atlas build files read by analyses 01-05 and 15:
QTL_atlas_v3_typed.tsv, cluster_833.pairs.tsv, cluster_833.qtl.tsv, layer1_r2_final.tsv, layer1_pairs.tsv and
detection_events.tsv. build() writes them; fix_events() applies the same event change to events that a script
loads from the original .clumped files through sop_merge.load_cohort.
"""
import re
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ATLAS_DIR = ROOT / "data" / "assets" / "atlas_v7"
FZ = ROOT / "data" / "atlas_frozen"
REMOVED_PEAKS = {"A02__37111393", "D05__56761610", "A07__89225803", "A07__88890430", "D07__51254502", "A07__82143354"}
N_EVENTS, N_QTL = 2121, 872

def _new_event():
    t = open(HERE / "bn_LI_AVE_fix.clumped").read().split("\n")[1].split()
    mem = {t[2]} | {x.split("(")[0] for x in re.split(r"[,\s]+", t[11]) if x}
    pos = [int(s.split("__")[1]) for s in mem]
    return dict(cohort="HZG", trait="LI", env="LI__MEAN", file="LI_AVE", chr="A09", peak=t[2], bp=int(t[3]),
                p=float(t[4]), members=mem, m_min=min(pos), m_max=max(pos), n_members=len(mem))

def is_removed(e):
    return e["cohort"] in ("HZG", "HZG486") and e["trait"] == "LI" and e["peak"] in REMOVED_PEAKS

def fix_events(events):
    out = [e for e in events if not is_removed(e)]
    assert len(events) - len(out) == 6, len(events) - len(out)
    out.append(_new_event())
    return out

def build():
    from idmap import QMAP
    ATLAS_DIR.mkdir(exist_ok=True)
    A7 = ROOT / "data" / "assets"
    for f in ("QTL_atlas_v3_typed.tsv", "cluster_833.pairs.tsv"):
        (ATLAS_DIR / f).write_bytes((A7 / f).read_bytes())
    atl = pd.read_csv(A7 / "QTL_atlas_v3_typed.tsv", sep="\t", dtype=str, keep_default_na=False)
    ne = _new_event()
    ev = pd.read_csv(FZ / "detection_events.tsv", sep="\t", dtype=str)
    rm = (ev.trait == "LI") & (ev.cohort == "HZG") & ev.peak.isin(REMOVED_PEAKS)
    assert rm.sum() == 6
    ev = pd.concat([ev[~rm], pd.DataFrame([dict(trait="LI", chr="A09", cohort="HZG", peak=ne["peak"], p=str(ne["p"]),
                                                m_min=str(ne["m_min"]), m_max=str(ne["m_max"]))])], ignore_index=True)
    assert len(ev) == N_EVENTS
    ev.to_csv(ATLAS_DIR / "detection_events.tsv", sep="\t", index=False)
    l1 = pd.read_csv(FZ / "layer1_r2_final.tsv", sep="\t", dtype=str)
    drop = (l1.trait == "LI") & l1.member_peaks.map(lambda s: bool(set(s.split(";")) & REMOVED_PEAKS))
    assert (l1[drop].member_peaks.map(lambda s: set(s.split(";")) <= REMOVED_PEAKS)).all() and drop.sum() == 5
    l1 = pd.concat([l1[~drop], pd.DataFrame([dict(trait="LI", chr="A09", peak=ne["peak"], p=f"{ne['p']:.2e}", start=str(ne["m_min"]),
                                                  end=str(ne["m_max"]), n_peaks="1", n_events="1", member_peaks=ne["peak"])])],
                   ignore_index=True)
    assert len(l1) == N_QTL
    l1.to_csv(ATLAS_DIR / "layer1_r2_final.tsv", sep="\t", index=False)
    lp = pd.read_csv(FZ / "layer1_pairs.tsv", sep="\t", dtype=str)
    pa, pb = [c for c in lp.columns if c.startswith("peak")][:2]
    lp = lp[~((lp.trait == "LI") & (lp[pa].isin(REMOVED_PEAKS) | lp[pb].isin(REMOVED_PEAKS)))]
    lp.to_csv(ATLAS_DIR / "layer1_pairs.tsv", sep="\t", index=False)
    # cluster_833.qtl.tsv from the v7 atlas, in the frozen column layout
    cq = pd.read_csv(FZ / "cluster_833.qtl.tsv", sep="\t", dtype=str, keep_default_na=False)
    old = cq.set_index("QTL_ID")
    rows = []
    for _, r in atl.iterrows():
        lc = r.linkage_cluster_ID
        mem = sorted(atl[atl.linkage_cluster_ID == lc].QTL_ID) if lc != "." else [r.QTL_ID]
        src = next((o for o, n in QMAP.items() if n == r.QTL_ID), None)
        rows.append(dict(QTL_ID=r.QTL_ID, Trait=r.Trait, Chr=r.Chr, lead_pos=r.Peak_position,
                         cohort=r.GWAS_cohort_detecting, old_PL=old.at[src, "old_PL"] if src in old.index else ".",
                         linkage_cluster=lc, n_members=r.linkage_n_members, cluster_members=";".join(mem),
                         ref_cohort=r.linkage_ref_cohort, min_intra_r2=r.linkage_min_r2, sv_flag=r.linkage_sv_flag,
                         span_Mb=r.linkage_span_Mb, lr_median_r2=r.linkage_lr_median_r2,
                         n_support_cohorts=old.at[src, "n_support_cohorts"] if src in old.index and lc == old.at[src, "linkage_cluster"] else ""))
    pd.DataFrame(rows)[cq.columns].to_csv(ATLAS_DIR / "cluster_833.qtl.tsv", sep="\t", index=False)
    return {f.name: sum(1 for _ in open(f)) - 1 for f in sorted(ATLAS_DIR.iterdir())}

if __name__ == "__main__":
    print(build())
