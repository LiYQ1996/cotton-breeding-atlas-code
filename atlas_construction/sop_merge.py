#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parser and same-trait merging of PLINK clump files for the seven GWAS cohorts.

This module parses .clumped files into detection events, merges events of one trait within a cohort
across environments by connected components of shared clump-member SNPs, and summarizes each
merged locus (finalize). All parameters are fixed here and reported in Methods.
"""
import os, re, glob
from collections import defaultdict
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "data", "clump_result")

# ---------------- parameters (reported in Methods) ----------------
SHARE_MIN   = 1                 # events sharing at least one clump-member SNP are merged
SPAN_CAP_BP = 6_500_000         # flag only: a single clump can span about 6 Mb, so wider loci are marked, not split
MEAN_TOKENS = {"AVE", "AVG", "MEAN", "BLUP", "BLUE"}

# seven cohorts -> directories of .clumped files
COHORTS = {
    "DXM":     "1_DXM_1688/clumped",
    "FL258":   "2_FL_258/clumped",
    "HZG":     "3_HZG_486/clumped",
    "MZY419":  "4_MZY_419/clumped",
    "MZY1081": "5_MZY_1081/clumped",
    "ZXL":     "7_ZXL/clumped",
    "MAGIC":   "8_MAGIC_920/clumped",
}

# compound trait names that contain an underscore (matched before the first-token rule)
COMPOUND_TRAITS = ["C18_1", "C18_2", "HUANG_index", "HUANG_rate", "KU_index", "KU_rate"]
# spelling normalized across files (YILED is a typo in the MAGIC file names)
TRAIT_FIX = {"YILED": "YIELD"}
# file stems that cannot be decoded and are skipped (unnamed PLINK output)
SKIP_STEMS = {"plink"}

_POS_RE = re.compile(r'__(\d+)$')

def snp_pos(snp):
    m = _POS_RE.search(snp)
    return int(m.group(1)) if m else None

def decode_name(stem):
    """Return (trait, env_raw) parsed from a file stem, or (None, None) if it cannot be decoded."""
    if stem in SKIP_STEMS:
        return None, None
    s = stem.replace('-', '_')          # MZY_419 BW-AY-14 / ZXL FL-AVG -> underscores
    if s.endswith('_clump'):            # MZY_1081 FL_clump
        s = s[:-len('_clump')]
    for ct in COMPOUND_TRAITS:
        if s == ct or s.startswith(ct + '_'):
            trait, env = ct, s[len(ct):].lstrip('_')
            break
    else:
        toks = s.split('_')
        trait, env = toks[0], '_'.join(toks[1:])
    trait = TRAIT_FIX.get(trait, trait)
    return trait, (env if env else 'MEAN')

def normalize_env(trait, env):
    """Fold every multi-environment mean label and bare trait name into {trait}__MEAN."""
    up = env.upper()
    if env == 'MEAN' or up == trait.upper():
        return f"{trait}__MEAN"
    if any(t in MEAN_TOKENS for t in up.split('_')):   # any token is AVE, AVG, MEAN, BLUP or BLUE
        return f"{trait}__MEAN"
    return env

def parse_clumped(path, cohort):
    stem = os.path.basename(path)[:-len(".clumped")]
    trait, env_raw = decode_name(stem)
    if trait is None:
        return [], stem                # skipped file
    env = normalize_env(trait, env_raw)
    df = pd.read_csv(path, sep=r'\s+', engine='python', skipinitialspace=True)
    events = []
    for _, r in df.iterrows():
        idx = str(r['SNP'])
        members = {idx}
        sp2 = r.get('SP2')
        if isinstance(sp2, str) and sp2.strip().upper() != 'NONE':
            for tok in re.split(r'[,\s]+', sp2.strip()):
                if tok:
                    members.add(tok.split('(')[0])
        pos = [p for p in (snp_pos(s) for s in members) if p is not None]
        events.append(dict(cohort=cohort, trait=trait, env=env, file=stem,
                           chr=str(r['CHR']), peak=idx, bp=int(r['BP']), p=float(r['P']),
                           members=members,
                           m_min=min(pos) if pos else int(r['BP']),
                           m_max=max(pos) if pos else int(r['BP']),
                           n_members=len(members)))
    return events, None

class DSU:
    def __init__(self, n): self.p = list(range(n))
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def union(self, a, b): self.p[self.find(a)] = self.find(b)

def merge_events(events, scope_tag):
    """Within one trait: events that share at least SHARE_MIN member SNPs, or whose clump interval contains
    the other, are joined by union-find. Events on different chromosomes are never merged."""
    by_chr = defaultdict(list)
    for e in events: by_chr[e['chr']].append(e)
    out = []
    for chrom, evs in by_chr.items():
        dsu = DSU(len(evs))
        for i in range(len(evs)):
            mi = evs[i]['members']
            for j in range(i+1, len(evs)):
                if len(mi & evs[j]['members']) >= SHARE_MIN:
                    dsu.union(i, j)
        # interval containment: the whole clump interval of one event lies inside another (no end-to-end chaining)
        for i in range(len(evs)):
            lo_i, hi_i = evs[i]['m_min'], evs[i]['m_max']
            for j in range(i+1, len(evs)):
                lo_j, hi_j = evs[j]['m_min'], evs[j]['m_max']
                if (lo_i <= lo_j and hi_j <= hi_i) or (lo_j <= lo_i and hi_i <= hi_j):
                    dsu.union(i, j)
        comp = defaultdict(list)
        for i, e in enumerate(evs): comp[dsu.find(i)].append(e)
        for grp in comp.values():
            out.append(finalize(grp, chrom, scope_tag))
    return out

SUBPEAK_KB = 200_000      # secondary peaks within 200 kb are one secondary peak

def finalize(grp, chrom, scope_tag):
    allm = set().union(*[e['members'] for e in grp])
    pos = [p for p in (snp_pos(s) for s in allm) if p is not None]
    start, end = min(pos), max(pos)
    best = min(grp, key=lambda e: e['p'])     # the most significant event of the trait is the lead
    # secondary peaks (Sub_peaks): clump index SNPs, genome-wide significant by construction, that lie
    # outside the LD span [best.m_min, best.m_max] of the lead clump; peaks inside the span are not independent
    m_lo, m_hi = best['m_min'], best['m_max']
    cand = [e for e in grp if not (m_lo <= e['bp'] <= m_hi)]
    cand.sort(key=lambda e: e['bp'])
    sub_clusters = []                                     # candidates grouped within 200 kb, strongest kept
    for e in cand:
        if sub_clusters and e['bp'] - sub_clusters[-1]['last'] <= SUBPEAK_KB:
            c = sub_clusters[-1]
        else:
            c = dict(rep=e, envs=set()); sub_clusters.append(c)
        c['last'] = e['bp']
        if e['p'] < c['rep']['p']: c['rep'] = e
        c['envs'].add(e['env'])
    sub_clusters.sort(key=lambda c: c['rep']['p'])
    sub_str = "; ".join(f"{c['rep']['peak']}({c['rep']['p']:.1e};{len(c['envs'])}env)"
                        for c in sub_clusters)
    return dict(scope=scope_tag, chr=chrom, start=start, end=end, span_bp=end-start,
                sub_peaks=sub_str, n_sub_peaks=len(sub_clusters),
                peak=best['peak'], p=best['p'], trait=grp[0]['trait'],
                n_events=len(grp),
                env_num=len({e['env'] for e in grp}),
                env_num_real=len({e['env'] for e in grp if not e['env'].endswith('__MEAN')}),
                environments=sorted({e['env'] for e in grp}),
                cohorts=sorted({e['cohort'] for e in grp}),
                n_cohorts=len({e['cohort'] for e in grp}),
                n_members=len(allm),
                members=allm,
                over_span_cap=(end-start) > SPAN_CAP_BP)

def load_cohort(cohort):
    cdir = os.path.join(ROOT, COHORTS[cohort])
    files = sorted(glob.glob(os.path.join(cdir, "*.clumped")))
    events, skipped = [], []
    for f in files:
        evs, skip = parse_clumped(f, cohort)
        if skip: skipped.append(skip)
        events.extend(evs)
    return events, skipped
