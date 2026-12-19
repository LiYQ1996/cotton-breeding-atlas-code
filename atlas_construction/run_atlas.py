#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Legacy merging rule, kept as the comparator of analysis/02_merge_rule_comparison.

Same-trait detection events of all cohorts are merged in one pass when they share at least SHARE_MIN
clump-member SNPs or when the clump interval of one event contains that of the other. The atlas itself
merges on measured linkage disequilibrium between lead SNPs; this rule is not used to build it."""
from collections import defaultdict

from sop_merge import DSU, SHARE_MIN, finalize

def merge_trait_crosspop(events):
    """Same trait, all cohorts: connected components of events that share at least SHARE_MIN member SNPs
       or whose clump intervals (m_min, m_max) are nested. Chromosomes are never joined. SHARE_MIN == 1 uses
       an inverted index; larger values fall back to pairwise comparison."""
    by_chr = defaultdict(list)
    for e in events: by_chr[e['chr']].append(e)
    qtls = []
    for chrom, evs in by_chr.items():
        dsu = DSU(len(evs))
        # (1) shared member SNPs
        if SHARE_MIN == 1:
            member_to_idx = defaultdict(list)
            for i, e in enumerate(evs):
                for m in e['members']:
                    member_to_idx[m].append(i)
            for idxs in member_to_idx.values():
                for k in range(1, len(idxs)):
                    dsu.union(idxs[0], idxs[k])
        else:
            for i in range(len(evs)):
                mi = evs[i]['members']
                for j in range(i+1, len(evs)):
                    if len(mi & evs[j]['members']) >= SHARE_MIN:
                        dsu.union(i, j)
        # (2) interval containment: the whole clump interval of one event lies inside that of another.
        #     Two separate large clumps that only overlap at their edges are not joined, so loci are not chained end to end.
        for i in range(len(evs)):
            lo_i, hi_i = evs[i]['m_min'], evs[i]['m_max']
            for j in range(i+1, len(evs)):
                lo_j, hi_j = evs[j]['m_min'], evs[j]['m_max']
                if (lo_i <= lo_j and hi_j <= hi_i) or (lo_j <= lo_i and hi_i <= hi_j):
                    dsu.union(i, j)
        comp = defaultdict(list)
        for i, e in enumerate(evs): comp[dsu.find(i)].append(e)
        for grp in comp.values():
            qtls.append(finalize(grp, chrom, scope_tag="atlas"))
    return qtls

