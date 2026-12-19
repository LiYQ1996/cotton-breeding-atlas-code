#!/usr/bin/env python3
"""Reservoir loci in the field and across breeding periods. Read only; writes next to this script.

1. Field validation of the reservoir: directional consistency, significance and effect size in the 600-accession
   panel (../validation_lmm/perqtl.tsv, M0 raw means and M2 mixed model) for QTLs of the three reservoir clusters
   against the other clusters, and for Elite alleles below 0.5 in the Modern pool.
2. Lint percentage QTLs at and away from antagonistic hubs (Table S19d): Elite-allele frequency change split into
   Ancestral->Founder, Founder->Improvement and Improvement->Modern.
3. All traits: QTLs with an antagonistic partner (Elite-allele rule, ../../11_hub_direction/pair_labels.tsv)
   against QTLs without one. Signed change cancels across the two sides of an antagonistic hub, so the test uses the
   absolute change, permuted within trait x Ancestral-frequency quintile. Signed change is shown per trait.
"""
import collections
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import mannwhitneyu, fisher_exact, binomtest, spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AN = ROOT / 'analysis'
wb = openpyxl.load_workbook(ROOT / 'output' / 'tables' / 'Supplementary_Tables_S1-S19.xlsx', read_only=True)
RNG = np.random.default_rng(20261124)
out = []
def log(x=''):
    out.append(str(x)); print(x)

def table(name):
    R = list(wb[name].iter_rows(values_only=True))
    i = next(k for k, r in enumerate(R) if r and r[0] and k > 1 and R[k - 1][0] is None)
    return pd.DataFrame([r for r in R[i + 1:] if r and r[0]], columns=R[i])

s17 = table('Table S17')
for c in ['freq_Ancestral', 'freq_Founder', 'freq_Improvement', 'freq_Modern']:
    s17[c] = pd.to_numeric(s17[c], errors='coerce')
clus = table('Table S16b')
reservoir_labels = set(clus.loc[clus.Reservoir == 'yes', 'Cluster_label'])
s17['reservoir'] = s17.Cluster_label.isin(reservoir_labels)
s17['below05'] = s17.freq_Modern < 0.5
s17 = s17.set_index('QTL_ID')
log(f'reservoir clusters: {sorted(reservoir_labels)}; QTLs {int(s17.reservoir.sum())}; below 0.5 in Modern {int(s17.below05.sum())}')

# ------------------------------------------------------------------ 1. reservoir in the field trials
v = pd.read_csv(HERE.parent / 'validation_lmm' / 'perqtl.tsv', sep='\t').set_index('QTL_ID')
v = v.join(s17[['reservoir', 'below05', 'Cluster_label']])
def summ(d, m):
    x = d.dropna(subset=[f'{m}_consistent'])
    k, n = int(x[f'{m}_consistent'].sum()), len(x)
    s = int(x[f'{m}_significant'].sum())
    return k, n, s, x[f'{m}_delta_std'].median()
log('\n1. Field validation of the reservoir')
for flag, lbl in (('reservoir', 'reservoir clusters'), ('below05', 'Elite allele below 0.5 in Modern')):
    for m, mlbl in (('M0', 'raw means'), ('M2', 'mixed model')):
        a, b = summ(v[v[flag]], m), summ(v[~v[flag]], m)
        p = fisher_exact([[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]])[1]
        log(f'  {lbl}, {mlbl}: consistent {a[0]}/{a[1]} = {a[0]/a[1]:.1%} (binomial P = {binomtest(a[0], a[1]).pvalue:.1e}), '
            f'significant {a[2]/a[1]:.1%}, median effect {a[3]:.3f} SD | others {b[0]}/{b[1]} = {b[0]/b[1]:.1%}, '
            f'significant {b[2]/b[1]:.1%}, median effect {b[3]:.3f} SD | Fisher P = {p:.2g}')
log('  by cluster (M2): ' + '; '.join(
    f'{c}: {int(g.M2_consistent.sum())}/{g.M2_consistent.notna().sum()} = {g.M2_consistent.mean():.0%}'
    for c, g in v.groupby('Cluster_label')))
log('  reservoir by trait (M2, traits with >= 5 testable reservoir QTLs):')
for t, g in v[v.reservoir].groupby('trait'):
    g = g.dropna(subset=['M2_consistent'])
    if len(g) >= 5:
        o = v[(~v.reservoir) & (v.trait == t)].dropna(subset=['M2_consistent'])
        log(f'    {t}: reservoir {int(g.M2_consistent.sum())}/{len(g)} = {g.M2_consistent.mean():.0%}'
            f' | others {int(o.M2_consistent.sum())}/{len(o)} = {o.M2_consistent.mean():.0%}')
log('  reservoir by evidence class (M2): ' + '; '.join(
    f'{c}: {int(g.M2_consistent.sum())}/{g.M2_consistent.notna().sum()}' for c, g in v[v.reservoir].groupby('evidence_class')))

# ------------------------------------------------------------------ 2. lint percentage by period
s19d = table('Table S19d')
for c in ['freq_Ancestral', 'freq_Founder', 'freq_Improvement', 'freq_Modern', 'change']:
    s19d[c] = pd.to_numeric(s19d[c], errors='coerce')
s19d['hub'] = s19d.group == 'antagonistic hub'
steps = [('A->F', 'freq_Ancestral', 'freq_Founder'), ('F->I', 'freq_Founder', 'freq_Improvement'),
         ('I->M', 'freq_Improvement', 'freq_Modern'), ('A->M', 'freq_Ancestral', 'freq_Modern')]
log('\n2. Lint percentage QTLs: mean Elite-allele change by period (23 at antagonistic hubs vs 54 others)')
for name, a, b in steps:
    d = s19d[b] - s19d[a]
    x, y = d[s19d.hub].dropna(), d[~s19d.hub].dropna()
    log(f'  {name}: hubs {x.mean():+.3f} (n = {len(x)}), others {y.mean():+.3f} (n = {len(y)}), '
        f'difference {y.mean() - x.mean():+.3f}, Mann-Whitney P = {mannwhitneyu(x, y).pvalue:.3g}')
nd = s19d[s19d.Chr != 'D03']
for name, a, b in steps:
    d = nd[b] - nd[a]
    x, y = d[nd.hub].dropna(), d[~nd.hub].dropna()
    log(f'    without D03 {name}: hubs {x.mean():+.3f} (n = {len(x)}), others {y.mean():+.3f} (n = {len(y)}), '
        f'P = {mannwhitneyu(x, y).pvalue:.3g}')
log('  mean frequency by period: ' + '; '.join(
    f'{"hubs" if h else "others"} ' + ' -> '.join(f'{g[c].mean():.2f}' for c in
    ['freq_Ancestral', 'freq_Founder', 'freq_Improvement', 'freq_Modern']) for h, g in s19d.groupby('hub')))

# ------------------------------------------------------------------ 3. all traits
pairs = pd.read_csv(AN / '11_hub_direction' / 'pair_labels.tsv', sep='\t')
ant = set(pairs.loc[pairs.allele_rule == 'antagonistic', 'qtl1']) | set(pairs.loc[pairs.allele_rule == 'antagonistic', 'qtl2'])
inhub = set(pairs.qtl1) | set(pairs.qtl2)
f = s17.copy()
f['group'] = np.where(f.index.isin(ant), 'antagonistic', np.where(f.index.isin(inhub), 'synergistic hub only', 'not in a hub'))
assert (f[(f.Trait == 'LP')].group == 'antagonistic').sum() == 23
f['abs_AM'] = (f.freq_Modern - f.freq_Ancestral).abs()
f['q'] = pd.qcut(f.freq_Ancestral.rank(method='first'), 5, labels=False)
log(f'\n3. All traits: {int((f.group == "antagonistic").sum())} QTLs with an antagonistic partner, '
    f'{int((f.group == "synergistic hub only").sum())} in synergistic hubs only, {int((f.group == "not in a hub").sum())} outside hubs')
for name, a, b in steps:
    d = (f[b] - f[a]).abs()
    log(f'  |change| {name}: antagonistic {d[f.group == "antagonistic"].mean():.3f}, '
        f'synergistic hub only {d[f.group == "synergistic hub only"].mean():.3f}, not in a hub {d[f.group == "not in a hub"].mean():.3f}')
g = f.dropna(subset=['abs_AM'])
lab = (g.group == 'antagonistic').values
strata = (g.Trait.astype(str) + '|' + g.q.astype(str)).values
obs = g.abs_AM.values[~lab].mean() - g.abs_AM.values[lab].mean()
idx = collections.defaultdict(list)
for i, s in enumerate(strata):
    idx[s].append(i)
null = []
for _ in range(20000):
    perm = lab.copy()
    for s, ii in idx.items():
        perm[ii] = RNG.permutation(lab[ii])
    null.append(g.abs_AM.values[~perm].mean() - g.abs_AM.values[perm].mean())
null = np.array(null)
log(f'  |change A->M|, others minus antagonistic = {obs:+.3f}; permutation within trait x Ancestral-frequency quintile, '
    f'one-sided P = {(1 + (null >= obs).sum()) / (1 + len(null)):.3g}')
for name, a, b in steps[:3]:
    d = (g[b] - g[a]).abs().values
    o = d[~lab].mean() - d[lab].mean()
    nl = []
    for _ in range(5000):
        perm = lab.copy()
        for s, ii in idx.items():
            perm[ii] = RNG.permutation(lab[ii])
        nl.append(d[~perm].mean() - d[perm].mean())
    log(f'    {name}: others minus antagonistic {o:+.3f}, one-sided P = {(1 + (np.array(nl) >= o).sum()) / (1 + len(nl)):.3g}')
log('  signed change A->M by trait (antagonistic | not antagonistic; traits with >= 5 antagonistic QTLs):')
rows = []
for t, h in f.groupby('Trait'):
    a_, o_ = h[h.group == 'antagonistic'], h[h.group != 'antagonistic']
    if len(a_) >= 5:
        da, do = (a_.freq_Modern - a_.freq_Ancestral).dropna(), (o_.freq_Modern - o_.freq_Ancestral).dropna()
        p = mannwhitneyu(da, do).pvalue if len(do) >= 5 else float('nan')
        rows.append((t, len(da), da.mean(), len(do), do.mean(), p))
        log(f'    {t}: {da.mean():+.3f} (n = {len(da)}) | {do.mean():+.3f} (n = {len(do)}), Mann-Whitney P = {p:.3g}')
f[['Trait', 'Cluster_label', 'group', 'freq_Ancestral', 'freq_Founder', 'freq_Improvement', 'freq_Modern']].to_csv(
    HERE / 'qtl_groups.tsv', sep='\t')
(HERE / 'summary.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
