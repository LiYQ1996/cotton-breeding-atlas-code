#!/usr/bin/env python3
"""Number of distinct genotypes among the GWAS accessions of the seven cohorts.

The 4,630 genotyped samples comprise 4,211 sequenced accessions (DXM1688 1,199; FL258 258; HZG486 486;
MAGIC920 920; MZY1081 1,081; ZXL267 267) plus the 419 MZY419 accessions, which are a subset of MZY1081 by design.
Genotypes: joint.pruned of 28_core_pop_PCA/work/10_gwas_matched_pca (GWAS genotypes of each cohort, 493,032
LD-pruned SNPs); only SNPs heterozygous in <= 5% and called in >= 50% of the GWAS accessions are used (version 2;
the first run on every 5th SNP, summary_allsites.txt, was dominated by pseudo-heterozygous sites). Identity by state on allele dosage over sites observed in both
accessions, 1 - sum|gi - gj| / (2n), as in 04_identity and 30_GS_benchmark; pairs with fewer than 500 shared
sites are not compared. Accessions are grouped by single linkage at identity >= 0.98 (the panel de-duplication
threshold) and, for reference, >= 0.95 and >= 0.99.
"""
import collections
import numpy as np

P = '/path/to/joint_pca/10_gwas_matched_pca/joint.pruned'
OUT = '/path/to/work/unique_genotypes'
MAXHET = 0.05   # pseudo-SNPs from homeologous mapping are heterozygous in most accessions; keep sites called heterozygous in <= 5%
LUT = np.array([2, -1, 1, 0], dtype=np.int8)
fam = [l.split()[1] for l in open(P + '.fam')]
n = len(fam); nb = (n + 3) // 4
nsnp = sum(1 for _ in open(P + '.bim'))
keep = [i for i, s in enumerate(fam) if '__' in s]
names = [fam[i] for i in keep]
coh = [s.split('__')[0] for s in names]
rows = np.arange(nsnp)
mm = np.memmap(P + '.bed', dtype=np.uint8, mode='r', offset=3).reshape(-1, nb)
G = []
for s in range(0, len(rows), 20000):
    raw = np.asarray(mm[rows[s:s + 20000]])
    codes = np.stack([(raw >> k) & 3 for k in (0, 2, 4, 6)], axis=2).reshape(len(raw), -1)[:, :n]
    g = LUT[codes][:, keep]
    o = (g >= 0).sum(axis=1)
    h = (g == 1).sum(axis=1) / np.maximum(o, 1)
    G.append(g[(h <= MAXHET) & (o >= 0.5 * g.shape[1])])
G = np.concatenate(G).T          # samples x SNPs
print(f'{len(names)} GWAS accessions, {G.shape[1]} SNPs', flush=True)
print('missing rate by cohort:', {c: round(float((G[[k for k, x in enumerate(coh) if x == c]] < 0).mean()), 3) for c in sorted(set(coh))}, flush=True)
oh = [(G == k).astype(np.float32) for k in (0, 1, 2)]
obs = oh[0] + oh[1] + oh[2]
N = obs @ obs.T
D = oh[0] @ oh[1].T + oh[1] @ oh[0].T + oh[1] @ oh[2].T + oh[2] @ oh[1].T + 2 * (oh[0] @ oh[2].T + oh[2] @ oh[0].T)
I = np.where(N >= 500, 1 - D / (2 * np.maximum(N, 1)), np.nan)
np.fill_diagonal(I, np.nan)

def groups(th):
    parent = list(range(len(names)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    ii, jj = np.where(np.triu(np.nan_to_num(I, nan=0) >= th, 1))
    for a, b in zip(ii, jj):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    g = collections.defaultdict(list)
    for k in range(len(names)):
        g[find(k)].append(k)
    return list(g.values()), list(zip(ii, jj))

lines = []
for th in (0.95, 0.98, 0.99):
    gs, pairs = groups(th)
    within = sum(coh[a] == coh[b] for a, b in pairs)
    cross = collections.Counter('-'.join(sorted((coh[a], coh[b]))) for a, b in pairs if coh[a] != coh[b])
    multi = [g for g in gs if len(g) > 1]
    cross_groups = sum(len({coh[k] for k in g}) > 1 for g in gs)
    per = {c: len({tuple(g) for g in gs for k in g if coh[k] == c}) for c in sorted(set(coh))}
    lines.append(f'identity >= {th}: {len(gs)} distinct genotypes among {len(names)} accessions; '
                 f'{len(pairs)} pairs ({within} within a cohort, {len(pairs) - within} across cohorts); '
                 f'{len(multi)} groups with > 1 accession, {cross_groups} spanning cohorts')
    lines.append(f'   cross-cohort pairs: {dict(cross)}')
    lines.append(f'   distinct genotypes touched per cohort: {per}')
    if th == 0.98:
        with open(f'{OUT}/groups_098.tsv', 'w') as f:
            f.write('group\taccession\tcohort\n')
            for gi, g in enumerate(sorted(multi, key=len, reverse=True)):
                for k in g:
                    f.write(f'{gi + 1}\t{names[k]}\t{coh[k]}\n')
vals = I[np.triu_indices(len(names), 1)]
vals = vals[~np.isnan(vals)]
lines.append('identity distribution (all pairs): ' + ', '.join(f'q{q} = {np.quantile(vals, q):.3f}' for q in (0.5, 0.99, 0.999, 0.9999)))
lines.append('pairs by identity bin: ' + ', '.join(f'[{a},{b}): {int(((vals >= a) & (vals < b)).sum())}' for a, b in
             ((0.90, 0.93), (0.93, 0.95), (0.95, 0.97), (0.97, 0.98), (0.98, 0.99), (0.99, 1.01))))
print('\n'.join(lines))
open(f'{OUT}/summary.txt', 'w').write('\n'.join(lines) + '\n')
