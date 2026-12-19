#!/usr/bin/env python3
"""Field validation of Elite alleles with population structure taken into account.

Fiber quality traits (FL, FS, FM, FE, FU) are tested at Yazhou 2024, Shihezi 2025 and Wensu 2025.

The submitted R2 test (05_validation_recompute.py, step 4) compares raw Elite and Bad group means in each
environment of the 600-accession panel. Here the same QTLs, labels, phenotypes and environments are refitted

  M0  raw Elite-minus-Bad mean difference (reproduces 05, step 4 and step 5)
  M1  ordinary least squares with the three principal components used as covariates in the panel GWAS
  M2  mixed model with the panel kinship (emmax-kin BN matrix) and the same three PCs, EMMAX style:
      the variance ratio is estimated by REML under the null model of each environment and held fixed.

In M1 and M2 every phenotyped accession enters, coded by indicators for Elite, Mid and missing label
(Bad is the baseline), so the Elite-minus-Bad contrast is estimated under one covariance matrix per environment.
A QTL is directionally consistent when the Elite-minus-Bad estimate averaged over its environments is in the
favorable direction (as in 05). It is significant when the inverse-variance combined estimate over its
environments is favorable with z >= 1.96.

Baseline: random genome-wide SNPs (every 200th site of the panel tped, MAF >= 0.05, missing <= 0.2, at least
1 Mb from every atlas lead). For each tested QTL, the 20 nearest SNP orientations are drawn by
  (a) frequency of the pseudo-Elite homozygote among the two homozygotes, and
  (b) that frequency plus the correlation of the pseudo-Elite indicator with PC1-PC3,
and tested on the trait and environments of that QTL with M0 and M2.

Effect size: panel effect (M2 estimate / phenotype SD, averaged over environments, oriented favorable)
against the discovery effect SE_2_std of Table S9 (Bad to Elite, in within-environment SD), oriented favorable
in the same way.
"""
import csv, os, sys, math, collections, json
import numpy as np
from scipy.stats import binomtest, spearmanr, pearsonr, fisher_exact

ROOT = '/path/to/panel_analysis'
sys.path.insert(0, f'{ROOT}/scripts')
from xlsx_read import read_xlsx

W = f'{ROOT}/work'
OUT = f'{W}/validation_lmm'
IN = f'{ROOT}/00_inputs'
PD = f'{IN}/pheno_600_corrected/emmax_in_trait'
G = '/path/to/panel_gwas'
IDW = '/path/to/panel_genotypes'
FILES = {'FL': ['FL_YZ_2024', 'FL_SHZ_2025', 'FL_WS_2025'], 'FS': ['FS_YZ_2024', 'FS_SHZ_2025', 'FS_WS_2025'],
         'FE': ['FE_YZ_2024', 'FE_SHZ_2025', 'FE_WS_2025'], 'FM': ['FM_YZ_2024', 'FM_SHZ_2025', 'FM_WS_2025'],
         'FU': ['FU_YZ_2024', 'FU_SHZ_2025', 'FU_WS_2025'], 'LP': ['LP_YZ_2024', 'LP_SHZ_2025'], 'BW': ['BW_SHZ_2025'],
         'BN': ['BN_WS_2025'], 'PH': ['PH_WS_2025'], 'FFBP': ['FFBP_WS_2025'], 'HFFBF': ['HFFBP_WS_2025'],
         'FT': ['FT_Avg_YZ', 'FT_Avg_SHZ', 'FT_Avg_WS'], 'VW': ['VW_DI_2025']}
MISS = {'NA', '-9', '-9.0', '', '-9.00', 'nan'}
RNG = np.random.default_rng(20261124)
K_MATCH = 20

lines = []
def log(x=''):
    lines.append(str(x)); print(x, flush=True)

# ---------------------------------------------------------------- inputs
tfam = [l.split()[1] for l in open(f'{G}/emmax_in.tfam')]
tix = {s: i for i, s in enumerate(tfam)}
K = np.loadtxt(f'{G}/emmax_in.BN.kinf')
assert K.shape == (600, 600)
ev = {l.split()[1]: [float(x) for x in l.split()[2:5]] for l in open(f'{G}/emmax_in.eigenvec')}
PC = np.array([ev[s] for s in tfam])

rows17 = list(read_xlsx(f'{IN}/submitted_tables/Table_S17_trait_favorable_direction.xlsx').values())[0]
i17 = next(k for k, r in enumerate(rows17) if r and r[0] == 'Trait code')
HIGHER = {r[0] for r in rows17[i17 + 1:] if r and r[0] and r[2] == 'Higher'}

rows18 = list(read_xlsx(f'{IN}/submitted_tables/Table_S18_sample_haplotype_genotypes.xlsx').values())[0]
i0 = next(k for k, r in enumerate(rows18) if r and r[0] == 'SMP_ID')
qids = rows18[i0][1:]
lab = collections.defaultdict(dict)
for r in rows18[i0 + 1:]:
    if r and r[0]:
        for q, v in zip(qids, r[1:] + [''] * (len(qids) - len(r) + 1)):
            lab[q][r[0]] = v
atlas = {r['QTL_ID']: r for r in csv.DictReader(open(f'{IN}/atlas_frozen_2026-06-09/QTL_atlas_v3_typed.tsv'), delimiter='\t')}
s9 = {r['QTL_ID']: r for r in csv.DictReader(open(f'{W}/inputs/s9_effects.tsv'), delimiter='\t')}

# unseen, de-duplicated accessions (same rule as 05, step 5)
best = collections.defaultdict(float)
for path in (f'{IDW}/core_best_match.tsv', f'{ROOT}/04_identity/core_best_match_FL258.tsv'):
    for r in csv.DictReader(open(path), delimiter='\t'):
        s = r['core'].replace('CORE__', '')
        best[s] = max(best[s], float(r['identity']))
parent = {}
def find(x):
    parent.setdefault(x, x)
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
for r in csv.DictReader(open(f'{IDW}/identity_pairs.tsv'), delimiter='\t'):
    if r['sample1'].startswith('CORE__') and r['sample2'].startswith('CORE__') and float(r['identity']) >= 0.98:
        a, b = find(r['sample1'][6:]), find(r['sample2'][6:])
        parent[max(a, b)] = min(a, b)
rep = {}
for s in sorted(best):
    rep.setdefault(find(s), s)
unseen = {s for s in rep.values() if best[s] < 0.95}

def pheno(name):
    d = {}
    for line in open(f'{PD}/{name}.txt'):
        p = line.split()
        if len(p) >= 3 and p[2] not in MISS:
            try:
                d[p[0]] = float(p[2])
            except ValueError:
                pass
    return d

# ---------------------------------------------------------------- per-environment model
class Env:
    """Null model of one environment on a sample set; rotations for GLS with fixed variance ratio."""
    def __init__(self, name, keep=None):
        ph = pheno(name)
        self.samples = [s for s in tfam if s in ph and (keep is None or s in keep)]
        idx = np.array([tix[s] for s in self.samples])
        self.y = np.array([ph[s] for s in self.samples])
        self.sd = self.y.std(ddof=1)
        self.n = len(self.samples)
        self.C = np.column_stack([np.ones(self.n), PC[idx]])
        Kn = K[np.ix_(idx, idx)]
        s, U = np.linalg.eigh(Kn)
        self.s, self.U = np.clip(s, 0, None), U
        self.delta = self._reml()
        self.w = 1.0 / (self.s + self.delta)
        self.yr = U.T @ self.y
        self.Cr = U.T @ self.C

    def _reml(self):
        y, C = self.y, self.C
        yr, Cr = self.U.T @ y, self.U.T @ C
        n, p = C.shape
        def nll(ld):
            d = math.exp(ld); w = 1.0 / (self.s + d)
            A = Cr.T @ (Cr * w[:, None]); b = Cr.T @ (yr * w)
            beta = np.linalg.solve(A, b); r = yr - Cr @ beta
            sig2 = (r * r * w).sum() / (n - p)
            return 0.5 * ((n - p) * math.log(sig2) - np.log(w).sum() + np.linalg.slogdet(A)[1])
        grid = np.linspace(-6, 6, 121)
        v = [nll(g) for g in grid]
        g0 = grid[int(np.argmin(v))]
        fine = np.linspace(g0 - 0.1, g0 + 0.1, 41)
        return math.exp(fine[int(np.argmin([nll(g) for g in fine]))])

    def contrast(self, labels, model):
        """Elite-minus-Bad estimate, SE, t; labels: dict sample -> Elite/Mid/Bad/other."""
        L = np.array([labels.get(s, '') for s in self.samples])
        e, b = L == 'Elite', L == 'Bad'
        if e.sum() < 5 or b.sum() < 5:
            return None
        if model == 'M0':
            ye, yb = self.y[e], self.y[b]
            d = ye.mean() - yb.mean()
            se = math.sqrt(ye.var(ddof=1) / len(ye) + yb.var(ddof=1) / len(yb))
            return d, se, (d / se if se else 0.0), int(e.sum()), int(b.sum())
        m = L == 'Mid'; o = ~(e | b | m)
        cols = [e.astype(float)] + [x.astype(float) for x in (m, o) if x.any()]
        Z = np.column_stack(cols)
        if model == 'M1':
            X = np.column_stack([self.C, Z]); w = np.ones(self.n); y = self.y
        else:
            X = np.column_stack([self.Cr, self.U.T @ Z]); w = self.w; y = self.yr
        A = X.T @ (X * w[:, None]); bvec = X.T @ (y * w)
        try:
            Ai = np.linalg.inv(A)
        except np.linalg.LinAlgError:
            return None
        beta = Ai @ bvec; r = y - X @ beta
        sig2 = (r * r * w).sum() / (self.n - X.shape[1])
        j = self.C.shape[1]
        se = math.sqrt(sig2 * Ai[j, j])
        return beta[j], se, beta[j] / se, int(e.sum()), int(b.sum())

def run(labels_by_q, trait_by_q, envs, model):
    """Per QTL: mean estimate over environments, combined z, oriented to the favorable direction."""
    out = {}
    for q, labels in labels_by_q.items():
        t = trait_by_q[q]
        res = [(envs[nm], envs[nm].contrast(labels, model)) for nm in FILES[t] if nm in envs]
        res = [(E, r) for E, r in res if r]
        if not res:
            continue
        sgn = 1 if t in HIGHER else -1
        d = np.mean([r[0] for _, r in res]) * sgn
        dstd = np.mean([r[0] / E.sd for E, r in res]) * sgn
        wts = np.array([1 / r[1] ** 2 for _, r in res]); est = np.array([r[0] for _, r in res])
        z = sgn * (wts * est).sum() / wts.sum() / math.sqrt(1 / wts.sum())
        tmax = max((r[2] for _, r in res), key=abs) * sgn
        out[q] = dict(trait=t, n_env=len(res), d=d, dstd=dstd, z=z, tmax=tmax,
                      correct=int(d > 0), sig=int(z >= 1.96), nE=res[-1][1][3], nB=res[-1][1][4])
    return out

def rate(res, sel=lambda q, r: True, key='correct'):
    s = [r for q, r in res.items() if sel(q, r)]
    k = sum(r[key] for r in s); n = len(s)
    return (k, n, k / n if n else float('nan'), binomtest(k, n, 0.5).pvalue if n else float('nan'))

def fmt(x):
    k, n, p, pv = x
    return f'{k}/{n} = {p:.1%} (binomial P = {pv:.1e})'

# ---------------------------------------------------------------- atlas QTLs
v3 = {q: lab[q] for q in qids if q in atlas and atlas[q]['Trait'] in FILES}
trait = {q: atlas[q]['Trait'] for q in v3}
def tier(q):
    a = atlas[q]
    if int(a['N_cohorts'] or 0) >= 2:
        return 'two or more cohorts'
    f = int(a['ENV_NUM_real_field'] or 0)
    return 'several environments, one cohort' if f >= 2 else ('single environment' if f == 1 else 'mean phenotypes only')

envs_all = {nm: Env(nm) for t in FILES for nm in FILES[t] if os.path.exists(f'{PD}/{nm}.txt')}
envs_unseen = {nm: Env(nm, keep=unseen) for nm in envs_all}
log('variance ratio delta = sigma_e^2 / sigma_g^2 by environment (all | unseen):')
for nm in envs_all:
    log(f'  {nm}: n = {envs_all[nm].n}, delta = {envs_all[nm].delta:.3g} | n = {envs_unseen[nm].n}, delta = {envs_unseen[nm].delta:.3g}')

R = {}
for m in ('M0', 'M1', 'M2'):
    R[m] = run(v3, trait, envs_all, m)
    R[m + '_unseen'] = run(v3, trait, envs_unseen, m)

log('\n1. Directional consistency and significance, 13 traits')
for m, lbl in (('M0', 'raw means (submitted)'), ('M1', 'OLS + 3 PCs'), ('M2', 'LMM kinship + 3 PCs')):
    log(f'  {lbl}:')
    log(f'    all 600:     consistent {fmt(rate(R[m]))}; significant {fmt(rate(R[m], key="sig"))}')
    log(f'    279 unseen:  consistent {fmt(rate(R[m + "_unseen"]))}; significant {fmt(rate(R[m + "_unseen"], key="sig"))}')
both = [q for q in R['M0'] if q in R['M2']]
agree = sum(R['M0'][q]['correct'] == R['M2'][q]['correct'] for q in both)
log(f'  M0 and M2 give the same call at {agree}/{len(both)} QTLs; '
    f'M0 consistent -> M2 not: {sum(R["M0"][q]["correct"] and not R["M2"][q]["correct"] for q in both)}; '
    f'M0 not -> M2 consistent: {sum(not R["M0"][q]["correct"] and R["M2"][q]["correct"] for q in both)}')

log('\n2. By trait (M0 | M2)')
for t in FILES:
    log(f'  {t}: {fmt(rate(R["M0"], lambda q, r: r["trait"] == t))} | {fmt(rate(R["M2"], lambda q, r: r["trait"] == t))}')

log('\n3. By evidence class (M0 | M2, all 600)')
tiers = ['two or more cohorts', 'several environments, one cohort', 'single environment', 'mean phenotypes only']
for k in tiers:
    log(f'  {k}: {fmt(rate(R["M0"], lambda q, r: tier(q) == k))} | {fmt(rate(R["M2"], lambda q, r: tier(q) == k))}'
        f'; M2 significant {fmt(rate(R["M2"], lambda q, r: tier(q) == k, key="sig"))}')
for m in ('M0', 'M2'):
    s = [r['correct'] for q, r in R[m].items() if tier(q) == 'single environment']
    st = [r['correct'] for q, r in R[m].items() if tier(q) in tiers[:2]]
    log(f'  {m}: single-environment vs stable, Fisher P = {fisher_exact([[sum(s), len(s) - sum(s)], [sum(st), len(st) - sum(st)]])[1]:.1e}')

log('\n4. Effect size: panel (M2, SD units, favorable) vs discovery SE_2_std (Table S9, oriented favorable)')
qq = [q for q in R['M2'] if q in s9 and s9[q]['SE_2_std'] not in ('', 'None')]
# SE_2_std is Elite minus Bad in trait direction, so it is negative for traits whose favorable direction is lower.
# It is oriented here so that positive is favorable, as the panel effect is.
disc = np.array([float(s9[q]['SE_2_std']) * (1 if trait[q] in HIGHER else -1) for q in qq])
pan = np.array([R['M2'][q]['dstd'] for q in qq])
ok = np.isfinite(disc) & np.isfinite(pan)
disc, pan = disc[ok], pan[ok]
rho, prho = spearmanr(disc, pan); r_, pr = pearsonr(disc, pan)
slope = (disc * pan).sum() / (disc * disc).sum()
log(f'  n = {len(disc)}; Spearman rho = {rho:.3f} (P = {prho:.1e}); Pearson r = {r_:.3f} (P = {pr:.1e})')
log(f'  median discovery = {np.median(disc):.3f} SD; median panel = {np.median(pan):.3f} SD; '
    f'median ratio panel/discovery = {np.median(pan / disc):.3f}; slope through origin = {slope:.3f}')
for t in FILES:
    sel = np.array([trait[q] == t for q in np.array(qq)[ok]])
    if sel.sum() >= 10:
        rr = spearmanr(disc[sel], pan[sel])
        log(f'    {t}: n = {sel.sum()}, rho = {rr[0]:.2f} (P = {rr[1]:.1e}), median ratio = {np.median(pan[sel] / disc[sel]):.2f}')

# ---------------------------------------------------------------- random SNP baseline
log('\n5. Random-SNP baseline')
leads = collections.defaultdict(list)
for a in atlas.values():
    try:
        leads[a['Chr']].append(int(a['Peak_position']))
    except ValueError:
        pass
leads = {c: np.array(sorted(v)) for c, v in leads.items()}
dos, ids = [], []
for line in open(f'{OUT}/random_every200.tped'):
    p = line.split()
    sid = p[1]; chrom, pos = sid.split('__')[0], int(p[3])
    L = leads.get(chrom)
    if L is not None and len(L) and np.abs(L - pos).min() < 1_000_000:
        continue
    a = np.array(p[4:], dtype=np.int8).reshape(-1, 2)
    miss = (a == 0).any(axis=1)
    g = np.where(miss, -1, (a == 2).sum(axis=1))
    if miss.mean() > 0.2:
        continue
    af = g[~miss].mean() / 2
    if min(af, 1 - af) < 0.05:
        continue
    dos.append(g.astype(np.int8)); ids.append(sid)
D = np.array(dos)
log(f'  random SNPs kept: {len(ids)} (MAF >= 0.05, missing <= 0.2, >= 1 Mb from every atlas lead)')

def features(ind_e, ind_b):
    """Frequency of the pseudo-Elite homozygote among homozygotes and its correlation with PC1-3."""
    s = ind_e | ind_b
    f = ind_e.sum() / s.sum()
    x = ind_e[s].astype(float)
    rs = [np.corrcoef(x, PC[s, k])[0, 1] for k in range(3)]
    return [f] + rs

cand_feat, cand_key = [], []
for i in range(len(ids)):
    g = D[i]
    for orient in (0, 2):
        e, b = g == orient, g == 2 - orient
        if e.sum() >= 5 and b.sum() >= 5:
            cand_feat.append(features(e, b)); cand_key.append((i, orient))
cand_feat = np.array(cand_feat)
q_feat = {}
for q, L in v3.items():
    arr = np.array([L.get(s, '') for s in tfam])
    e, b = arr == 'Elite', arr == 'Bad'
    if e.sum() >= 5 and b.sum() >= 5:
        q_feat[q] = features(e, b)
QF = np.array(list(q_feat.values()))
scale = QF.std(axis=0)
log(f'  atlas QTL features (mean): freq {QF[:,0].mean():.2f}, r(PC1) {QF[:,0+1].mean():+.3f}, r(PC2) {QF[:,2].mean():+.3f}, r(PC3) {QF[:,3].mean():+.3f}')
log(f'  |r(PC1..3)| mean, atlas: {np.abs(QF[:,1:]).mean(axis=0).round(3).tolist()}; random: {np.abs(cand_feat[:,1:]).mean(axis=0).round(3).tolist()}')

def pseudo_labels(i, orient):
    g = D[i]
    return {s: ('Elite' if g[k] == orient else 'Bad' if g[k] == 2 - orient else ('Mid' if g[k] == 1 else ''))
            for k, s in enumerate(tfam)}

baseline = {}
for mname, cols in (('freq', [0]), ('freq+PC', [0, 1, 2, 3])):
    labels, tr, owner = {}, {}, {}
    for q, fq in q_feat.items():
        if q not in R['M0']:
            continue
        dist = np.sqrt((((cand_feat[:, cols] - np.array(fq)[cols]) / scale[cols]) ** 2).sum(axis=1))
        for j in np.argsort(dist)[:K_MATCH]:
            key = f'{q}|{j}'
            labels[key] = pseudo_labels(*cand_key[j]); tr[key] = trait[q]; owner[key] = q
    for m in ('M0', 'M2'):
        res = run(labels, tr, envs_all, m)
        by_q = collections.defaultdict(list)
        for key, r in res.items():
            by_q[owner[key]].append(r['correct'])
        qs = sorted(by_q)
        mean_rate = np.mean([np.mean(by_q[q]) for q in qs])
        draws = np.array([np.mean([by_q[q][RNG.integers(len(by_q[q]))] for q in qs]) for _ in range(2000)])
        obs = np.mean([R[m][q]['correct'] for q in qs])
        sig = np.mean([r['sig'] for r in res.values()])
        baseline[(mname, m)] = dict(n_qtl=len(qs), n_tests=len(res), mean=mean_rate,
                                    lo=np.quantile(draws, 0.025), hi=np.quantile(draws, 0.975),
                                    obs=obs, p_emp=(1 + (draws >= obs).sum()) / (1 + len(draws)), sig=sig)
        b = baseline[(mname, m)]
        log(f'  matched on {mname}, {m}: random consistent {b["mean"]:.1%} (95% of draws {b["lo"]:.1%}-{b["hi"]:.1%}; '
            f'{b["n_tests"]} tests over {b["n_qtl"]} QTLs), random significant {b["sig"]:.1%}; '
            f'atlas {b["obs"]:.1%}, empirical P = {b["p_emp"]:.1e}')
        for t in ('FL', 'FS', 'FM', 'LP', 'FE', 'FU'):
            qt = [q for q in qs if trait[q] == t]
            if qt:
                log(f'      {t}: random {np.mean([np.mean(by_q[q]) for q in qt]):.1%} vs atlas {np.mean([R[m][q]["correct"] for q in qt]):.1%} (n = {len(qt)})')

# ---------------------------------------------------------------- write
with open(f'{OUT}/perqtl.tsv', 'w') as f:
    keys = ['M0', 'M1', 'M2', 'M0_unseen', 'M2_unseen']
    f.write('\t'.join(['QTL_ID', 'trait', 'evidence_class', 'SE_2_std'] +
                      [f'{k}_{x}' for k in keys for x in ('n_env', 'nElite', 'nBad', 'delta', 'delta_std', 'z', 'consistent', 'significant')]) + '\n')
    for q in sorted(set(R['M0']) | set(R['M2'])):
        v = [q, trait[q], tier(q), s9.get(q, {}).get('SE_2_std', '')]
        for k in keys:
            r = R[k].get(q)
            v += [str(r['n_env']), str(r['nE']), str(r['nB']), f'{r["d"]:.5g}', f'{r["dstd"]:.4f}', f'{r["z"]:.3f}',
                  str(r['correct']), str(r['sig'])] if r else [''] * 8
        f.write('\t'.join(v) + '\n')
open(f'{OUT}/summary.txt', 'w').write('\n'.join(lines) + '\n')
