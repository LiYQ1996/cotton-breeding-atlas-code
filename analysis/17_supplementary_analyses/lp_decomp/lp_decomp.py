#!/usr/bin/env python3
"""How the Elite allele of each lint percentage QTL changes lint percentage.

Lint percentage is lint weight over seed-cotton weight, so per seed LP = LI / (LI + SI), with LI the lint
index and SI the seed index (g per 100 seeds). On the logit scale the identity is additive:

    logit(LP) = log(LI) - log(SI)

so the Elite-minus-Bad difference in logit(LP) splits exactly into a lint part, d log(LI), and a seed part,
-d log(SI). A QTL whose Elite allele raises LP only by making seeds smaller (d log LI ~ 0, d log SI < 0) opposes
seed index by construction; one that raises LP by adding lint per seed does not.

For each of the 77 lint percentage QTLs, in its main cohort (Table S9), in every field environment with both
LP and SI phenotypes, LI is derived from LP and SI on the same accessions (LI = SI * LP / (1 - LP)). The
Elite-minus-Bad contrast at the lead SNP is fitted EMMAX style: kinship from genome-wide SNPs of the cohort, the
variance ratio estimated by REML for logit(LP) under the null model and held fixed for the three responses, so
the decomposition is exact within each environment. Elite, Mid and missing genotypes enter as indicators with Bad
as the baseline. Environment estimates are averaged with equal weight, as for raw-unit effects in Methods.
"""
import csv, math, os, collections
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact, wilcoxon, binomtest

ROOT = '/path/to/panel_analysis'
W = f'{ROOT}/work'
OUT = f'{W}/lp_decomp'
PH = f'{ROOT}/00_inputs/zju_pheno'
B = '/path/to/gwas_cohorts'
COH = {
    'FL258': ('2_FL_258', f'{B}/2_FL_258/FL_258acc_filter_allele2_id_snp', '_'),
    'HZG486': ('3_HZG_486', f'{B}/3_HZG_486/HZG_486acc_filter_allele2_id_snp', '_'),
    'MAGIC920': ('9_MAGIC_920', f'{B}/4_MAGIC_920/MAGIC_920acc_filter_allele2_snps', '_'),
    'MZY419': ('6_MZY_419', f'{B}/6_MZY_419/MZY_419acc_filter_allele2_id_snp', '-'),
}
VCF = {'FL258': '2_FL_258', 'HZG486': '3_HZG_486', 'MAGIC920': '4_MAGIC_920', 'MZY419': '6_MZY_419'}
MISS = {'NA', '-9', '-9.0', '', '-9.00', 'nan'}
LUT = np.array([2, -1, 1, 0], dtype=np.int8)

lines = []
def log(x=''):
    lines.append(str(x)); print(x, flush=True)

def read_pheno(path):
    d = {}
    for line in open(path):
        p = line.split()
        if len(p) >= 3 and p[2] not in MISS:
            try:
                d[p[0]] = float(p[2])
            except ValueError:
                pass
    return d

def grm(prefix, n_target=60000):
    fam = [l.split()[1] for l in open(prefix + '.fam')]
    n = len(fam); nb = (n + 3) // 4
    nsnp = sum(1 for _ in open(prefix + '.bim'))
    step = max(1, nsnp // n_target)
    mm = np.memmap(prefix + '.bed', dtype=np.uint8, mode='r', offset=3).reshape(-1, nb)
    rows = np.arange(0, nsnp, step)
    Z = []
    for s in range(0, len(rows), 10000):
        raw = np.asarray(mm[rows[s:s + 10000]])
        codes = np.stack([(raw >> k) & 3 for k in (0, 2, 4, 6)], axis=2).reshape(len(raw), -1)[:, :n]
        g = LUT[codes].astype(np.float32)
        g[g < 0] = np.nan
        p = np.nanmean(g, axis=1) / 2
        ok = (np.minimum(p, 1 - p) >= 0.05) & (np.isnan(g).mean(axis=1) <= 0.2)
        g, p = g[ok], p[ok]
        z = (g - 2 * p[:, None]) / np.sqrt(2 * p * (1 - p))[:, None]
        Z.append(np.nan_to_num(z))
    Z = np.concatenate(Z)
    return fam, (Z.T @ Z) / Z.shape[0], Z.shape[0]

def lead_genotypes(vcf):
    """lead id -> {sample: 'REF' | 'het' | 'ALT' | ''}"""
    out = {}
    with open(vcf) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p[0] == '#CHROM':
                names = p[9:]; continue
            gts = {}
            for s, x in zip(names, p[9:]):
                gt = x.split(':')[0].replace('|', '/')
                gts[s] = {'0/0': 'REF', '0/1': 'het', '1/0': 'het', '1/1': 'ALT'}.get(gt, '')
            out[p[2]] = gts
    return out

class Model:
    def __init__(self, samples, Kfull, kix, y_null):
        idx = np.array([kix[s] for s in samples])
        s, U = np.linalg.eigh(Kfull[np.ix_(idx, idx)])
        self.s, self.U, self.n = np.clip(s, 0, None), U, len(samples)
        yr = U.T @ y_null; c = U.T @ np.ones(self.n)
        def nll(ld):
            w = 1 / (self.s + math.exp(ld))
            A = (c * c * w).sum(); beta = (c * yr * w).sum() / A; r = yr - c * beta
            sig2 = (r * r * w).sum() / (self.n - 1)
            return 0.5 * ((self.n - 1) * math.log(sig2) - np.log(w).sum() + math.log(A))
        grid = np.linspace(-6, 6, 121); g0 = grid[int(np.argmin([nll(g) for g in grid]))]
        fine = np.linspace(g0 - 0.1, g0 + 0.1, 41)
        self.delta = math.exp(fine[int(np.argmin([nll(g) for g in fine]))])
        self.w = 1 / (self.s + self.delta)

    def fit(self, labels, ys):
        e, b, m = labels == 'E', labels == 'B', labels == 'M'
        o = ~(e | b | m)
        cols = [np.ones(self.n), e.astype(float)] + [x.astype(float) for x in (m, o) if x.any()]
        X = self.U.T @ np.column_stack(cols)
        A = X.T @ (X * self.w[:, None]); Ai = np.linalg.inv(A)
        res = []
        for y in ys:
            yr = self.U.T @ y
            beta = Ai @ (X.T @ (yr * self.w)); r = yr - X @ beta
            sig2 = (r * r * self.w).sum() / (self.n - X.shape[1])
            res.append((beta[1], math.sqrt(sig2 * Ai[1, 1])))
        return res, int(e.sum()), int(b.sum())

qtls = list(csv.DictReader(open(f'{W}/inputs/lp_qtls.tsv'), delimiter='\t'))
rows = []
for coh in sorted({q['main_cohort'] for q in qtls}):
    cdir, prefix, sep = COH[coh]
    fam, K, nsnp = grm(prefix)
    kix = {s: i for i, s in enumerate(fam)}
    G = lead_genotypes(f'{OUT}/leads_{VCF[coh]}.vcf')
    pdir = f'{PH}/{cdir}/phenotype_in'
    envs = []
    for f in sorted(os.listdir(pdir)):
        if f.startswith('LP' + sep) and 'AV' not in f.upper():
            env = f[3:-4]
            if os.path.exists(f'{pdir}/SI{sep}{env}.txt'):
                envs.append(env)
    log(f'{coh}: {len(fam)} genotyped, kinship from {nsnp} SNPs; field environments with LP and SI: {", ".join(envs)}')
    models = {}
    for env in envs:
        lp, si = read_pheno(f'{pdir}/LP{sep}{env}.txt'), read_pheno(f'{pdir}/SI{sep}{env}.txt')
        smp = [s for s in fam if s in lp and s in si and si[s] > 0]
        LP = np.array([lp[s] for s in smp]); SI = np.array([si[s] for s in smp])
        frac = LP / 100 if np.nanmedian(LP) > 1 else LP
        ok = (frac > 0) & (frac < 1)
        smp, frac, SI = [s for s, k in zip(smp, ok) if k], frac[ok], SI[ok]
        LI = SI * frac / (1 - frac)
        ys = dict(logitLP=np.log(frac / (1 - frac)), logLI=np.log(LI), logSI=np.log(SI),
                  LP=100 * frac, LI=LI, SI=SI)
        mdl = Model(smp, K, kix, ys['logitLP'])
        models[env] = (smp, ys, mdl)
        mi = read_pheno(f'{pdir}/LI{sep}{env}.txt') if os.path.exists(f'{pdir}/LI{sep}{env}.txt') else {}
        both = [k for k, s in enumerate(smp) if s in mi]
        extra = ''
        if len(both) > 20:
            extra = f'; derived vs measured LI r = {np.corrcoef(LI[both], [mi[smp[k]] for k in both])[0, 1]:.3f}'
        log(f'  {env}: n = {len(smp)}, delta = {mdl.delta:.3g}{extra}')
    for q in [q for q in qtls if q['main_cohort'] == coh]:
        g = G.get(q['lead_snp'])
        if g is None:
            log(f'  {q["QTL_ID"]}: lead {q["lead_snp"]} not found'); continue
        code = {q['lead_Elite']: 'E', q['lead_Bad']: 'B', q['lead_Mid']: 'M'}
        per = []
        for env, (smp, ys, mdl) in models.items():
            lab = np.array([code.get(g.get(s, ''), '') for s in smp])
            keys = ['logitLP', 'logLI', 'logSI', 'LP', 'LI', 'SI']
            res, nE, nB = mdl.fit(lab, [ys[k] for k in keys])
            if nE < 5 or nB < 5:
                continue
            per.append(dict(zip(keys, res)) | dict(nE=nE, nB=nB, env=env))
        if not per:
            log(f'  {q["QTL_ID"]}: fewer than five Elite or Bad accessions in every environment'); continue
        avg = {k: float(np.mean([p[k][0] for p in per])) for k in ('logitLP', 'logLI', 'logSI', 'LP', 'LI', 'SI')}
        # z of each component combined over environments
        def comb(k):
            w = np.array([1 / p[k][1] ** 2 for p in per]); b = np.array([p[k][0] for p in per])
            return (w * b).sum() / w.sum() / math.sqrt(1 / w.sum())
        lint_share = avg['logLI'] / avg['logitLP'] if avg['logitLP'] else float('nan')
        rows.append(dict(q, n_env=len(per), envs='+'.join(p['env'] for p in per), nElite=per[0]['nE'], nBad=per[0]['nB'],
                         d_logitLP=avg['logitLP'], d_logLI=avg['logLI'], d_logSI=avg['logSI'],
                         z_logitLP=comb('logitLP'), z_logLI=comb('logLI'), z_logSI=comb('logSI'),
                         d_LP=avg['LP'], d_LI=avg['LI'], d_SI=avg['SI'], lint_share=lint_share))

def cls(r):
    if r['d_logitLP'] <= 0:
        return 'Elite does not raise LP here'
    li_up, si_dn = r['z_logLI'] >= 1.96, r['z_logSI'] <= -1.96
    if li_up and not si_dn:
        return 'more lint'
    if si_dn and not li_up:
        return 'smaller seed'
    if li_up and si_dn:
        return 'both'
    return 'neither significant'
for r in rows:
    r['mechanism'] = cls(r)
    r['partner_SI'] = 'SI' in (r['antagonistic_partners'] or '').split(',')

log(f'\n{len(rows)} of {len(qtls)} QTLs estimated')
groups = [('antagonistic hub', lambda r: r['group'] == 'antagonistic hub'),
          ('  of which opposes SI', lambda r: r['group'] == 'antagonistic hub' and r['partner_SI']),
          ('  of which does not oppose SI', lambda r: r['group'] == 'antagonistic hub' and not r['partner_SI']),
          ('outside antagonistic hubs', lambda r: r['group'] != 'antagonistic hub'),
          ('all', lambda r: True)]
mech = ['more lint', 'both', 'smaller seed', 'neither significant', 'Elite does not raise LP here']
log('\nMechanism of the LP gain (Elite minus Bad; combined |z| >= 1.96 for each component)')
log('group\tn\t' + '\t'.join(mech) + '\tmedian lint share\tmedian dLP (%)\tmedian dLI (g)\tmedian dSI (g)')
for name, sel in groups:
    s = [r for r in rows if sel(r)]
    c = collections.Counter(r['mechanism'] for r in s)
    pos = [r for r in s if r['d_logitLP'] > 0]
    log(f'{name}\t{len(s)}\t' + '\t'.join(str(c[m]) for m in mech) +
        f'\t{np.median([r["lint_share"] for r in pos]):.2f}\t{np.median([r["d_LP"] for r in s]):.2f}'
        f'\t{np.median([r["d_LI"] for r in s]):.3f}\t{np.median([r["d_SI"] for r in s]):.3f}')
a = [r['lint_share'] for r in rows if r['group'] == 'antagonistic hub' and r['d_logitLP'] > 0]
o = [r['lint_share'] for r in rows if r['group'] != 'antagonistic hub' and r['d_logitLP'] > 0]
log(f'\nlint share, antagonistic hub vs outside: Mann-Whitney P = {mannwhitneyu(a, o).pvalue:.3g}')
sa = [r for r in rows if r['group'] == 'antagonistic hub']; so = [r for r in rows if r['group'] != 'antagonistic hub']
f1 = sum(r['mechanism'] == 'smaller seed' for r in sa); f2 = sum(r['mechanism'] == 'smaller seed' for r in so)
log(f'"smaller seed" only: {f1}/{len(sa)} in antagonistic hubs vs {f2}/{len(so)} outside, Fisher P = '
    f'{fisher_exact([[f1, len(sa) - f1], [f2, len(so) - f2]])[1]:.3g}')
li = [r for r in rows if r['d_LI'] > 0]
log(f'Elite raises lint index (point estimate > 0): {len(li)}/{len(rows)}; at antagonistic hubs '
    f'{sum(r["d_LI"] > 0 for r in sa)}/{len(sa)}, outside {sum(r["d_LI"] > 0 for r in so)}/{len(so)}')
# relation to frequency change in breeding
ch = [(r['lint_share'], float(r['change'])) for r in rows if r['d_logitLP'] > 0 and r['change'] not in ('', 'None')]
if ch:
    from scipy.stats import spearmanr
    rr = spearmanr([x for x, _ in ch], [y for _, y in ch])
    log(f'lint share vs Elite allele frequency change Ancestral to Modern (Table S19d): Spearman rho = {rr[0]:.2f}, P = {rr[1]:.3g}, n = {len(ch)}')
    for m in ('more lint', 'both', 'smaller seed', 'neither significant'):
        x = [float(r['change']) for r in rows if r['mechanism'] == m and r['change'] not in ('', 'None')]
        if x:
            log(f'  {m}: n = {len(x)}, mean change = {np.mean(x):.3f}')

cols = ['QTL_ID', 'group', 'hubs', 'antagonistic_partners', 'main_cohort', 'lead_snp', 'n_env', 'envs', 'nElite', 'nBad',
        'd_logitLP', 'd_logLI', 'd_logSI', 'z_logitLP', 'z_logLI', 'z_logSI', 'lint_share', 'd_LP', 'd_LI', 'd_SI',
        'mechanism', 'change']
with open(f'{OUT}/lp_decomposition.tsv', 'w') as f:
    f.write('\t'.join(cols) + '\n')
    for r in rows:
        f.write('\t'.join(f'{r[c]:.4g}' if isinstance(r[c], float) else str(r[c]) for c in cols) + '\n')
open(f'{OUT}/summary.txt', 'w').write('\n'.join(lines) + '\n')
