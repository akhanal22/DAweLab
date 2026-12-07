#!/usr/bin/env python3
"""SSR content and indel-in-SSR rates per non-overlapping genome compartment.

Compartments (priority CDS > 5'UTR > 3'UTR > intron > intergenic, AGP gaps removed) in compartments/p_*.bed.
SSRs: compartments/J702_SSR.bed from 16a (strict = MISA cutoffs; relaxed includes strict).
Indels: DeepVariant private biallelic 1-50 bp (same set/coords as permutation/01).
  DEL interval = deleted bases [pos, pos+len(ref)-1) 0-based; INS = anchor base [pos-1, pos).
  Compartment = highest-priority compartment overlapping that interval.
  In SSR: DEL overlaps an SSR; INS insertion point lies within/at the edge of an SSR (start <= pos <= end).
Outputs: compartments/compartment_ssr_summary.tsv, compartment_ssr_tests.tsv, compartment_ssr.pdf/png
"""
import gzip, subprocess, os
from bisect import bisect_right
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, binomtest, poisson
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

D = '/scratch/ak18787/B73_project/final_vcf/utr_ssr/compartments'
VCF = '/scratch/ak18787/B73_project/final_vcf/private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz'
BT = os.path.expanduser('~/ENTER/envs/py310_edta/bin/bedtools')
COMP = [('CDS', 'p_CDS.bed'), ("5' UTR", 'p_UTR5.bed'), ("3' UTR", 'p_UTR3.bed'), ('Intron', 'p_intron.bed'), ('Intergenic', 'p_intergenic.bed')]

def bt(*a): return subprocess.run([BT, *a], capture_output=True, text=True, check=True).stdout
def bp(txt): return sum(int(l.split()[2]) - int(l.split()[1]) for l in txt.splitlines() if l)

# merged SSR beds
for cls, keep in [('strict', {'strict'}), ('relaxed', {'strict', 'relaxed'})]:
    with open(f'{D}/_ssr_{cls}.bed', 'w') as o:
        for l in open(f'{D}/J702_SSR.bed'):
            a = l.rstrip('\n').split('\t')
            if a[6] in keep: o.write('\t'.join(a[:3]) + '\n')
    open(f'{D}/SSR_{cls}_merged.bed', 'w').write(bt('merge', '-i', f'{D}/_ssr_{cls}.bed')); os.remove(f'{D}/_ssr_{cls}.bed')

def load(fn):
    d = defaultdict(list)
    for l in open(fn):
        c, s, e = l.split()[:3]; d[c].append((int(s), int(e)))
    return {c: (np.array([x[0] for x in v]), np.array([x[1] for x in v])) for c, v in d.items()}
comp = {n: load(f'{D}/{f}') for n, f in COMP}
ssr = {k: load(f'{D}/SSR_{k}_merged.bed') for k in ['strict', 'relaxed']}

def overlaps(iv, c, s, e, point=False):
    if c not in iv: return False
    S, E = iv[c]; j = bisect_right(S, e if point else e - 1) - 1  # last interval starting before e (or <= e for point)
    return j >= 0 and (E[j] >= s if point else E[j] > s)

# compartment size + SSR bp
rows = []
for n, f in COMP:
    size = bp(open(f'{D}/{f}').read())
    r = dict(compartment=n, Mb=size / 1e6)
    for k in ['strict', 'relaxed']:
        sb = bp(bt('intersect', '-a', f'{D}/{f}', '-b', f'{D}/SSR_{k}_merged.bed'))
        r[f'SSR_{k}_bp'] = sb; r[f'SSR_{k}_pct_bp'] = 100 * sb / size
    r['SSR_strict_loci_per_Mb'] = int(bt('intersect', '-u', '-a', f'{D}/J702_SSR.bed', '-b', f'{D}/{f}').count('\tstrict\n')) / (size / 1e6)
    rows.append(r)
summ = pd.DataFrame(rows).set_index('compartment')

# indels
ind = []
with gzip.open(VCF, 'rt') as fh:
    for l in fh:
        if l[0] == '#': continue
        a = l.split('\t'); c, pos, ref, alt = a[0], int(a[1]), a[3], a[4]
        d = len(alt) - len(ref)
        if not 1 <= abs(d) <= 50: continue
        is_ins = d > 0
        s, e = (pos - 1, pos) if is_ins else (pos, pos + len(ref) - 1)
        cn = next((n for n, _ in COMP if overlaps(comp[n], c, s, e)), None)
        if cn is None: continue  # in a gap
        rec = dict(chrom=c, pos=pos, type='INS' if is_ins else 'DEL', compartment=cn)
        for k in ssr: rec[k] = overlaps(ssr[k], c, pos, pos, point=True) if is_ins else overlaps(ssr[k], c, s, e)
        ind.append(rec)
ind = pd.DataFrame(ind)
ind.to_csv(f'{D}/indels_compartment_ssr.tsv', sep='\t', index=False)

for k in ['strict', 'relaxed']:
    g = ind.groupby('compartment')
    summ[f'indels'] = g.size()
    summ[f'indels_in_SSR_{k}'] = g[k].sum()
    summ[f'pct_indels_in_SSR_{k}'] = 100 * summ[f'indels_in_SSR_{k}'] / summ['indels']
    ssr_mb = summ[f'SSR_{k}_bp'] / 1e6; non_mb = summ['Mb'] - ssr_mb
    summ[f'indels_per_Mb_in_SSR_{k}'] = summ[f'indels_in_SSR_{k}'] / ssr_mb
    summ[f'indels_per_Mb_outside_SSR_{k}'] = (summ['indels'] - summ[f'indels_in_SSR_{k}']) / non_mb
    summ[f'SSR_rate_ratio_{k}'] = summ[f'indels_per_Mb_in_SSR_{k}'] / summ[f'indels_per_Mb_outside_SSR_{k}']
    summ[f'binom_p_vs_bp_{k}'] = [binomtest(int(x), int(n), p / 100, alternative='greater').pvalue
                                  for x, n, p in zip(summ[f'indels_in_SSR_{k}'], summ['indels'], summ[f'SSR_{k}_pct_bp'])]
# UTR combined row
u = ind[ind.compartment.isin(["5' UTR", "3' UTR"])]
U = summ.loc[["5' UTR", "3' UTR"]]
ur = dict(Mb=U.Mb.sum(), indels=len(u))
for k in ['strict', 'relaxed']:
    sb = U[f'SSR_{k}_bp'].sum(); x = int(u[k].sum())
    ur.update({f'SSR_{k}_bp': sb, f'SSR_{k}_pct_bp': 100 * sb / (ur['Mb'] * 1e6), f'indels_in_SSR_{k}': x,
               f'pct_indels_in_SSR_{k}': 100 * x / len(u), f'indels_per_Mb_in_SSR_{k}': x / (sb / 1e6),
               f'indels_per_Mb_outside_SSR_{k}': (len(u) - x) / (ur['Mb'] - sb / 1e6)})
    ur[f'SSR_rate_ratio_{k}'] = ur[f'indels_per_Mb_in_SSR_{k}'] / ur[f'indels_per_Mb_outside_SSR_{k}']
    ur[f'binom_p_vs_bp_{k}'] = binomtest(x, len(u), ur[f'SSR_{k}_pct_bp'] / 100, alternative='greater').pvalue
ur['SSR_strict_loci_per_Mb'] = (U.SSR_strict_loci_per_Mb * U.Mb).sum() / U.Mb.sum()
summ.loc['UTR (5'+chr(39)+'+3'+chr(39)+')'] = pd.Series(ur)
order = ['CDS', "5' UTR", "3' UTR", "UTR (5'+3')", 'Intron', 'Intergenic']
summ = summ.loc[order]
summ.to_csv(f'{D}/compartment_ssr_summary.tsv', sep='\t', float_format='%.4g')

# tests: UTR vs each compartment, fraction of indels in SSR (Fisher) and in-SSR rate (conditional binomial on Poisson counts)
tests = []
for k in ['strict', 'relaxed']:
    for a, b in [("UTR (5'+3')", 'CDS'), ("UTR (5'+3')", 'Intron'), ("UTR (5'+3')", 'Intergenic'), ("5' UTR", "3' UTR")]:
        A, B = summ.loc[a], summ.loc[b]
        xa, na, xb, nb = int(A[f'indels_in_SSR_{k}']), int(A.indels), int(B[f'indels_in_SSR_{k}']), int(B.indels)
        orr, p = fisher_exact([[xa, na - xa], [xb, nb - xb]])
        # in-SSR indel rate per SSR bp, A vs B: given xa+xb, xa ~ Binom(xa+xb, ma/(ma+mb)) under equal rates
        ma, mb = A[f'SSR_{k}_bp'], B[f'SSR_{k}_bp']
        pr = binomtest(xa, xa + xb, ma / (ma + mb)).pvalue if xa + xb else np.nan
        # SSR bp share A vs B
        tests.append(dict(SSR=k, compare=f'{a} vs {b}', pct_SSRbp_A=A[f'SSR_{k}_pct_bp'], pct_SSRbp_B=B[f'SSR_{k}_pct_bp'],
                          pct_indels_in_SSR_A=100 * xa / na, pct_indels_in_SSR_B=100 * xb / nb, fisher_OR=orr, fisher_p=p,
                          inSSR_rate_per_Mb_A=A[f'indels_per_Mb_in_SSR_{k}'], inSSR_rate_per_Mb_B=B[f'indels_per_Mb_in_SSR_{k}'],
                          inSSR_rate_ratio=A[f'indels_per_Mb_in_SSR_{k}'] / B[f'indels_per_Mb_in_SSR_{k}'], inSSR_rate_p=pr))
tests = pd.DataFrame(tests); tests.to_csv(f'{D}/compartment_ssr_tests.tsv', sep='\t', index=False, float_format='%.4g')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(summ[['Mb', 'SSR_strict_pct_bp', 'SSR_relaxed_pct_bp', 'SSR_strict_loci_per_Mb', 'indels', 'pct_indels_in_SSR_strict',
            'pct_indels_in_SSR_relaxed', 'indels_per_Mb_in_SSR_strict', 'indels_per_Mb_outside_SSR_strict', 'SSR_rate_ratio_strict', 'binom_p_vs_bp_strict']].round(4).to_string())
print(); print(tests.round(4).to_string())

# ---- figure (static, print) ----
plot = ['CDS', "5' UTR", "3' UTR", 'Intron', 'Intergenic']
S = summ.loc[plot]; k = 'strict'
INK, MUTED, GRID, BASE = '#0b0b0b', '#5f5f5f', '#e7e7e7', '#c2c2c2'
C_UTR, C_OTH = '#257de0', '#9a9a9a'
C_IN, C_OUT = '#257de0', '#f47230'
cols = [C_UTR if 'UTR' in p else C_OTH for p in plot]
plt.rcParams.update({'font.size': 9, 'font.family': 'sans-serif', 'axes.edgecolor': BASE, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, 3, figsize=(7.5, 2.9), constrained_layout=True)
x = np.arange(len(plot))
def style(a, yl, t):
    a.set_xticks(x); a.set_xticklabels(plot, rotation=35, ha='right'); a.set_ylabel(yl); a.set_title(t, loc='left', fontsize=10, color=INK, fontweight='bold')
    a.yaxis.grid(True, color=GRID, lw=0.6); a.set_axisbelow(True); a.tick_params(length=0)
a = ax[0]; v = S[f'SSR_{k}_pct_bp']
a.bar(x, v, width=0.6, color=cols)
for i, y in enumerate(v): a.text(i, y, f'{y:.2f}', ha='center', va='bottom', fontsize=7, color=INK)
style(a, 'SSR (% of compartment bp)', 'A  SSR content')
a = ax[1]; v = S[f'pct_indels_in_SSR_{k}']; n = S.indels.astype(int); xx = S[f'indels_in_SSR_{k}'].astype(int)
lo = [100 * binomtest(int(q), int(m)).proportion_ci().low for q, m in zip(xx, n)]
hi = [100 * binomtest(int(q), int(m)).proportion_ci().high for q, m in zip(xx, n)]
a.bar(x, v, width=0.6, color=cols)
a.errorbar(x, v, yerr=[v - lo, np.array(hi) - v], fmt='none', ecolor=INK, elinewidth=0.8, capsize=2)
for i, (y, m) in enumerate(zip(hi, n)): a.text(i, y + 1.5, f'n={m}', ha='center', va='bottom', fontsize=7, color=MUTED)
a.set_ylim(0, 100); style(a, 'Indels in SSRs (%)', 'B  Indels in SSRs')
a = ax[2]; w = 0.36
ins, out = S[f'indels_per_Mb_in_SSR_{k}'], S[f'indels_per_Mb_outside_SSR_{k}']
a.bar(x - w / 2 - 0.01, ins, width=w, color=C_IN, label='Inside SSRs')
a.bar(x + w / 2 + 0.01, out.replace(0, np.nan), width=w, color=C_OUT, label='Outside SSRs')
a.set_yscale('log'); a.set_ylim(0.3, 2e4); a.legend(frameon=False, fontsize=7, loc='upper left', ncol=2)
style(a, 'Indels per Mb (log)', 'C  Indel density')
fig.savefig(f'{D}/compartment_ssr.pdf'); fig.savefig(f'{D}/compartment_ssr.png', dpi=300)
