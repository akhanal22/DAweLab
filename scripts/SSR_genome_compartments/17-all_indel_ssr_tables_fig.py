#!/usr/bin/env python3
"""Tables + distribution figure for the genome-wide SSR result (66% of 1-50 bp DeepVariant private indels in strict SSRs).

Input : ALL_indels_SSR.tsv (written by 14-utr_indel_ssr.py; one row per 1-50 bp indel)
Output: ALL_indels_SSR_tables.tsv  (several labelled tables)
        ALL_indels_SSR_distribution.pdf/.png (4-panel figure)
SSR = strict MISA-style perfect repeat (mono >=10, di >=6, tri-hexa >=5 copies) in the J702 reference.
Motifs are collapsed to a canonical class: the alphabetically smallest rotation of the motif or of its reverse complement
(e.g. A = A/T, AG = AG/CT/GA/TC).
"""
import csv, os
from collections import Counter, defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(f'{OUT}/ALL_indels_SSR.tsv'), delimiter='\t'))
for r in rows: r['size'] = int(r['size']); r['in'] = r['ssr_strict'] == 'yes'
N = len(rows); S = [r for r in rows if r['in']]; NS = len(S)
LINES = ['B73D1', 'B73D2', 'B73D4', 'B73D7c', 'B73D10']
CLASS = {1: 'Mono', 2: 'Di', 3: 'Tri', 4: 'Tetra', 5: 'Penta', 6: 'Hexa'}
comp = str.maketrans('ACGT', 'TGCA')
def canon(m):
    rc = m.translate(comp)[::-1]
    return min(x[i:] + x[:i] for x in (m, rc) for i in range(len(x)))
def canon_label(m):
    rc = m.translate(comp)[::-1]
    return m if m == rc else f'{m}/{rc}'
for r in S: r['cls'] = CLASS[int(r['strict_motif_len'])]; r['canon'] = canon(r['strict_motif'])
def pct(a, b): return f'{100*a/b:.1f}' if b else 'NA'
def sbin(s): return str(s) if s <= 5 else ('6-10' if s <= 10 else ('11-20' if s <= 20 else '21-50'))
SBINS = ['1', '2', '3', '4', '5', '6-10', '11-20', '21-50']

T = []  # (title, header, rows)
# 1 overall
t = []
for name, sub in [('All', rows), ('DEL', [r for r in rows if r['type'] == 'DEL']), ('INS', [r for r in rows if r['type'] == 'INS'])]:
    k = sum(r['in'] for r in sub)
    um = sum(r['in'] and r['strict_unit_match'] == 'yes' for r in sub)
    t.append([name, len(sub), k, pct(k, len(sub)), um, pct(um, len(sub)), len(sub) - k])
T.append(('Table 1. 1-50 bp indels in strict SSRs', ['set', 'indels', 'in_SSR', 'pct_in_SSR', 'in_SSR_unit_match', 'pct_unit_match', 'not_in_SSR'], t))
# 2 by line
t = []
for ln in LINES:
    sub = [r for r in rows if r['line'] == ln]; k = sum(r['in'] for r in sub)
    t.append([ln, len(sub), k, pct(k, len(sub))])
T.append(('Table 2. By line', ['line', 'indels', 'in_SSR', 'pct_in_SSR'], t))
# 3 by size bin
t = []
for b in SBINS:
    sub = [r for r in rows if sbin(r['size']) == b]; k = sum(r['in'] for r in sub)
    t.append([b, len(sub), k, pct(k, len(sub))])
T.append(('Table 3. By indel size (bp)', ['size_bp', 'indels', 'in_SSR', 'pct_in_SSR'], t))
# 4 by motif class
t = []
for c in CLASS.values():
    sub = [r for r in S if r['cls'] == c]
    if not sub: continue
    d = sum(r['type'] == 'DEL' for r in sub)
    t.append([c, len(sub), pct(len(sub), NS), pct(len(sub), N), d, len(sub) - d])
T.append(('Table 4. SSR indels by motif class', ['motif_class', 'indels', 'pct_of_SSR_indels', 'pct_of_all_indels', 'DEL', 'INS'], t))
# 5 canonical motifs
t = []; cm = Counter(r['canon'] for r in S)
for m, n in cm.most_common():
    sub = [r for r in S if r['canon'] == m]; d = sum(r['type'] == 'DEL' for r in sub)
    t.append([canon_label(m), CLASS[len(m)], n, pct(n, NS), d, n - d])
T.append(('Table 5. SSR indels by canonical motif', ['motif', 'class', 'indels', 'pct_of_SSR_indels', 'DEL', 'INS'], t))
# 6 indel size vs motif length (is the indel a whole number of repeat units?)
t = []
for c in CLASS.values():
    sub = [r for r in S if r['cls'] == c]
    if not sub: continue
    one = sum(r['size'] == len(r['strict_motif']) for r in sub)
    um = sum(r['strict_unit_match'] == 'yes' for r in sub)
    t.append([c, len(sub), one, pct(one, len(sub)), um, pct(um, len(sub))])
T.append(('Table 6. SSR indels: indel = one repeat unit / whole repeat units', ['motif_class', 'indels', 'one_unit', 'pct_one_unit', 'whole_units', 'pct_whole_units'], t))

with open(f'{OUT}/ALL_indels_SSR_tables.tsv', 'w') as o:
    for title, h, tr in T:
        o.write(f'# {title}\n' + '\t'.join(h) + '\n' + ''.join('\t'.join(map(str, x)) + '\n' for x in tr) + '\n')
for title, h, tr in T:
    print(title); print('\t'.join(h)); [print('\t'.join(map(str, x))) for x in tr]; print()

# ---------- figure ----------
def pl(k): v = 100 * k / NS; return '<1%' if v < 1 else f'{v:.0f}%'
C_IN, C_OUT, C_DEL, C_INS = '#257de0', '#c4c4c4', '#257de0', '#f47230'
TXT, TXT2 = '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': TXT2, 'axes.labelcolor': TXT, 'xtick.color': TXT2, 'ytick.color': TXT2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
fig = plt.figure(figsize=(7.5, 6.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1.1], hspace=0.45, wspace=0.32)
axA, axB, axC, axD = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

# A: size distribution, in vs not in SSR (log y so the 1-bp spike does not flatten the rest; grouped, not stacked)
sizes = range(1, 51)
inc = Counter(r['size'] for r in rows if r['in']); outc = Counter(r['size'] for r in rows if not r['in'])
w = 0.42
axA.bar([s - w/2 for s in sizes], [inc[s] for s in sizes], w, color=C_IN, label=f'In SSR (n={NS:,})', lw=0)
axA.bar([s + w/2 for s in sizes], [outc[s] for s in sizes], w, color=C_OUT, label=f'Not in SSR (n={N-NS:,})', lw=0)
axA.set_yscale('log'); axA.set_xlim(0.3, 50.7); axA.set_xticks([1, 5, 10, 20, 30, 40, 50])
axA.set_xlabel('Indel size (bp)'); axA.set_ylabel('Indels (log scale)')
axA.legend(frameon=False, fontsize=8, loc='upper right')
axA.set_title(f'A  Size distribution: {NS:,}/{N:,} ({100*NS/N:.0f}%) in SSRs', loc='left', fontsize=9.5, color=TXT)
axA.grid(axis='y', color='#e6e6e6', lw=0.6); axA.set_axisbelow(True)

# B: % in SSR by size bin
pb = [sum(r['in'] for r in rows if sbin(r['size']) == b) / max(1, sum(sbin(r['size']) == b for r in rows)) * 100 for b in SBINS]
nb = [sum(sbin(r['size']) == b for r in rows) for b in SBINS]
axB.bar(range(len(SBINS)), pb, 0.7, color=C_IN, lw=0)
for i, (p, n) in enumerate(zip(pb, nb)):
    axB.text(i, p + 1.5, f'{p:.0f}%', ha='center', va='bottom', fontsize=7, color=TXT)
axB.axhline(100*NS/N, color=TXT2, ls='--', lw=0.8); axB.text(len(SBINS) - 0.4, 100*NS/N + 1.5, f'all {100*NS/N:.0f}%', ha='right', fontsize=7, color=TXT2)
axB.set_xticks(range(len(SBINS))); axB.set_xticklabels([f'{b}\n{n}' for b, n in zip(SBINS, nb)], fontsize=6)
axB.text(-0.04, -0.075, 'bp\nn', transform=axB.transAxes, ha='right', va='top', fontsize=6.5, color=TXT2)
axB.set_ylim(0, 105); axB.set_xlabel('Indel size (bp)'); axB.set_ylabel('% of indels in SSR')
axB.set_title('B  Fraction in SSRs by size', loc='left', fontsize=9.5, color=TXT)

# C: canonical motifs (top 12), DEL vs INS stacked horizontal
top = [m for m, _ in cm.most_common(12)][::-1]
dd = [sum(r['canon'] == m and r['type'] == 'DEL' for r in S) for m in top]
ii = [sum(r['canon'] == m and r['type'] == 'INS' for r in S) for m in top]
y = range(len(top))
axC.barh(y, dd, 0.7, color=C_DEL, label='Deletion', lw=0)
axC.barh(y, ii, 0.7, left=dd, color=C_INS, label='Insertion', lw=0, edgecolor='white')
for yi, (a, b) in enumerate(zip(dd, ii)):
    axC.text(a + b + 15, yi, f'{a+b:,} ({pl(a+b)})', va='center', fontsize=7, color=TXT)
axC.set_yticks(list(y)); axC.set_yticklabels([canon_label(m) for m in top], fontsize=8)
axC.set_xlabel('SSR indels'); axC.set_xlim(0, max(a + b for a, b in zip(dd, ii)) * 1.3)
axC.legend(frameon=False, fontsize=8, loc='lower right')
axC.set_title('C  Top 12 SSR motifs (canonical)', loc='left', fontsize=9.5, color=TXT)

# D: motif class share
cls = [c for c in CLASS.values() if any(r['cls'] == c for r in S)]
cd = [sum(r['cls'] == c and r['type'] == 'DEL' for r in S) for c in cls]
ci = [sum(r['cls'] == c and r['type'] == 'INS' for r in S) for c in cls]
x = range(len(cls))
axD.bar(x, cd, 0.7, color=C_DEL, label='Deletion', lw=0)
axD.bar(x, ci, 0.7, bottom=cd, color=C_INS, label='Insertion', lw=0)
for xi, (a, b) in enumerate(zip(cd, ci)):
    axD.text(xi, a + b + 25, pl(a+b), ha='center', fontsize=7, color=TXT)
axD.set_xticks(list(x)); axD.set_xticklabels(cls, fontsize=7.5); axD.set_ylabel('SSR indels')
axD.set_ylim(0, max(a + b for a, b in zip(cd, ci)) * 1.12)
axD.legend(frameon=False, fontsize=8)
axD.set_title('D  SSR motif class', loc='left', fontsize=9.5, color=TXT)

for ext in ('pdf', 'png'):
    fig.savefig(f'{OUT}/ALL_indels_SSR_distribution.{ext}', dpi=300, bbox_inches='tight')
print('wrote ALL_indels_SSR_tables.tsv, ALL_indels_SSR_distribution.pdf/.png')
