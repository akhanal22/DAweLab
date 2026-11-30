#!/usr/bin/env python3
"""Indel and SV enrichment in J702 genomic regions, relative to SNVs.

Fold enrichment for a variant class C in region R:
    (C events in R / all C events) / (SNVs in R / all SNVs)
i.e. SNVs, not genomic bp, are the background. Genomic bp share is reported
in the TSV for context.

Regions are mutually exclusive, assigned in priority order
    Centromere > Knob180 > Genic > Intergenic
so an event overlapping a tentative centromere is counted there only, etc.
  Centromere : tentative J702 centromere spans (plot_j702_variant_ideogram.py)
  Knob180    : EDTA TEanno 'knob180' hits merged when < --knob-merge-kb apart
               (same blocks as plot_j702_ideogram_2col.py)
  Genic      : Liftoff 'gene' features, full start..end (exons + introns + UTRs)
  Intergenic : everything else on chr1-10
Events are the same as 01-run_agp_gap_excluded_permutation.py (SNVs, indels
1-50 bp, validated SVs >50 bp); events overlapping AGP U gaps are dropped.

Significance: two-sided Fisher exact test of class vs SNV, in vs out of the
region (pooled over lines); BH correction across all 8 tests.
Per-line dots: the same ratio computed within each MA line.
"""
import argparse
import importlib.util
import sys
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


try:  # 01 script imports statsmodels at module level; not needed here
    import statsmodels.stats.multitest  # noqa: F401
except ImportError:
    import types
    for m in ['statsmodels', 'statsmodels.stats', 'statsmodels.stats.multitest']:
        sys.modules[m] = types.ModuleType(m)
    sys.modules['statsmodels.stats.multitest'].multipletests = None

spec = importlib.util.spec_from_file_location('perm', HERE / '01-run_agp_gap_excluded_permutation.py')
perm = importlib.util.module_from_spec(spec); spec.loader.exec_module(perm)
sys.path.insert(0, str(HERE.parent))
from plot_j702_variant_ideogram import CENTROMERES  # noqa: E402

LENS, merge, load_events = perm.LENS, perm.merge, perm.load_events
REGIONS = ['Knob180', 'Centromere', 'Intergenic', 'Genic']   # plot order
PRIORITY = ['Centromere', 'Knob180', 'Genic']                # assignment order
CLASSES = ['Indels', 'Validated SVs']
SAMPLES = perm.SAMPLES
COLOR = {'Knob180': '#8c510a', 'Centromere': '#444444',
         'Intergenic': '#98a7b7', 'Genic': '#0d9878'}


def knob_blocks(path, gap):
    raw = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if 'Name=knob180;' not in line or line.startswith('#'):
                continue
            f = line.split('\t', 5)
            if f[0] in LENS:
                raw[f[0]].append((int(f[3]) - 1, int(f[4])))
    out = {}
    for c in LENS:
        m = []
        for s, e in sorted(raw[c]):
            if m and s - m[-1][1] <= gap:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = [(a, b) for a, b in m]
    return out


def genes(path):
    raw = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 5)
            if len(f) > 4 and f[2] == 'gene' and f[0] in LENS:
                raw[f[0]].append((int(f[3]) - 1, int(f[4])))
    return {c: merge(raw[c]) for c in LENS}


def overlaps(iv, s, e):
    j = bisect_left(iv, (e, -1)) - 1
    # merged, sorted, non-overlapping: check the last interval starting before e
    return j >= 0 and iv[j][1] > s


def subtract(a, b):
    """bp of a minus b (both merged)."""
    out = []
    for s, e in a:
        cur = s
        for x, y in b:
            if y <= cur or x >= e:
                continue
            if x > cur:
                out.append((cur, x))
            cur = max(cur, y)
        if cur < e:
            out.append((cur, e))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input-dir', default=str(HERE))
    ap.add_argument('--knob-gff', default=str(HERE.parent / 'J702_flip.fa.mod.EDTA.TEanno.gff3'))
    ap.add_argument('--gene-gff', default=str(HERE / 'J702.liftoff.gff3'))
    ap.add_argument('--knob-merge-kb', type=float, default=100.0)
    ap.add_argument('--out-prefix', default='j702_region_enrichment_vs_SNV')
    a = ap.parse_args()
    root = Path(a.input_dir)

    feat = {'Centromere': {c: [CENTROMERES[c]] for c in LENS},
            'Knob180': knob_blocks(a.knob_gff, a.knob_merge_kb * 1e3),
            'Genic': genes(a.gene_gff)}
    gaps = {c: perm.non_gap_intervals(c)[1] for c in LENS}

    # genomic bp share of each exclusive region (non-gap chr1-10), for context
    bp = defaultdict(int)
    for c in LENS:
        rest = perm.non_gap_intervals(c)[0]
        for r in PRIORITY:
            hit = [(max(s, x), min(e, y)) for s, e in rest for x, y in feat[r][c] if min(e, y) > max(s, x)]
            hit = merge(hit)
            bp[r] += sum(e - s for s, e in hit)
            rest = subtract(rest, hit)
        bp['Intergenic'] += sum(e - s for s, e in rest)
    gsize = sum(bp.values())

    def region_of(c, s, e):
        for r in PRIORITY:
            if overlaps(feat[r][c], s, e):
                return r
        return 'Intergenic'

    events = load_events(root)
    counts = defaultdict(int)  # (class, line, region)
    totals = defaultdict(int)  # (class, line)
    for cls in ['SNVs'] + CLASSES:
        for sample, c, s, e, _ in events[cls]:
            if any(s < y and x < e for x, y in gaps[c]):
                continue
            counts[(cls, sample, region_of(c, s, e))] += 1
            totals[(cls, sample)] += 1

    def pooled(cls, r):
        return sum(counts[(cls, l, r)] for l in SAMPLES), sum(totals[(cls, l)] for l in SAMPLES)

    rows, indiv = [], []
    for cls in CLASSES:
        for r in REGIONS:
            k, n = pooled(cls, r)
            ks, ns = pooled('SNVs', r)
            fold = (k / n) / (ks / ns) if ks else np.nan
            _, p = fisher_exact([[k, n - k], [ks, ns - ks]])
            rows.append(dict(category=cls, region=r, n_class=n, class_in_region=k,
                             class_prop=k / n, n_SNV=ns, SNV_in_region=ks, SNV_prop=ks / ns,
                             genome_bp_prop=bp[r] / gsize,
                             fold_vs_SNV=fold, fold_vs_genome=(k / n) / (bp[r] / gsize),
                             p_fisher=p))
            for l in SAMPLES:
                k1, n1 = counts[(cls, l, r)], totals[(cls, l)]
                ks1, ns1 = counts[('SNVs', l, r)], totals[('SNVs', l)]
                f1 = (k1 / n1) / (ks1 / ns1) if ks1 and n1 else np.nan
                indiv.append(dict(category=cls, region=r, MA_line=l, class_in_region=k1,
                                  n_class=n1, SNV_in_region=ks1, n_SNV=ns1, fold_vs_SNV=f1))
    res = pd.DataFrame(rows)
    res['q_BH_8'] = bh(res.p_fisher)
    idf = pd.DataFrame(indiv)
    res.to_csv(root / f'{a.out_prefix}.tsv', sep='\t', index=False)
    idf.to_csv(root / f'{a.out_prefix}.per_line.tsv', sep='\t', index=False)
    snv = pd.DataFrame([dict(region=r, SNV_in_region=pooled('SNVs', r)[0], genome_bp=bp[r],
                             genome_bp_prop=bp[r] / gsize) for r in REGIONS])
    snv.to_csv(root / f'{a.out_prefix}.SNV_background.tsv', sep='\t', index=False)

    # ---- plot (same style as 02-enrichment_plot.py) ----
    plt.rcParams.update({'font.family': 'sans-serif',
                         'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                         'font.size': 8, 'axes.linewidth': 0.7, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none'})
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    width, step = 0.14, 0.18
    centers = np.arange(len(CLASSES)) * 1.0
    ymax = 0
    for i, cls in enumerate(CLASSES):
        for j, r in enumerate(REGIONS):
            x = centers[i] + (j - 1.5) * step
            row = res[(res.category == cls) & (res.region == r)].iloc[0]
            y = float(row.fold_vs_SNV)
            dots = idf[(idf.category == cls) & (idf.region == r)].set_index('MA_line').loc[SAMPLES].fold_vs_SNV.to_numpy(float)
            ok = dots[np.isfinite(dots)]
            ax.bar(x, y, width=width, color=COLOR[r], edgecolor='none', zorder=2)
            top = y
            if len(ok) >= 2:
                m = ok.mean(); ci = t.ppf(.975, len(ok) - 1) * ok.std(ddof=1) / np.sqrt(len(ok))
                lo, hi = max(m - ci, 0), m + ci
                ax.plot([x, x], [lo, hi], color='#202020', lw=0.8, zorder=4)
                for yy in (lo, hi):
                    ax.plot([x - .035, x + .035], [yy, yy], color='#202020', lw=0.8, zorder=4)
                top = max(top, hi)
            if len(ok):
                ax.scatter(x + np.linspace(-.05, .05, 5)[np.isfinite(dots)], ok, s=7, color='#1a1a1a',
                           edgecolors='white', linewidths=0.2, zorder=5)
                top = max(top, ok.max())
            star = '*' if row.q_BH_8 < 0.05 else ''
            ax.text(x, top + 0.2, f'{y:.2f}{star}  n={int(row.class_in_region)}',
                    ha='center', va='bottom', rotation=90, fontsize=7, zorder=10)
            ymax = max(ymax, top)
    ax.axhline(1, color='#555', linestyle=(0, (3, 2)), linewidth=0.7, zorder=1)
    ax.set_ylim(0, ymax * 1.35)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_axisbelow(True); ax.grid(axis='y', linewidth=0.5, alpha=0.25)
    labels = [f'Indels 1–50 bp\n(n = {int(res[res.category=="Indels"].n_class.iloc[0]):,})',
              f'SVs >50 bp\n(n = {int(res[res.category=="Validated SVs"].n_class.iloc[0]):,})']
    ax.set_xticks(centers, labels, fontsize=9); ax.tick_params(axis='x', length=0)
    ax.set_xlim(centers[0] - .5, centers[-1] + .5)
    ax.set_ylabel('Fold enrichment relative to SNVs\n(class proportion / SNV proportion)', fontsize=9)
    handles = [Patch(facecolor=COLOR[r], edgecolor='none') for r in REGIONS] + [
        Line2D([], [], marker='o', ls='none', ms=3, mfc='#1a1a1a', mec='white', mew=0.2),
        Line2D([], [], color='#202020', lw=0.8, marker='_', ms=5)]
    names = ['Knob180', 'Centromere (tentative)', 'Intergenic', 'Genic (gene start–end)', 'MA line', '95% CI']
    ax.legend(handles, names, loc='upper left', ncol=2, frameon=False, fontsize=7.5,
              handlelength=1.1, handletextpad=0.4, columnspacing=1.0,
              bbox_to_anchor=(0.01, 1.0), borderaxespad=0)
    fig.tight_layout(pad=0.3)
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(root / f'{a.out_prefix}.{ext}', dpi=600 if ext == 'png' else None,
                    bbox_inches='tight', pad_inches=0.03)
    plt.close(fig)

    pd.set_option('display.width', 200)
    print(snv.to_string(index=False))
    print(res[['category', 'region', 'class_in_region', 'n_class', 'class_prop', 'SNV_in_region',
               'SNV_prop', 'genome_bp_prop', 'fold_vs_SNV', 'fold_vs_genome', 'p_fisher', 'q_BH_8']].to_string(index=False))


if __name__ == '__main__':
    main()
