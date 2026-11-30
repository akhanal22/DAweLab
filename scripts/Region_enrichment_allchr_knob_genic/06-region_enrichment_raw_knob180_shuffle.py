#!/usr/bin/env python3
"""Indel / SV enrichment relative to SNVs in J702 regions, using RAW knob180
hits (no merging) and a bedtools-shuffled knob180 control.

Fold enrichment for class C in region R (same as 03):
    (C events in R / all C events) / (SNVs in R / all SNVs)

Regions (exclusive, priority Centromere > Knob180 > Genic > Intergenic, as in 03):
  Knob180    : every EDTA TEanno 'Name=knob180' hit, raw coordinates, NOT merged.
               An event counts if it overlaps any hit.
  Centromere : tentative J702 centromere spans
  Intergenic : not centromere / knob180 / gene
Genic is still used for the partition (so Intergenic means the same as in 03)
but is not plotted; its place is taken by:
  Shuffled knob180 : the raw knob180 hits shuffled with
      bedtools shuffle -chrom -noOverlapping -excl AGP_U_gaps -seed i
      (each hit keeps its length and chromosome). Events overlapping a shuffled
      hit and not a centromere are counted, i.e. the same rule as real knob180.
      Bar = fold from counts pooled over all shuffles; dots/CI = MA lines.
Significance
  Knob180 / Centromere / Intergenic: Fisher exact (class vs SNV, in vs out), BH over 6.
  Knob180 vs shuffled: empirical two-sided p, observed fold vs the per-shuffle
  fold distribution.
"""
import argparse
import io
import multiprocessing as mp
import os
import importlib.util
import subprocess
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
spec = importlib.util.spec_from_file_location('reg', HERE / '03-region_enrichment_vs_snv.py')
reg = importlib.util.module_from_spec(spec); spec.loader.exec_module(reg)
perm, LENS, merge, SAMPLES, bh = reg.perm, reg.LENS, reg.merge, reg.SAMPLES, reg.bh
CENTROMERES = reg.CENTROMERES

REGIONS = ['Knob180', 'Shuffled knob180', 'Centromere', 'Intergenic']   # plot order
PART = ['Centromere', 'Knob180', 'Genic']                              # partition priority
CLASSES = ['Indels', 'Validated SVs']
ALL = ['SNVs'] + CLASSES
COLOR = {'Knob180': '#8c510a', 'Shuffled knob180': '#d8b365',
         'Centromere': '#444444', 'Intergenic': '#98a7b7'}


def raw_knob(path):
    """raw knob180 hits, 0-based half-open, as listed in the GFF (unmerged)."""
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or 'Name=knob180;' not in line:
                continue
            f = line.split('\t', 5)
            if f[0] in LENS:
                out.append((f[0], int(f[3]) - 1, int(f[4])))
    return out


def as_arrays(iv):
    """merged sorted intervals -> (starts, ends) arrays, for overlap tests only."""
    m = merge(iv)
    return np.array([a for a, _ in m], np.int64), np.array([b for _, b in m], np.int64)


def hit(s, e, arr):
    a, b = arr
    if len(a) == 0:
        return np.zeros(len(s), bool)
    j = np.searchsorted(a, e, side='left') - 1
    return (j >= 0) & (b[np.maximum(j, 0)] > s)


_WORK = {}


def one_shuffle(i):
    w = _WORK
    out = subprocess.run([w['bedtools'], 'shuffle', '-i', str(w['wd'] / 'knob180_raw.bed'),
                          '-g', str(w['wd'] / 'genome.txt'), '-excl', str(w['wd'] / 'AGP_U_gaps.bed'),
                          '-chrom', '-noOverlapping', '-seed', str(i)],
                         check=True, capture_output=True, text=True).stdout
    if i <= 3:
        (w['sdir'] / f'knob180_raw_shuffle_seed{i}.bed').write_text(out)
    df = pd.read_csv(io.StringIO(out), sep='\t', header=None, usecols=[0, 1, 2])
    row = {'seed': i, **{cls: 0 for cls in ALL}}
    lc = defaultdict(int)
    for c, g in df.groupby(0):
        arr = as_arrays(zip(g[1].to_numpy(), g[2].to_numpy()))
        for cls in ALL:
            s, e, smp = w['not_cen'][cls][c]
            h = hit(s, e, arr)
            row[cls] += int(h.sum())
            for l in SAMPLES:
                lc[(cls, l)] += int((h & (smp == l)).sum())
    return row, dict(lc)


def plot(res, idf, N, prefix):
    def tot(cls):
        return int(res[res.category == cls].n_class.iloc[0])

    # ---------------- plot (style of 03) ----------------
    plt.rcParams.update({'font.family': 'sans-serif',
                         'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                         'font.size': 8, 'axes.linewidth': 0.7, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none'})
    fig, ax = plt.subplots(figsize=(5.4, 3.9))
    width, step = 0.14, 0.18
    centers = np.arange(len(CLASSES)) * 1.0
    ymax = 0; tops = {}
    for i, cls in enumerate(CLASSES):
        for j, r in enumerate(REGIONS):
            x = centers[i] + (j - 1.5) * step
            row = res[(res.category == cls) & (res.region == r)].iloc[0]
            y = float(row.fold_vs_SNV)
            dots = idf[(idf.category == cls) & (idf.region == r)].set_index('MA_line').loc[SAMPLES].fold_vs_SNV.to_numpy(float)
            okd = dots[np.isfinite(dots)]
            ax.bar(x, y, width=width, color=COLOR[r], edgecolor='none', zorder=2)
            top = y
            if len(okd) >= 2:
                m = okd.mean(); ci = t.ppf(.975, len(okd) - 1) * okd.std(ddof=1) / np.sqrt(len(okd))
                lo, hi = max(m - ci, 0), m + ci
                ax.plot([x, x], [lo, hi], color='#202020', lw=0.8, zorder=4)
                for yy in (lo, hi):
                    ax.plot([x - .035, x + .035], [yy, yy], color='#202020', lw=0.8, zorder=4)
                top = max(top, hi)
            if len(okd):
                ax.scatter(x + np.linspace(-.05, .05, 5)[np.isfinite(dots)], okd, s=7, color='#1a1a1a',
                           edgecolors='white', linewidths=0.2, zorder=5)
                top = max(top, okd.max())
            if r == 'Shuffled knob180':
                lab = f'{y:.2f}  n={row.class_in_region:.1f}'
            else:
                lab = f'{y:.2f}{"*" if row.q_BH < 0.05 else ""}  n={int(row.class_in_region)}'
            txt = ax.text(x, top + 0.2, lab, ha='center', va='bottom', rotation=90, fontsize=7, zorder=10)
            tops[(cls, r)] = (x, txt)
            ymax = max(ymax, top)
    ax.axhline(1, color='#555', linestyle=(0, (3, 2)), linewidth=0.7, zorder=1)
    # set a provisional ylim, then measure where the rotated labels end (data units)
    ax.set_ylim(0, ymax * 1.6)
    fig.canvas.draw()
    inv = ax.transData.inverted()
    def label_top(txt):
        return inv.transform(txt.get_window_extent())[1, 1]
    lab_top = max(label_top(tx) for _, tx in tops.values())
    pad = ymax * 0.04
    for cls in CLASSES:
        (x1, tx1), (x2, tx2) = tops[(cls, 'Knob180')], tops[(cls, 'Shuffled knob180')]
        row = res[(res.category == cls) & (res.region == 'Shuffled knob180')].iloc[0]
        p = row.p_knob_vs_shuffle_empirical
        ptxt = f'p < {1/(N+1):.3f}' if p <= 1 / (N + 1) + 1e-12 else f'p = {p:.3f}'
        yb = max(label_top(tx1), label_top(tx2)) + pad
        ax.plot([x1, x1, x2, x2], [yb - pad * .6, yb, yb, yb - pad * .6], color='#202020', lw=0.7)
        ax.text((x1 + x2) / 2, yb + pad * .2, ptxt, ha='center', va='bottom', fontsize=7)
        lab_top = max(lab_top, yb + pad * 2)
    ax.set_ylim(0, lab_top * 1.28)   # headroom for the legend
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_axisbelow(True); ax.grid(axis='y', linewidth=0.5, alpha=0.25)
    labels = [f'Indels 1–50 bp\n(n = {tot("Indels"):,})', f'SVs >50 bp\n(n = {tot("Validated SVs"):,})']
    ax.set_xticks(centers, labels, fontsize=9); ax.tick_params(axis='x', length=0)
    ax.set_xlim(centers[0] - .5, centers[-1] + .5)
    ax.set_ylabel('Fold enrichment relative to SNVs\n(class proportion / SNV proportion)', fontsize=9)
    handles = [Patch(facecolor=COLOR[r], edgecolor='none') for r in REGIONS] + [
        Line2D([], [], marker='o', ls='none', ms=3, mfc='#1a1a1a', mec='white', mew=0.2),
        Line2D([], [], color='#202020', lw=0.8, marker='_', ms=5)]
    names = ['Knob180 (raw hits)', f'Shuffled knob180 ({N:,}×)', 'Centromere (tentative)',
             'Intergenic', 'MA line', '95% CI']
    ax.legend(handles, names, loc='upper left', ncol=2, frameon=False, fontsize=7.5,
              handlelength=1.1, handletextpad=0.4, columnspacing=1.0,
              bbox_to_anchor=(0.01, 1.0), borderaxespad=0)
    fig.tight_layout(pad=0.3)
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(f'{prefix}.{ext}', dpi=600 if ext == 'png' else None,
                    bbox_inches='tight', pad_inches=0.03)
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input-dir', default=str(HERE))
    ap.add_argument('--knob-gff', default=str(HERE.parent / 'J702_flip.fa.mod.EDTA.TEanno.gff3'))
    ap.add_argument('--gene-gff', default=str(HERE / 'J702.liftoff.gff3'))
    ap.add_argument('--n-shuffle', type=int, default=1000)
    ap.add_argument('--threads', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 1)))
    ap.add_argument('--bedtools', default='bedtools')
    ap.add_argument('--work-dir', default=str(HERE / 'knob_shuffle_raw'))
    ap.add_argument('--out-prefix', default='j702_region_enrichment_raw_knob180_shuffle')
    ap.add_argument('--plot-only', action='store_true', help='redraw from existing TSVs')
    a = ap.parse_args()
    root, wd = Path(a.input_dir), Path(a.work_dir)
    if a.plot_only:
        res = pd.read_csv(root / f'{a.out_prefix}.tsv', sep='\t')
        idf = pd.read_csv(root / f'{a.out_prefix}.per_line.tsv', sep='\t')
        n = len(pd.read_csv(root / f'{a.out_prefix}.null.tsv', sep='\t'))
        plot(res, idf, n, root / a.out_prefix)
        return
    wd.mkdir(exist_ok=True)

    knob_raw = raw_knob(a.knob_gff)
    gaps = {c: perm.non_gap_intervals(c)[1] for c in LENS}
    (wd / 'genome.txt').write_text(''.join(f'{c}\t{n}\n' for c, n in LENS.items()))
    (wd / 'AGP_U_gaps.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c in LENS for s, e in gaps[c]))
    (wd / 'knob180_raw.bed').write_text(''.join(f'{c}\t{s}\t{e}\n' for c, s, e in knob_raw))

    kd = defaultdict(list)
    for c, s, e in knob_raw:
        kd[c].append((s, e))
    feat = {'Centromere': {c: as_arrays([CENTROMERES[c]]) for c in LENS},
            'Knob180': {c: as_arrays(kd[c]) for c in LENS},
            'Genic': {c: as_arrays(v) for c, v in reg.genes(a.gene_gff).items()}}
    gap_arr = {c: as_arrays(gaps[c]) for c in LENS}

    # events per class/chrom, AGP-gap events dropped
    events = reg.load_events(root)
    E = {}
    for cls in ALL:
        d = {c: ([], [], []) for c in LENS}
        for sample, c, s, e, _ in events[cls]:
            d[c][0].append(s); d[c][1].append(e); d[c][2].append(sample)
        E[cls] = {}
        for c in LENS:
            s, e, smp = np.array(d[c][0], np.int64), np.array(d[c][1], np.int64), np.array(d[c][2])
            k = ~hit(s, e, gap_arr[c])
            E[cls][c] = (s[k], e[k], smp[k])

    # observed exclusive partition
    counts = defaultdict(int); totals = defaultdict(int)
    not_cen = {}   # events eligible for knob (not centromere), reused for shuffles
    for cls in ALL:
        not_cen[cls] = {}
        for c in LENS:
            s, e, smp = E[cls][c]
            left = np.ones(len(s), bool)
            for r in PART:
                h = hit(s, e, feat[r][c]) & left
                for l in SAMPLES:
                    counts[(cls, l, r)] += int((h & (smp == l)).sum())
                left &= ~h
            for l in SAMPLES:
                counts[(cls, l, 'Intergenic')] += int((left & (smp == l)).sum())
                totals[(cls, l)] += int((smp == l).sum())
            nc = ~hit(s, e, feat['Centromere'][c])
            not_cen[cls][c] = (s[nc], e[nc], smp[nc])

    # shuffles (parallel; workers inherit not_cen via fork)
    shuf_counts = defaultdict(int)   # (cls, line) summed over shuffles
    per_shuf = []
    sdir = wd / 'shuffles'; sdir.mkdir(exist_ok=True)
    global _WORK
    _WORK = dict(bedtools=a.bedtools, wd=wd, sdir=sdir, not_cen=not_cen)
    ctx = mp.get_context('fork')
    with ctx.Pool(a.threads) as pool:
        for n_done, (row, lc) in enumerate(pool.imap_unordered(one_shuffle, range(1, a.n_shuffle + 1)), 1):
            per_shuf.append(row)
            for k, v in lc.items():
                shuf_counts[k] += v
            if n_done % 100 == 0:
                print(f'shuffle {n_done}/{a.n_shuffle}', flush=True)
    null = pd.DataFrame(per_shuf).fillna(0).sort_values('seed')
    null.to_csv(root / f'{a.out_prefix}.null.tsv', sep='\t', index=False)
    N = a.n_shuffle

    def tot(cls):
        return sum(totals[(cls, l)] for l in SAMPLES)

    rows, indiv = [], []
    for cls in CLASSES:
        n, ns = tot(cls), tot('SNVs')
        for r in REGIONS:
            if r == 'Shuffled knob180':
                k = null[cls].mean(); ks = null['SNVs'].mean()
                fold = (k / n) / (ks / ns)
                per = (null[cls] / n) / (null['SNVs'] / ns)
                obs = rows[-1]['fold_vs_SNV']   # Knob180 row just before
                m = per.mean()
                p_emp = (1 + np.sum(np.abs(per - m) >= abs(obs - m))) / (N + 1)
                rows.append(dict(category=cls, region=r, n_class=n, class_in_region=k, n_SNV=ns,
                                 SNV_in_region=ks, fold_vs_SNV=fold,
                                 shuffle_fold_q2_5=per.quantile(.025), shuffle_fold_q97_5=per.quantile(.975),
                                 p_knob_vs_shuffle_empirical=p_emp, p_fisher=np.nan))
                for l in SAMPLES:
                    k1, n1 = shuf_counts[(cls, l)] / N, totals[(cls, l)]
                    ks1, ns1 = shuf_counts[('SNVs', l)] / N, totals[('SNVs', l)]
                    indiv.append(dict(category=cls, region=r, MA_line=l, class_in_region=k1, n_class=n1,
                                      SNV_in_region=ks1, n_SNV=ns1,
                                      fold_vs_SNV=(k1 / n1) / (ks1 / ns1) if ks1 and n1 else np.nan))
                continue
            k = sum(counts[(cls, l, r)] for l in SAMPLES)
            ks = sum(counts[('SNVs', l, r)] for l in SAMPLES)
            _, p = fisher_exact([[k, n - k], [ks, ns - ks]])
            rows.append(dict(category=cls, region=r, n_class=n, class_in_region=k, n_SNV=ns,
                             SNV_in_region=ks, fold_vs_SNV=(k / n) / (ks / ns), p_fisher=p))
            for l in SAMPLES:
                k1, n1 = counts[(cls, l, r)], totals[(cls, l)]
                ks1, ns1 = counts[('SNVs', l, r)], totals[('SNVs', l)]
                indiv.append(dict(category=cls, region=r, MA_line=l, class_in_region=k1, n_class=n1,
                                  SNV_in_region=ks1, n_SNV=ns1,
                                  fold_vs_SNV=(k1 / n1) / (ks1 / ns1) if ks1 and n1 else np.nan))
    res = pd.DataFrame(rows)
    ok = res.p_fisher.notna()
    res.loc[ok, 'q_BH'] = bh(res.loc[ok, 'p_fisher'])
    idf = pd.DataFrame(indiv)
    res.to_csv(root / f'{a.out_prefix}.tsv', sep='\t', index=False)
    idf.to_csv(root / f'{a.out_prefix}.per_line.tsv', sep='\t', index=False)

    plot(res, idf, N, root / a.out_prefix)


    pd.set_option('display.width', 220)
    print(f'raw knob180 hits: {len(knob_raw):,}')
    snv_obs = sum(counts[('SNVs', l, "Knob180")] for l in SAMPLES)
    print(f'SNVs in knob180: {snv_obs}; mean in shuffled: {null.SNVs.mean():.1f}')
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
