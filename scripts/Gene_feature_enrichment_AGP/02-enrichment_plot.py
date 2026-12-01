#!/usr/bin/env python3
"""Compact, publication-ready grouped J702 enrichment plot (linear y-axis).

Run with the two AGP gap-excluded TSV
files in the same directory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy.stats import t

HERE = Path(__file__).resolve().parent
pooled = pd.read_csv(HERE / 'j702_AGP_gap_excluded_permutation_results.tsv', sep='\t')
indiv = pd.read_csv(HERE / 'j702_AGP_gap_excluded_individual_enrichments.tsv', sep='\t')

classes = ['SNVs', 'Indels', 'Validated SVs', 'Active TEs']
features = ['CDS', 'UTR', 'Intron', 'Intergenic']
lines = ['B73D1', 'B73D2', 'B73D4', 'B73D7c', 'B73D10']
color = {'CDS': '#337cb7', 'UTR': '#e47b22', 'Intron': '#0d9878', 'Intergenic': '#98a7b7'}
labels = ['SNVs\n(n = 17,115)', 'Indels 1–50 bp\n(n = 4,854)',
          'SVs >50 bp\n(n = 523)', 'Active TE ins.\n(n = 255)']

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7, 'axes.linewidth': 0.6,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2, 'ytick.major.size': 2,
    'pdf.fonttype': 42, 'svg.fonttype': 'none',
})

YTOP = 32
fig, ax = plt.subplots(figsize=(3.9, 2.2))

width = 0.17          # bar width
step = 0.17           # bar-to-bar spacing inside a group (= width: bars touch, no gap)
group_gap = 0.14      # white space between groups (one bar width)
centers = np.arange(len(classes)) * (len(features) * step + group_gap)
for i, cat in enumerate(classes):
    for j, feat in enumerate(features):
        x = centers[i] + (j - 1.5) * step
        r = pooled.loc[(pooled.category == cat) & (pooled.feature == feat)].iloc[0]
        y = float(r.fold_enrichment)
        q = float(r.q_BH_all_16)
        dots = (indiv.loc[(indiv.category == cat) & (indiv.feature == feat)]
                .set_index('MA_line').loc[lines].fold_enrichment.to_numpy(dtype=float))
        mean = dots.mean()
        ci = float(t.ppf(0.975, 4) * dots.std(ddof=1) / np.sqrt(5))
        lo, hi = max(mean - ci, 0), mean + ci

        ax.bar(x, y, width=width, color=color[feat], edgecolor='none', zorder=2)
        ax.plot([x, x], [lo, hi], color='#202020', lw=0.6, zorder=4)
        for yy in (lo, hi):
            ax.plot([x - 0.03, x + 0.03], [yy, yy], color='#202020', lw=0.6, zorder=4)
        ax.scatter(x + np.linspace(-0.045, 0.045, 5), dots, s=3.5, color='#1a1a1a',
                   edgecolors='white', linewidths=0.2, zorder=5)

        # significance star just above the highest element (bar, dots, CI cap); no value label
        top = max(y, dots.max(), hi)
        if q < 0.05:
            ax.text(x, top + 0.2, '*', ha='center', va='bottom', fontsize=8, color='#151515', zorder=10)

ax.set_ylim(0, YTOP)
ax.set_yticks([0, 5, 10, 15, 20, 25, 30])
ax.tick_params(axis='y', labelsize=6.5, pad=1.5)
ax.axhline(1, color='#555', linestyle=(0, (3, 2)), linewidth=0.6, zorder=1)
ax.spines[['top', 'right']].set_visible(False)
ax.set_axisbelow(True)
ax.grid(axis='y', linewidth=0.5, alpha=0.25)

ax.set_xticks(centers, labels, fontsize=6.5)
ax.tick_params(axis='x', length=0, pad=2)
ax.set_xlim(centers[0] - 2 * step - group_gap / 2, centers[-1] + 2 * step + group_gap / 2)
ax.set_ylabel('Fold enrichment\n(observed / expected)', fontsize=7, labelpad=1.5)

handles = [Patch(facecolor=color[f], edgecolor='none') for f in features] + [
    Line2D([], [], marker='o', ls='none', ms=2.2, mfc='#1a1a1a', mec='white', mew=0.2),
    Line2D([], [], color='#202020', lw=0.6, marker='_', ms=4),
]
names = features + ['MA line', '95% CI']
ax.legend(handles, names, loc='lower left', ncol=6, frameon=False, fontsize=6,
          handlelength=0.9, handletextpad=0.3, columnspacing=0.7,
          bbox_to_anchor=(0.0, 1.0), borderaxespad=0.2)

fig.tight_layout(pad=0.3)
for ext in ['png', 'pdf', 'svg']:
    fig.savefig(HERE / f'j702_AGP_enrichment_single_chart_clear_numbers.{ext}',
                dpi=600 if ext == 'png' else None, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
