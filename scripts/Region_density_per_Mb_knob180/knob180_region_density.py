#!/usr/bin/env python3
"""Density of private SNVs, indels and validated SVs in J702 knob180 arrays,
centromeres and intergenic sequence, compared with bedtools-shuffled regions.

Produces j702_region_perline_badbin_knob_genomewide_pieces1Mb.density.{png,pdf,svg}
(three panels: SNVs / indels / SVs per Mb per MA line) plus tables.

Analysis (done separately for each MA line l):
  1. Bad bins       : l's own SyRI 500 kb bad bins; together with AGP U gaps they are
                      the "excluded" sequence for l.
  2. Knob180_l      : EDTA knob180 hits on chr7 + chr8; hits overlapping l's excluded
                      sequence are dropped; the rest are merged when <= 100 kb apart,
                      never across an excluded interval.
     Centromere     : tentative J702 centromere spans (minus AGP gaps), same for all lines.
     Intergenic_l   : chr1-10 minus AGP gaps, centromeres, knob180_l and Liftoff genes.
  3. Events         : each event is represented by its midpoint (SNV / insertion = its
                      position, deletion = middle of the deleted span) and assigned to one
                      region in the order centromere > knob180 > genic > intergenic.
  4. Shuffles       : for seed i = 1..N, each region is shuffled genome-wide
                      (bedtools shuffle -noOverlapping -excl <l's bad bins + gaps> -seed i;
                      knob180 blocks are first cut into <= 1 Mb pieces; intergenic
                      intervals are given largest-first with -maxTries 10000). Only l's
                      events are counted in l's shuffled regions; a shuffled knob180 event
                      must also lie outside the real centromeres.
  5. Statistics     : density = sum_l events / sum_l Mb (events per Mb per MA line),
                      pooled per seed; p = (1 + #{|x_k - m| >= |obs - m|}) / (N + 1)
                      (two-sided empirical); dots = per-line densities; error bars = 95% t CI
                      of the five line values.

Usage (see run_knob180_region_density.sh):
  python knob180_region_density.py --bedtools /path/to/bedtools --threads 32
"""
import argparse
import gzip
import multiprocessing as mp
import os
import subprocess
from bisect import bisect_left
from collections import defaultdict
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------- constants
SAMPLES = ['B73D1', 'B73D2', 'B73D4', 'B73D7c', 'B73D10']
LENS = dict(zip([f'chr{i}_RagTag' for i in range(1, 11)],
                [309250393, 244670983, 238133467, 250364173, 229417621,
                 185128220, 209628844, 203806315, 169206907, 152505778]))
# RagTag AGP U gaps, 1-based inclusive
AGP_GAPS = {
    1: [(227737471, 227737570), (227833316, 227833415), (251533638, 251533737), (256911578, 256911677)],
    2: [(1010499, 1010598), (196563057, 196563156), (196842210, 196842309)],
    3: [(27523808, 27523907), (238064820, 238064919)],
    4: [(2206131, 2206230), (15198572, 15198671), (17379673, 17379772), (17613298, 17613397)],
    5: [(180583831, 180583930), (204240786, 204240885)],
    6: [(9432332, 9432431), (16775056, 16775155), (17398907, 17399006), (101805814, 101805913),
        (179187233, 179187332)],
    7: [],
    8: [(11111780, 11111879), (147545171, 147545270), (173693292, 173693391)],
    9: [(132336276, 132336375), (143248660, 143248759), (152854852, 152854951), (160922513, 160922612),
        (164659442, 164659541)],
    10: []}
# tentative J702 centromeres (0-based half-open)
CENTROMERES = {
    'chr1_RagTag': (137822536, 139057024), 'chr2_RagTag': (96062225, 98111512),
    'chr3_RagTag': (86349928, 88239902), 'chr4_RagTag': (109019215, 110699213),
    'chr5_RagTag': (104490280, 106310257), 'chr6_RagTag': (61044759, 63221738),
    'chr7_RagTag': (56189237, 57761908), 'chr8_RagTag': (50558812, 52448798),
    'chr9_RagTag': (61572438, 63207422), 'chr10_RagTag': (50772346, 52708768)}
KNOB_CHROMS = ['chr7_RagTag', 'chr8_RagTag']
BAD_BINS = ('/scratch/ak18787/B73_project/vcf_comparison_re_after_normalization/vcf_to_compare/'
            'three_callers_private_500kb/syri/bad_500kb_bins/{file_line}.bad_500kb_bins.bed')
FILE_LINE = {'B73D7c': 'B73D7c1'}              # bad-bin file name differs for this line

CLASSES = ['SNVs', 'Indels', 'Validated SVs']
REAL = ['Knob180', 'Centromere', 'Intergenic']
SHUF = {r: f'Shuffled {r.lower()}' for r in REAL}
REGIONS = [x for r in REAL for x in (r, SHUF[r])]
SHUFFLE_OPTS = {'Knob180': ['-noOverlapping'], 'Centromere': ['-noOverlapping'],
                'Intergenic': ['-noOverlapping', '-maxTries', '10000']}
COLOR = {'Knob180': '#8c510a', 'Shuffled knob180': '#dfc27d',
         'Centromere': '#444444', 'Shuffled centromere': '#b0b0b0',
         'Intergenic': '#5f7a95', 'Shuffled intergenic': '#c3cfdb'}


# ----------------------------------------------------------------------------- intervals
def merge(iv):
    out = []
    for a, b in sorted((int(a), int(b)) for a, b in iv if b > a):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def subtract(A, B):
    """merged A minus merged B."""
    out, j = [], 0
    for a, b in A:
        cur = a
        while j < len(B) and B[j][1] <= cur:
            j += 1
        k = j
        while k < len(B) and B[k][0] < b:
            if B[k][0] > cur:
                out.append((cur, B[k][0]))
            cur = max(cur, B[k][1])
            k += 1
        if cur < b:
            out.append((cur, b))
    return out


def bp(iv):
    return sum(b - a for a, b in iv)


def as_arrays(iv):
    m = merge(iv)
    return np.array([a for a, _ in m], np.int64), np.array([b for _, b in m], np.int64)


def hit(s, e, arr):
    """boolean: interval [s, e) overlaps any merged interval in arr."""
    a, b = arr
    if len(a) == 0:
        return np.zeros(len(s), bool)
    j = np.searchsorted(a, e, side='left') - 1
    return (j >= 0) & (b[np.maximum(j, 0)] > s)


def knob_blocks(raw, brk, gap):
    """knob180 hits on one chromosome -> blocks merged <= gap apart, broken at brk."""
    starts = [x for x, _ in brk]
    blocks = []
    for a, b in sorted(raw):
        j = bisect_left(starts, b) - 1
        if j >= 0 and brk[j][1] > a:
            continue                                   # hit overlaps bad bin / gap: drop
        seg = bisect_left(starts, a)                   # which gap-free segment it is in
        if blocks and a - blocks[-1][1] <= gap and blocks[-1][2] == seg:
            blocks[-1][1] = max(blocks[-1][1], b)
        else:
            blocks.append([a, b, seg])
    return [(a, b) for a, b, _ in blocks]


# ----------------------------------------------------------------------------- inputs
def agp_gaps(c):
    return merge((a - 1, b) for a, b in AGP_GAPS[int(c.split('_')[0][3:])])


def read_bed(path):
    d = defaultdict(list)
    for line in open(path):
        x = line.split()
        if len(x) >= 3 and x[0] in LENS:
            d[x[0]].append((int(x[1]), int(x[2])))
    return {c: merge(d[c]) for c in LENS}


def raw_knob(path):
    out = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or 'Name=knob180;' not in line:
                continue
            f = line.split('\t', 5)
            if f[0] in LENS:
                out[f[0]].append((int(f[3]) - 1, int(f[4])))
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


def load_events(root):
    """(line, chrom, start, end) per class; 0-based half-open."""
    ev = defaultdict(list)
    for fn, cls in [('private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz', 'SNVs'),
                    ('private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz', 'Indels')]:
        with gzip.open(root / fn, 'rt') as fh:
            for line in fh:
                if line.startswith('##'):
                    continue
                if line.startswith('#CHROM'):
                    samples = line.rstrip().split('\t')[9:]
                    continue
                a = line.rstrip().split('\t')
                c = a[0]
                if c not in LENS:
                    continue
                pos, ref, alt = int(a[1]), a[3], a[4]
                if cls == 'Indels':
                    d = len(alt) - len(ref)
                    if not 1 <= abs(d) <= 50:
                        continue
                    s, e = (pos, pos + len(ref) - 1) if d < 0 else (pos - 1, pos)
                else:
                    s, e = pos - 1, pos
                for sample, gt in zip(samples, a[9:]):
                    if any(x not in ('0', '.') for x in gt.split(':', 1)[0].replace('|', '/').split('/')):
                        ev[cls].append((sample, c, s, e))
                        break
    for kind, fn in [('INS', 'insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv'),
                     ('DEL', 'deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv')]:
        df = pd.read_csv(root / fn, sep='\t')
        flags = (['own_start_pass', 'own_end_pass', 'j702_junction_pass'] if kind == 'INS'
                 else ['own_junction_pass', 'j702_start_pass', 'j702_end_pass'])
        depth = 'own_depth_ratio' if kind == 'INS' else 'j702_depth_ratio'
        df = df[df[flags].eq('PASS').all(axis=1) & df[depth].ge(.70)]
        for r in df.itertuples(index=False):
            if r.chrom in LENS:
                pos = int(r.pos)
                s, e = (pos - 1, pos) if kind == 'INS' else (pos - 1, int(r.end))
                ev['Validated SVs'].append((r.sample.replace('B73D7c1', 'B73D7c'), r.chrom, s, e))
    return ev


# ----------------------------------------------------------------------------- shuffles
_W = {}


def one_shuffle(seed):
    """one seed: shuffle every region of every line, count that line's midpoints."""
    w, row = _W, {'seed': seed}
    for l in SAMPLES:
        for r in REAL:
            out = subprocess.run([w['bedtools'], 'shuffle', '-i', str(w['beds'][l][r]),
                                  '-g', str(w['genome']), '-excl', str(w['excl'][l]),
                                  '-seed', str(seed)] + SHUFFLE_OPTS[r],
                                 check=True, capture_output=True, text=True).stdout
            df = (pd.read_csv(StringIO(out), sep='\t', header=None, usecols=[0, 1, 2]) if out
                  else pd.DataFrame(columns=[0, 1, 2]))
            row[f'{r}|placed|{l}'] = len(df)
            size = 0
            for cls in CLASSES:
                row[f'{r}|{cls}|{l}'] = 0
            for c, g in df.groupby(0):
                iv = merge(zip(g[1].to_numpy(), g[2].to_numpy()))
                if r == 'Knob180':
                    iv = subtract(iv, w['cen'][c])          # same rule as the real knob
                size += bp(iv)
                arr = as_arrays(iv)
                for cls in CLASSES:
                    m = w['mid'][cls][l][c]
                    row[f'{r}|{cls}|{l}'] += int(hit(m, m + 1, arr).sum())
            row[f'{r}|bp|{l}'] = size
    return row


# ----------------------------------------------------------------------------- statistics
def emp_p(obs, null):
    null = np.asarray(null, float)
    m = null.mean()
    return (1 + np.sum(np.abs(null - m) >= abs(obs - m))) / (len(null) + 1)


def ci95(v):
    v = np.asarray(v, float)
    h = t.ppf(.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return max(v.mean() - h, 0), v.mean() + h


# ----------------------------------------------------------------------------- figure
def plot_density(res, idf, N, knob_mb, path_prefix):
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                         'font.size': 8, 'axes.linewidth': 0.7, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    names = {'SNVs': 'SNVs', 'Indels': 'Indels 1–50 bp', 'Validated SVs': 'SVs >50 bp'}
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.0))
    w = 0.12
    for ax, cls in zip(axes, CLASSES):
        xs, tops, txt = {}, {}, {}
        for j, r in enumerate(REGIONS):
            x = (j - (len(REGIONS) - 1) / 2) * w
            y = float(res[(res.category == cls) & (res.region == r)].per_Mb_per_line.iloc[0])
            dots = (idf[(idf.category == cls) & (idf.region == r)]
                    .set_index('MA_line').loc[SAMPLES].per_Mb_per_line.to_numpy(float))
            ax.bar(x, y, width=w, color=COLOR[r], edgecolor='none', zorder=2)
            lo, hi = ci95(dots)
            ax.plot([x, x], [lo, hi], color='#202020', lw=0.8, zorder=4)
            for yy in (lo, hi):
                ax.plot([x - .03, x + .03], [yy, yy], color='#202020', lw=0.8, zorder=4)
            ax.scatter(x + np.linspace(-.04, .04, 5), dots, s=6, color='#1a1a1a',
                       edgecolors='white', linewidths=0.2, zorder=5)
            xs[r], tops[r] = x, max(y, hi, dots.max())
            txt[r] = ax.text(x, tops[r], f'{y:.3g}', ha='center', va='bottom', rotation=90,
                             fontsize=6.5, zorder=10)
        # y-limit that leaves room for value labels and p-value brackets
        ylim = max(tops.values()) * 1.8
        for _ in range(8):
            ax.set_ylim(0, ylim)
            for r, tx in txt.items():
                tx.set_y(tops[r] + ylim * 0.012)
            fig.canvas.draw()
            inv = ax.transData.inverted()
            lt = {r: inv.transform((0, tx.get_window_extent().y1))[1] for r, tx in txt.items()}
            need = (max(max(lt[r], lt[SHUF[r]]) for r in REAL) + ylim * 0.09) / 0.82
            if abs(need - ylim) / ylim < 0.02:
                break
            ylim = need
        inv = ax.transData.inverted()
        lt = {r: inv.transform((0, tx.get_window_extent().y1))[1] for r, tx in txt.items()}
        for r in REAL:
            p = float(res[(res.category == cls) & (res.region == SHUF[r])].p_real_vs_shuffled.iloc[0])
            label = f'p < {1 / (N + 1):.3f}' if p <= 1 / (N + 1) + 1e-12 else f'p = {p:.3f}'
            yb = max(lt[r], lt[SHUF[r]]) + ylim * 0.025
            x1, x2 = xs[r], xs[SHUF[r]]
            ax.plot([x1, x1, x2, x2], [yb - ylim * .012, yb, yb, yb - ylim * .012], color='#202020', lw=0.7)
            ax.text((x1 + x2) / 2, yb + ylim * .005, label, ha='center', va='bottom', fontsize=6.5)
        ax.set_ylim(0, ylim)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_axisbelow(True); ax.grid(axis='y', linewidth=0.5, alpha=0.25)
        ax.set_xticks([]); ax.set_xlim(-0.4, 0.4)
        n = int(res.loc[res.category == cls, 'n_class'].iloc[0])
        ax.set_title(f'{names[cls]} (n = {n:,})', fontsize=9)
        ax.set_ylabel(f'{names[cls].split()[0]} per Mb per MA line', fontsize=8.5)
    handles = [Patch(facecolor=COLOR[r], edgecolor='none') for r in REGIONS] + [
        Line2D([], [], marker='o', ls='none', ms=3, mfc='#1a1a1a', mec='white', mew=0.2),
        Line2D([], [], color='#202020', lw=0.8, marker='_', ms=5)]
    labels = [f'Knob180 chr7+8 ({knob_mb:.1f} Mb)', f'Shuffled knob180 ({N:,}×)', 'Centromere (tentative)',
              f'Shuffled centromere ({N:,}×)', 'Intergenic', f'Shuffled intergenic ({N:,}×)', 'MA line', '95% CI']
    fig.legend(handles, labels, loc='lower center', ncol=8, frameon=False, fontsize=7.5,
               handlelength=1.0, handletextpad=0.35, columnspacing=0.9, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=[0, 0.06, 1, 1], pad=0.4)
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(f'{path_prefix}.density.{ext}', dpi=600 if ext == 'png' else None,
                    bbox_inches='tight', pad_inches=0.03)
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--input-dir', default=str(HERE), help='folder with the VCFs and SV validation tables')
    ap.add_argument('--knob-gff', default=str(HERE.parent / 'J702_flip.fa.mod.EDTA.TEanno.gff3'))
    ap.add_argument('--gene-gff', default=str(HERE / 'J702.liftoff.gff3'))
    ap.add_argument('--bad-bins', default=BAD_BINS, help='per-line BED; {file_line} is substituted')
    ap.add_argument('--knob-merge-kb', type=float, default=100.0)
    ap.add_argument('--knob-piece-mb', type=float, default=1.0, help='knob180 piece size for shuffling')
    ap.add_argument('--n-shuffle', type=int, default=1000)
    ap.add_argument('--bedtools', default='bedtools')
    ap.add_argument('--threads', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 1)))
    ap.add_argument('--work-dir', default=str(HERE / 'perline_badbin_knob_genomewide_pieces1Mb'))
    ap.add_argument('--out-prefix', default='j702_region_perline_badbin_knob_genomewide_pieces1Mb')
    a = ap.parse_args()
    root, wd = Path(a.input_dir), Path(a.work_dir)
    wd.mkdir(exist_ok=True)
    N = a.n_shuffle

    # ---- shared regions ----
    gaps = {c: agp_gaps(c) for c in LENS}
    cen = {c: subtract([CENTROMERES[c]], gaps[c]) for c in LENS}
    gen = genes(a.gene_gff)
    knob_raw = raw_knob(a.knob_gff)
    genome = wd / 'genome.txt'
    genome.write_text(''.join(f'{c}\t{n}\n' for c, n in LENS.items()))
    cen_bed = wd / 'centromere.bed'
    cen_bed.write_text(''.join(f'{c}\t{s}\t{e}\n' for c in LENS for s, e in cen[c]))

    # ---- per-line regions and shuffle inputs ----
    knob, ig, rbp, beds, excl_bed = {}, {}, {}, {}, {}
    step = int(a.knob_piece_mb * 1e6)
    for l in SAMPLES:
        (wd / l).mkdir(exist_ok=True)
        bad = read_bed(a.bad_bins.format(file_line=FILE_LINE.get(l, l)))
        excl = {c: merge(bad[c] + gaps[c]) for c in LENS}
        knob[l] = {c: knob_blocks(knob_raw[c], excl[c], a.knob_merge_kb * 1e3) if c in KNOB_CHROMS else []
                   for c in LENS}
        ig[l] = {c: subtract([(0, LENS[c])], merge(gaps[c] + cen[c] + knob[l][c] + gen[c])) for c in LENS}
        rbp[l] = {'Knob180': sum(bp(subtract(knob[l][c], cen[c])) for c in LENS),
                  'Centromere': sum(bp(cen[c]) for c in LENS),
                  'Intergenic': sum(bp(ig[l][c]) for c in LENS)}
        excl_bed[l] = wd / l / 'excluded_gaps_badbins.bed'
        excl_bed[l].write_text(''.join(f'{c}\t{s}\t{e}\n' for c in LENS for s, e in excl[c]))
        (wd / l / 'knob180_chr7_chr8_blocks.bed').write_text(
            ''.join(f'{c}\t{s}\t{e}\n' for c in LENS for s, e in knob[l][c]))
        kb = wd / l / f'knob180_shuffle_pieces_{a.knob_piece_mb:g}Mb.bed'
        kb.write_text(''.join(f'{c}\t{x}\t{min(x + step, e)}\n'
                              for c in LENS for s, e in knob[l][c] for x in range(s, e, step)))
        igb = wd / l / 'intergenic_largest_first.bed'
        igb.write_text(''.join(f'{c}\t{s}\t{e}\n' for c, s, e in
                               sorted(((c, s, e) for c in LENS for s, e in ig[l][c]), key=lambda r: r[1] - r[2])))
        beds[l] = {'Knob180': kb, 'Centromere': cen_bed, 'Intergenic': igb}

    # ---- event midpoints per line (events in AGP gaps dropped; none expected) ----
    mid = {cls: {l: {c: [] for c in LENS} for l in SAMPLES} for cls in CLASSES}
    for cls, evs in load_events(root).items():
        for l, c, s, e in evs:
            mid[cls][l][c].append((s + e) // 2 if e - s > 1 else s)
    for cls in CLASSES:
        for l in SAMPLES:
            for c in LENS:
                m = np.array(mid[cls][l][c], np.int64)
                mid[cls][l][c] = m[~hit(m, m + 1, as_arrays(gaps[c]))]

    # ---- observed counts: centromere > knob180 > genic > intergenic ----
    counts, totals = defaultdict(int), defaultdict(int)
    for l in SAMPLES:
        feat = [('Centromere', cen), ('Knob180', knob[l]), ('Genic', gen)]
        for cls in CLASSES:
            for c in LENS:
                m = mid[cls][l][c]
                left = np.ones(len(m), bool)
                for r, iv in feat:
                    h = hit(m, m + 1, as_arrays(iv[c])) & left
                    counts[(cls, l, r)] += int(h.sum())
                    left &= ~h
                counts[(cls, l, 'Intergenic')] += int(left.sum())
                totals[(cls, l)] += len(m)

    # ---- shuffles ----
    global _W
    _W = dict(bedtools=a.bedtools, genome=genome, beds=beds, excl=excl_bed, mid=mid, cen=cen)
    rows = []
    with mp.get_context('fork').Pool(a.threads) as pool:
        for n, row in enumerate(pool.imap_unordered(one_shuffle, range(1, N + 1)), 1):
            rows.append(row)
            if n % 100 == 0:
                print(f'shuffle {n}/{N}', flush=True)
    null = pd.DataFrame(rows).sort_values('seed')
    null.to_csv(root / f'{a.out_prefix}.density_null.tsv', sep='\t', index=False)

    # ---- densities and p-values ----
    res, idf = [], []
    for cls in CLASSES:
        n = sum(totals[(cls, l)] for l in SAMPLES)
        for r in REAL:
            k = sum(counts[(cls, l, r)] for l in SAMPLES)
            Mb = sum(rbp[l][r] for l in SAMPLES) / 1e6
            obs = k / Mb
            kn = sum(null[f'{r}|{cls}|{l}'] for l in SAMPLES)
            Mbn = sum(null[f'{r}|bp|{l}'] for l in SAMPLES) / 1e6
            dn = kn / Mbn
            res.append(dict(category=cls, region=r, n_class=n, events_in_region=k, region_Mb_all_lines=Mb,
                            per_Mb_per_line=obs))
            res.append(dict(category=cls, region=SHUF[r], n_class=n, events_in_region=kn.mean(),
                            region_Mb_all_lines=Mbn.mean(), per_Mb_per_line=dn.mean(),
                            null_q2_5=dn.quantile(.025), null_q97_5=dn.quantile(.975),
                            p_real_vs_shuffled=emp_p(obs, dn),
                            intervals_placed_min=min(int(null[f'{r}|placed|{l}'].min()) for l in SAMPLES)))
            for l in SAMPLES:
                idf.append(dict(category=cls, region=r, MA_line=l, events_in_region=counts[(cls, l, r)],
                                region_Mb=rbp[l][r] / 1e6, per_Mb_per_line=counts[(cls, l, r)] / (rbp[l][r] / 1e6)))
                idf.append(dict(category=cls, region=SHUF[r], MA_line=l,
                                events_in_region=null[f'{r}|{cls}|{l}'].mean(),
                                region_Mb=null[f'{r}|bp|{l}'].mean() / 1e6,
                                per_Mb_per_line=(null[f'{r}|{cls}|{l}'] / (null[f'{r}|bp|{l}'] / 1e6)).mean()))
    res, idf = pd.DataFrame(res), pd.DataFrame(idf)
    res.to_csv(root / f'{a.out_prefix}.density.tsv', sep='\t', index=False)
    idf.to_csv(root / f'{a.out_prefix}.density_per_line.tsv', sep='\t', index=False)
    knob_mb = np.mean([rbp[l]['Knob180'] for l in SAMPLES]) / 1e6
    plot_density(res, idf, N, knob_mb, str(root / a.out_prefix))

    pd.set_option('display.width', 200)
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
