#!/usr/bin/env python3
"""Active TE insertion positions relative to genes, observed vs random.

Each insertion is placed on a gene-centred axis:
  0          : inside a gene (Liftoff 'gene', full start..end, either strand)
  -1..-W kb  : upstream of the nearest gene (5' of its TSS, strand-aware)
  +1..+W kb  : downstream of the nearest gene (3' of its TES)
"Nearest gene" = gene whose closest edge is nearest to the insertion.
Insertions farther than --window-kb from every gene are counted but not drawn.

Null: --permutations replicates; in each, every observed insertion is moved to
a uniform random non-gap position on the same chromosome (AGP U gaps excluded,
same chromosome counts per MA line as observed). The null panel shows the
mean count per bin and its 95% interval across replicates.
"""
import argparse
import importlib.util
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
try:
    import statsmodels.stats.multitest  # noqa: F401
except ImportError:  # 01 imports it at module level; unused here
    for m in ['statsmodels', 'statsmodels.stats', 'statsmodels.stats.multitest']:
        sys.modules[m] = types.ModuleType(m)
    sys.modules['statsmodels.stats.multitest'].multipletests = None
spec = importlib.util.spec_from_file_location('perm', HERE / '01-run_agp_gap_excluded_permutation.py')
perm = importlib.util.module_from_spec(spec); spec.loader.exec_module(perm)
LENS = perm.LENS


def load_genes(path):
    g = {c: [] for c in LENS}
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t')
            if len(f) > 6 and f[2] == 'gene' and f[0] in g:
                g[f[0]].append((int(f[3]) - 1, int(f[4]), f[6]))  # 0-based half-open
    out = {}
    for c, v in g.items():
        a = np.array([(s, e, 1 if st == '+' else -1) for s, e, st in v], dtype=np.int64)
        merged = np.array(perm.merge([(s, e) for s, e, _ in v]), dtype=np.int64)
        bys = a[np.argsort(a[:, 0])]
        bye = a[np.argsort(a[:, 1])]
        out[c] = dict(merged=merged, start_sorted=bys, end_sorted=bye)
    return out


def signed_distance(G, pos):
    """pos: 0-based bp array. Returns 0 for genic, negative upstream, positive
    downstream (bp to nearest gene edge, >=1)."""
    pos = np.asarray(pos, dtype=np.int64)
    m = G['merged']
    j = np.searchsorted(m[:, 0], pos, side='right') - 1
    inside = (j >= 0) & (pos < m[np.maximum(j, 0), 1])
    # gene to the left: largest end <= pos
    E = G['end_sorted']; S = G['start_sorted']
    li = np.searchsorted(E[:, 1], pos, side='right') - 1
    ri = np.searchsorted(S[:, 0], pos, side='right')
    dl = np.where(li >= 0, pos - E[np.maximum(li, 0), 1] + 1, np.iinfo(np.int64).max)
    dr = np.where(ri < len(S), S[np.minimum(ri, len(S) - 1), 0] - pos, np.iinfo(np.int64).max)
    left_closer = dl <= dr
    # left gene: insertion is 3' of a + gene (downstream), 5' of a - gene (upstream)
    lstr = E[np.maximum(li, 0), 2]; rstr = S[np.minimum(ri, len(S) - 1), 2]
    d = np.where(left_closer, dl * lstr, -dr * rstr)
    return np.where(inside, 0, d)


def to_bin(d, bin_bp, nb):
    """Bin index: 0..nb-1 upstream (far->near), nb gene, nb+1..2nb downstream; -1 outside."""
    up = (d < 0) & (-d <= nb * bin_bp)
    dn = (d > 0) & (d <= nb * bin_bp)
    b = np.full(d.shape, -1, dtype=np.int64)
    b[up] = nb - 1 - (-d[up] - 1) // bin_bp
    b[d == 0] = nb
    b[dn] = nb + 1 + (d[dn] - 1) // bin_bp
    return b


# TE family groups for bar colours, stacking order bottom -> top (label, colour)
FAMILY_GROUPS = [
    ('DTM_Zm00796', '#0072B2'),
    ('DTH_ZM00358', '#E69F00'),
    ('DTH, other', '#F0E442'),
    ('DTA_ZM00039', '#009E73'),
    ('DTA_ZM00243', '#7FD1B9'),
    ('DTA, other', '#C9EBDF'),
    ('RLC_giepum', '#882E72'),
    ('RLC_nowuv', '#CC79A7'),
    ('RLG_prem1', '#3A3A3A'),
]
SUPERFAMILY = {'DTM': 'Mutator', 'DTH': 'PIF/Harbinger', 'DTA': 'hAT', 'RLC': 'Copia', 'RLG': 'Gypsy'}
TE_SAMPLES = ['B73D1', 'B73D2', 'B73D4', 'B73D7c1', 'B73D10']
# intact LTRs only carry coordinate names in EDTA; family = best maizeTE02052020 blastn hit
LTR_FAMILY_TSV = HERE / 'j702_active_TE_LTR_families.tsv'


def ltr_families():
    if not LTR_FAMILY_TSV.exists():
        return {}
    t = pd.read_csv(LTR_FAMILY_TSV, sep='\t')
    return dict(zip(t.EDTA_name, t.family))


def family_group(ftype, name):
    if name in {g for g, _ in FAMILY_GROUPS}:
        return name
    if ftype.startswith('PIF_Harbinger'):
        return 'DTH, other'
    if ftype.startswith('hAT'):
        return 'DTA, other'
    if ftype.startswith('Copia'):
        return 'RLC, other'
    if ftype.startswith('Gypsy'):
        return 'RLG, other'
    if ftype.startswith('Mutator'):
        return 'DTM, other'
    return 'Other'


def load_families(te_dir):
    """(MA_line, insertion_id) -> (feature_type, family) from <line>_TE_results/combined_matches.csv
    (qualifying matches only, first row per insertion; same source as plot_active_te_superfamily.py)."""
    import csv
    fam = {}
    for s in TE_SAMPLES:
        for r in csv.DictReader(open(Path(te_dir) / f'{s}_TE_results' / 'combined_matches.csv')):
            if r['qualifies'] != 'True':
                continue
            fam.setdefault((s.replace('B73D7c1', 'B73D7c'), r['insertion_id']),
                           (r['feature_type'], r['annotation_name'].replace('_consensus', '')))
    return fam


def add_family(obs, te_dir):
    fam = load_families(te_dir)
    miss = [k for k in zip(obs.MA_line, obs.TE_insertion_ID) if k not in fam]
    if miss:
        print(f'WARNING: {len(miss)} insertions without a TE family, e.g. {miss[:3]}')
    ltr = ltr_families()
    ft = [fam.get(k, ('', '')) for k in zip(obs.MA_line, obs.TE_insertion_ID)]
    ft = [(f, ltr.get(n, n)) for f, n in ft]
    obs['TE_superfamily'] = [f for f, _ in ft]
    obs['TE_family'] = [n for _, n in ft]
    obs['TE_family_group'] = [family_group(f, n) for f, n in ft]


def plot(a, root, obs, tab, nb, nbins):
    obs_counts = tab.observed.to_numpy(); mean = tab.null_mean.to_numpy()
    n = len(obs)
    plt.rcParams.update({'font.family': 'sans-serif',
                         'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
                         'font.size': 6, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6,
                         'ytick.major.width': 0.6, 'xtick.major.size': 2, 'ytick.major.size': 2,
                         'pdf.fonttype': 42, 'svg.fonttype': 'none'})
    x = np.arange(nbins) - nb
    fig, ax = plt.subplots(figsize=(2.9, 1.9))
    if a.color_by == 'family':
        known = [g for g, _ in FAMILY_GROUPS]
        groups = known + sorted(set(obs.TE_family_group) - set(known))
        colmap = dict(FAMILY_GROUPS)
        shown = obs[obs.bin >= 0]
        bottom = np.zeros(nbins)
        handles, labels = [], []
        for g in groups:
            ng = int((obs.TE_family_group == g).sum())
            if ng == 0:
                continue
            cnt = np.bincount(shown[shown.TE_family_group == g].bin, minlength=nbins)
            ax.bar(x, cnt, bottom=bottom, width=0.85, color=colmap.get(g, '#999999'),
                   edgecolor='white', linewidth=0.2, zorder=2)
            bottom += cnt
            sf = SUPERFAMILY.get(g[:3], '')
            if g.endswith('other'):
                k = obs[obs.TE_family_group == g].TE_family.nunique()
                lab = f'{sf}, other ({k} families)'
            else:
                lab = f'{g} ({sf})'
            handles.append(Patch(color=colmap.get(g, '#999999'), lw=0)); labels.append(f'{lab}  {ng}')
        assert (bottom == obs_counts).all(), 'family stack does not match observed counts'
    else:
        cols = np.where(x == 0, '#0d9878', np.where(x < 0, '#5b7fa6', '#c07a3a'))
        ax.bar(x, obs_counts, width=0.85, color=cols, edgecolor='none', zorder=2)
        handles = [Patch(color='#5b7fa6'), Patch(color='#0d9878'), Patch(color='#c07a3a')]
        labels = ['Upstream (5′)', 'Gene body', 'Downstream (3′)']
    ax.step(np.r_[x - .5, x[-1] + .5], np.r_[mean, mean[-1]], where='post', color='#202020',
            lw=0.6, ls=(0, (3, 2)), zorder=3)
    for xi, o, q in zip(x, obs_counts, tab.p_two_sided):
        if o and q < 0.05:
            ax.text(xi, o + 0.3, '*', ha='center', va='bottom', fontsize=7, zorder=4)
    handles.append(Line2D([], [], color='#202020', lw=0.6, ls=(0, (3, 2))))
    labels.append('Random expectation')
    ax.legend(handles, labels, frameon=False, fontsize=5, loc='upper left', bbox_to_anchor=(1.01, 1.02),
              handlelength=1.1, handleheight=0.8, handletextpad=0.4, labelspacing=0.22, borderaxespad=0,
              title=f'Active TE insertions (n = {n})', title_fontsize=5.5, alignment='left')

    ticks = [-nb, -nb // 2, 0, nb // 2, nb]
    ax.set_xticks(ticks, [f'−{a.window_kb} kb', f'−{a.window_kb // 2} kb', 'Gene',
                          f'+{a.window_kb // 2} kb', f'+{a.window_kb} kb'])
    ax.set_xlabel(f'Position relative to nearest gene ({a.bin_kb} kb bins)', labelpad=1.5)
    ax.set_ylim(0, max(obs_counts.max(), mean.max()) * 1.08)
    ax.set_ylabel('Insertions per bin', labelpad=1.5)
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(axis='both', labelsize=5.5, pad=1.5)
    ax.set_axisbelow(True); ax.grid(axis='y', lw=0.5, color='#ebebeb', zorder=0)
    ax.set_xlim(-nb - 0.8, nb + 0.8)
    nout = int((obs.bin < 0).sum())
    fig.text(0.0, -0.01, f'* empirical two-sided p < 0.05 vs random placement (per bin, uncorrected); '
             f'{nout} insertions\n>{a.window_kb} kb from any gene not shown; upstream = 5′ of TSS (strand-aware)', fontsize=4.8, color='#444',
             transform=fig.transFigure, va='top')
    out = a.out_prefix + ('' if a.color_by == 'position' else '_by_family')
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(root / f'{out}.{ext}', dpi=600 if ext == 'png' else None,
                    bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input-dir', default=str(HERE))
    ap.add_argument('--gene-gff', default=str(HERE / 'J702.liftoff.gff3'))
    ap.add_argument('--window-kb', type=int, default=100)
    ap.add_argument('--bin-kb', type=int, default=5)
    ap.add_argument('--permutations', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=20261119)
    ap.add_argument('--out-prefix', default='j702_active_TE_gene_distance')
    ap.add_argument('--te-results-dir', default=str(HERE.parent),
                    help='directory holding <line>_TE_results/combined_matches.csv (TE family)')
    ap.add_argument('--color-by', choices=['family', 'position'], default='family',
                    help='family: stacked bars by TE family group; position: original up/gene/down colours')
    ap.add_argument('--plot-only', action='store_true',
                    help='redraw from <out-prefix>.bins.tsv / .insertions.tsv without re-permuting')
    a = ap.parse_args()
    root = Path(a.input_dir); rng = np.random.default_rng(a.seed)
    bin_bp = a.bin_kb * 1000; nb = a.window_kb // a.bin_kb; nbins = 2 * nb + 1

    if a.plot_only:
        tab = pd.read_csv(root / f'{a.out_prefix}.bins.tsv', sep='\t')
        obs = pd.read_csv(root / f'{a.out_prefix}.insertions.tsv', sep='\t')
        add_family(obs, a.te_results_dir)          # always refresh family columns / group names
        obs.to_csv(root / f'{a.out_prefix}.insertions.tsv', sep='\t', index=False)
        assert len(tab) == nbins, 'bins.tsv does not match --window-kb/--bin-kb'
        plot(a, root, obs, tab, nb, nbins)
        return

    genes = load_genes(a.gene_gff)
    events = perm.load_events(root)['Active TEs']
    nongap, gaps = {}, {}
    for c in LENS:
        nongap[c], gaps[c] = perm.non_gap_intervals(c)

    rows = []
    for sample, c, s, e, vid in events:
        if any(s < y and x < e for x, y in gaps[c]):
            continue
        rows.append(dict(MA_line=sample, chrom=c, pos0=s, TE_insertion_ID=vid))
    obs = pd.DataFrame(rows)
    obs['signed_distance_bp'] = 0
    for c, g in obs.groupby('chrom'):
        obs.loc[g.index, 'signed_distance_bp'] = signed_distance(genes[c], g.pos0.to_numpy())
    obs['bin'] = to_bin(obs.signed_distance_bp.to_numpy(), bin_bp, nb)
    obs['class'] = np.select([obs.signed_distance_bp == 0, obs.bin < 0, obs.signed_distance_bp < 0],
                             ['genic', f'>{a.window_kb}kb', 'upstream'], 'downstream')
    add_family(obs, a.te_results_dir)
    obs_counts = np.bincount(obs.bin[obs.bin >= 0], minlength=nbins)
    n = len(obs)

    # null: uniform non-gap positions, same chromosome counts
    null = np.zeros((a.permutations, nbins), dtype=np.int32)
    null_out = np.zeros(a.permutations, dtype=np.int32)
    for c, k in obs.chrom.value_counts().items():
        iv = np.array(nongap[c], dtype=np.int64)
        lens = iv[:, 1] - iv[:, 0]; cum = np.r_[0, np.cumsum(lens)]
        chunk = max(1, 2_000_000 // k)
        for r0 in range(0, a.permutations, chunk):
            r1 = min(a.permutations, r0 + chunk)
            u = rng.integers(0, cum[-1], size=(r1 - r0) * k)
            j = np.searchsorted(cum, u, side='right') - 1
            pos = iv[j, 0] + (u - cum[j])
            b = to_bin(signed_distance(genes[c], pos), bin_bp, nb).reshape(r1 - r0, k)
            rep = np.repeat(np.arange(r1 - r0), k)
            ok = b.ravel() >= 0
            np.add.at(null, (r0 + rep[ok], b.ravel()[ok]), 1)
            null_out[r0:r1] += (b < 0).sum(1)
    mean = null.mean(0); lo = np.quantile(null, .025, axis=0); hi = np.quantile(null, .975, axis=0)
    p_hi = (1 + (null >= obs_counts).sum(0)) / (a.permutations + 1)
    p_lo = (1 + (null <= obs_counts).sum(0)) / (a.permutations + 1)

    # labels
    def label(i):
        if i == nb:
            return 'gene'
        if i < nb:
            return f'up_{(nb - i) * a.bin_kb}-{(nb - i - 1) * a.bin_kb}kb'
        return f'down_{(i - nb - 1) * a.bin_kb}-{(i - nb) * a.bin_kb}kb'
    tab = pd.DataFrame(dict(bin=[label(i) for i in range(nbins)], observed=obs_counts,
                            null_mean=mean, null_95lo=lo, null_95hi=hi,
                            fold=obs_counts / mean, p_enrichment=p_hi, p_depletion=p_lo,
                            p_two_sided=np.minimum(1, 2 * np.minimum(p_hi, p_lo))))
    tab.to_csv(root / f'{a.out_prefix}.bins.tsv', sep='\t', index=False)
    obs.to_csv(root / f'{a.out_prefix}.insertions.tsv', sep='\t', index=False)

    # summary groups
    def grp(sel):
        o = obs_counts[sel].sum(); x = null[:, sel].sum(1)
        return o, x.mean(), np.quantile(x, .025), np.quantile(x, .975), \
            min(1, 2 * min((1 + (x >= o).sum()), (1 + (x <= o).sum())) / (a.permutations + 1))
    sels = {'Genic': [nb], 'Upstream 0-5kb': [nb - 1], 'Downstream 0-5kb': [nb + 1],
            f'Upstream 0-{a.window_kb}kb': list(range(nb)),
            f'Downstream 0-{a.window_kb}kb': list(range(nb + 1, nbins))}
    summ = pd.DataFrame([dict(group=k, observed=v[0], null_mean=v[1], null_95lo=v[2], null_95hi=v[3],
                              fold=v[0] / v[1], p_two_sided=v[4]) for k, v in
                         ((k, grp(s)) for k, s in sels.items())])
    summ.loc[len(summ)] = dict(group=f'>{a.window_kb}kb from any gene', observed=int((obs.bin < 0).sum()),
                               null_mean=null_out.mean(), null_95lo=np.quantile(null_out, .025),
                               null_95hi=np.quantile(null_out, .975),
                               fold=(obs.bin < 0).sum() / null_out.mean(), p_two_sided=np.nan)
    summ.to_csv(root / f'{a.out_prefix}.summary.tsv', sep='\t', index=False)

    plot(a, root, obs, tab, nb, nbins)
    pd.set_option('display.width', 200)
    print(summ.to_string(index=False))
    print(tab[tab.observed > 0].to_string(index=False))


if __name__ == '__main__':
    main()
