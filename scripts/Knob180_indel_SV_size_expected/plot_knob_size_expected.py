#!/usr/bin/env python3
"""knob180 indel / validated-SV size distribution with a Monte Carlo random expectation.

Observed (same variant sets and rule as plot_knob_cen_size_exact.py --layout knob):
  indels : DeepVariant private indels 1-50 bp (no N); SVs : validated SyRI SVs > 50 bp (no N)
  a call counts as knob180 if its span overlaps a raw J702 EDTA 'Name=knob180' annotation
  (insertion: its site; deletion: the deleted bases).
Random expectation (Monte Carlo, --shuffles placements, seed --seed):
  every call (each line separately, size and type kept) is moved to a uniformly random
  position on ITS OWN J702 chromosome (default; --genome-wide = anywhere on chr1-10) outside that line's AGP gaps and SyRI 500 kb bad bins
  (excluded_gaps_badbins.bed of the 09 run); the moved span must stay inside one allowed
  interval. Random calls are scored with the same knob180 overlap rule.
  Per size bin: expected = mean, 95% interval = 2.5-97.5th percentiles,
  two-sided empirical p = min(1, 2*min(P(null>=obs), P(null<=obs))) with (1+#)/(N+1).
"""
import argparse
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_j702_variant_ideogram import CHROMS, read_vcf, validated_sv_keys

BLUE, ORANGE = "#0072B2", "#D55E00"
LINES = {"B73D1": "B73D1", "B73D2": "B73D2", "B73D4": "B73D4", "B73D7c": "B73D7c", "B73D7c1": "B73D7c",
         "B73D10": "B73D10"}
EDGES = [1, 2, 11, 51, 501, 1001, 2001, 4001, 10**9]          # half-open size bins
LABELS = ["1", "2–10", "11–50", "51–500", "0.5–1k", "1–2k", "2–4k", ">4k"]
NIND = 3                                                        # first 3 bins are indels
# fine bins matching the exact-size figure (plot_knob_cen_size_exact.py --layout knob):
# one bin per bp for 1-50, doubling bins above 50
FINE = list(range(1, 51)) + [51, 101, 201, 401, 801, 1601, 3201, 6401, 10**9]
# equal-slot bins (plot_knob_cen_size_exact.py --equal-slots): coarser indel bins + the same SV doubling bins
EQ = [1, 2, 3, 6, 11, 21, 51, 101, 201, 401, 801, 1601, 3201, 6401, 10**9]


def merge(iv):
    iv = sorted(iv); m = []
    for s, e in iv:
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--syri", default="syri.after_tri_1_50.vcf.gz")
    ap.add_argument("--indels", default="private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz")
    ap.add_argument("--ins-val", default="insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--del-val", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--depth-ratio", type=float, default=0.70)
    ap.add_argument("--knob-gff", default="J702_flip.fa.mod.EDTA.TEanno.gff3")
    ap.add_argument("--run-dir", default="permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic")
    ap.add_argument("--shuffles", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261130)
    ap.add_argument("--out", default="knob180_indel_SV_sizes_expected_samechrom")
    ap.add_argument("--genome-wide", action="store_true",
                    help="place calls anywhere on chr1-10 (old behaviour); default = own chromosome only")
    a = ap.parse_args()

    clen = {}
    for l in open(os.path.join(a.run_dir, "genome.txt")):
        c, n = l.split()[:2]
        if c in CHROMS:
            clen[c] = int(n)
    off, o = {}, 0
    for c in CHROMS:
        off[c] = o; o += clen[c]

    kd = defaultdict(list)
    for l in open(a.knob_gff):
        f = l.split("\t")
        if len(f) > 8 and f[0] in off and "Name=knob180;" in f[8]:
            kd[f[0]].append((int(f[3]) - 1, int(f[4])))
    K = np.array([(off[c] + s, off[c] + e) for c in CHROMS for s, e in merge(kd[c])])
    ks, ke = K[:, 0], K[:, 1]
    print(f"knob180: {len(K)} merged intervals, {int((ke - ks).sum()):,} bp "
          f"({(ke - ks).sum() / o:.3%} of chr1-10)")

    def in_knob(s, e):                                   # global half-open spans
        j = np.searchsorted(ks, e) - 1
        return (j >= 0) & (ke[np.maximum(j, 0)] > s)

    # allowed intervals per line (global coordinates)
    allowed = {}
    for ln in sorted(set(LINES.values())):
        ex = defaultdict(list)
        for l in open(os.path.join(a.run_dir, ln, "excluded_gaps_badbins.bed")):
            c, s, e = l.split()[:3]
            if c in off:
                ex[c].append((int(s), int(e)))
        iv = []
        for c in CHROMS:
            p = 0
            for s, e in merge(ex[c]):
                if s > p:
                    iv.append((off[c] + p, off[c] + s))
                p = max(p, e)
            if p < clen[c]:
                iv.append((off[c] + p, off[c] + clen[c]))
        allowed[ln] = np.array(iv)

    # calls: (line, span_len, size, observed in knob)
    calls = defaultdict(list)          # (line, chrom or 'all') -> list of (span_len, size)
    obs = np.zeros(len(LABELS), int)
    obs_f = np.zeros(len(FINE) - 1, int)
    obs_q = np.zeros(len(EQ) - 1, int)

    def add(c, p, r, al, ln):
        n = len(al) - len(r)
        s, e = (p - 1, p) if n > 0 else (p, p + len(r) - 1)
        calls[(ln, "all" if a.genome_wide else c)].append((e - s, abs(n)))
        if in_knob(np.array([off[c] + s]), np.array([off[c] + e]))[0]:
            obs[np.searchsorted(EDGES, abs(n), side="right") - 1] += 1
            obs_f[np.searchsorted(FINE, abs(n), side="right") - 1] += 1
            obs_q[np.searchsorted(EQ, abs(n), side="right") - 1] += 1

    _, ind = read_vcf(a.indels)
    for c, p, vid, r, al, smp in ind:
        if c not in off or "N" in (r + al).upper():
            continue
        n = len(al) - len(r)
        if n == 0 or abs(n) > 50:
            continue
        for sm in smp:
            add(c, p, r, al, LINES[sm])
    val = validated_sv_keys(a.ins_val, a.del_val, a.depth_ratio)
    _, sy = read_vcf(a.syri)
    for c, p, vid, r, al, smp in sy:
        if c not in off or al.startswith("<") or "N" in (r + al).upper() or abs(len(al) - len(r)) <= 50:
            continue
        for sm in smp:
            if (c, p, vid, sm) in val:
                add(c, p, r, al, LINES[sm])
    print("observed knob180 per bin:", dict(zip(LABELS, obs)), "indels", obs[:NIND].sum(), "SVs", obs[NIND:].sum())
    ntot = {k: sum(1 for ln in calls for sp, sz in calls[ln] if (sz <= 50) == (k == "indel")) for k in ("indel", "sv")}
    print("all calls:", ntot)

    # Monte Carlo
    rng = np.random.default_rng(a.seed)
    null = np.zeros((a.shuffles, len(LABELS)), int)
    null_f = np.zeros((a.shuffles, len(FINE) - 1), int)
    null_q = np.zeros((a.shuffles, len(EQ) - 1), int)
    for (ln, ch), rows in calls.items():
        sp = np.array([x[0] for x in rows]); sz = np.array([x[1] for x in rows])
        b = np.searchsorted(EDGES, sz, side="right") - 1
        bf = np.searchsorted(FINE, sz, side="right") - 1
        bq = np.searchsorted(EQ, sz, side="right") - 1
        A = allowed[ln]
        if ch != "all":                  # keep only this chromosome's allowed intervals
            A = A[(A[:, 0] >= off[ch]) & (A[:, 1] <= off[ch] + clen[ch])]
        L = A[:, 1] - A[:, 0]; cum = np.concatenate([[0], np.cumsum(L)])
        for i in range(a.shuffles):
            s = np.empty(len(sp), np.int64); todo = np.arange(len(sp))
            while len(todo):
                u = rng.integers(0, cum[-1], len(todo))
                j = np.searchsorted(cum, u, side="right") - 1
                st = A[j, 0] + (u - cum[j])
                ok = st + sp[todo] <= A[j, 1]
                s[todo[ok]] = st[ok]; todo = todo[~ok]
            hit = in_knob(s, s + sp)
            null[i] += np.bincount(b[hit], minlength=len(LABELS))
            null_f[i] += np.bincount(bf[hit], minlength=len(FINE) - 1)
            null_q[i] += np.bincount(bq[hit], minlength=len(EQ) - 1)

    def stats(o_, nl):
        pe = (1 + (nl >= o_).sum()) / (len(nl) + 1); pd = (1 + (nl <= o_).sum()) / (len(nl) + 1)
        return nl.mean(), np.percentile(nl, 2.5), np.percentile(nl, 97.5), min(1.0, 2 * min(pe, pd))

    rowsout = []
    for k, lab in enumerate(LABELS):
        m, lo, hi, p = stats(obs[k], null[:, k])
        rowsout.append(("indel" if k < NIND else "SV", lab, obs[k], m, lo, hi, obs[k] / m if m else np.nan, p))
    for cls, sl in (("indel", slice(0, NIND)), ("SV", slice(NIND, None))):
        m, lo, hi, p = stats(obs[sl].sum(), null[:, sl].sum(1))
        rowsout.append((cls, "all", obs[sl].sum(), m, lo, hi, obs[sl].sum() / m, p))
    with open(f"{a.out}.tsv", "w") as fh:
        fh.write("class\tsize_bin_bp\tobserved\texpected_mean\texp_2.5pct\texp_97.5pct\tfold\tp_two_sided\n")
        for r in rowsout:
            fh.write("\t".join([r[0], r[1], str(r[2])] + [f"{x:.3f}" for x in r[3:7]] + [f"{r[7]:.4g}"]) + "\n")
            print("\t".join([r[0], r[1], str(r[2])] + [f"{x:.2f}" for x in r[3:7]] + [f"{r[7]:.4g}"]))

    with open(f"{a.out}.fine.tsv", "w") as fh:
        fh.write("size_lo_bp\tsize_hi_bp\tobserved\texpected_mean\texp_2.5pct\texp_97.5pct\tp_two_sided\n")
        for k in range(len(FINE) - 1):
            m, lo, hi, p = stats(obs_f[k], null_f[:, k])
            fh.write(f"{FINE[k]}\t{FINE[k + 1] - 1}\t{obs_f[k]}\t{m:.4f}\t{lo:g}\t{hi:g}\t{p:.4g}\n")

    with open(f"{a.out}.eqbins.tsv", "w") as fh:
        fh.write("size_lo_bp\tsize_hi_bp\tobserved\texpected_mean\texp_2.5pct\texp_97.5pct\tp_two_sided\n")
        for k in range(len(EQ) - 1):
            m, lo, hi, p = stats(obs_q[k], null_q[:, k])
            fh.write(f"{EQ[k]}\t{EQ[k + 1] - 1}\t{obs_q[k]}\t{m:.4f}\t{lo:g}\t{hi:g}\t{p:.4g}\n")

    # ---- figure ----
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.major.size": 2, "ytick.major.size": 2, "pdf.fonttype": 42, "svg.fonttype": "none"})
    x = np.array([k + (0.6 if k >= NIND else 0) for k in range(len(LABELS))])
    fig, ax = plt.subplots(figsize=(2.8, 1.6))
    cols = [BLUE] * NIND + [ORANGE] * (len(LABELS) - NIND)
    ax.bar(x, np.where(obs > 0, obs, np.nan), width=0.7, color=cols, ec="none", zorder=2)
    E = np.array([r[3:6] for r in rowsout[:len(LABELS)]])
    floor = 0.03
    ax.vlines(x, np.maximum(E[:, 1], floor), np.maximum(E[:, 2], floor), color="#222", lw=0.7, zorder=3)
    ax.scatter(x, np.maximum(E[:, 0], floor), marker="D", s=7, color="white", ec="#222", lw=0.6, zorder=4)
    ax.set_yscale("log")
    top = max(obs.max(), E[:, 2].max()) * 6
    ax.set_ylim(floor, top)
    ax.yaxis.set_major_locator(mt.FixedLocator([0.1, 1, 10, 100, 1000]))
    ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda y, _: f"{y:g}"))
    ax.yaxis.set_minor_formatter(mt.NullFormatter())
    for k in range(len(LABELS)):
        p = rowsout[k][7]
        if p < 0.05:
            ytxt = max(obs[k], E[k, 2], floor) * 1.15
            ax.text(x[k], ytxt, "***" if p < 0.001 else "**" if p < 0.01 else "*", ha="center", va="bottom",
                    fontsize=6, zorder=5)
    ax.axvline((x[NIND - 1] + x[NIND]) / 2, color="#999", lw=0.5, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(LABELS, fontsize=5, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_xlim(x[0] - 0.6, x[-1] + 0.6)
    ax.grid(axis="y", color="#ebebeb", lw=0.5, zorder=0); ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="both", labelsize=5.5, length=2, pad=1.5)
    ax.set_xlabel("Size (bp)", fontsize=6, labelpad=1)
    ax.set_ylabel("Calls (log)", fontsize=6, labelpad=1.5)
    ax.set_title("knob180", loc="left", fontsize=6, fontweight="bold", pad=1.5)
    ind_all, sv_all = rowsout[-2], rowsout[-1]
    ax.legend(handles=[Patch(color=BLUE, label=f"Indels (obs {ind_all[2]}, exp {ind_all[3]:.0f})"),
                       Patch(color=ORANGE, label=f"Validated SVs (obs {sv_all[2]}, exp {sv_all[3]:.1f})"),
                       Line2D([], [], color="#222", lw=0.7, marker="D", ms=2.6, mfc="white", mew=0.6,
                              label=f"Random (mean, 95% int.)")],
              frameon=False, fontsize=4.8, loc="upper right", bbox_to_anchor=(1.0, 1.02), handlelength=1.0,
              handletextpad=0.4, borderaxespad=0.1, labelspacing=0.25)
    fig.subplots_adjust(left=0.14, right=0.99, top=0.93, bottom=0.25)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=600 if ext == "png" else None)


if __name__ == "__main__":
    main()
