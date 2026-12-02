#!/usr/bin/env python3
"""Indel and SV sizes in knob180 and tentative centromeres (five MA lines), exact sizes.

Style of slide 16 in knob180_centromere.pdf: two stacked panels (knob180, tentative
centromeres); in each, DeepVariant private indels (1-50 bp) and validated SyRI SVs (>50 bp)
are drawn on the SAME axes; one bar per exact size; x linear to 50 bp, log above;
y = calls at each exact size (log scale here).

Variants (final filtered sets):
  indels : private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz (DeepVariant), 1-50 bp
  SVs    : syri.after_tri_1_50.vcf.gz, >50 bp, validated (depth ratio >= 0.70 + all
           junction / spanning checks PASS; same rule as plot_indel_sv_size_distribution.py)
  variants with N in REF/ALT excluded.
Regions (J702 coordinates):
  knob180    : raw EDTA 'Name=knob180' annotations (J702_flip.fa.mod.EDTA.TEanno.gff3);
               a variant counts if its span overlaps one (insertion: its site;
               deletion: the deleted bases)
  centromere : tentative centromere spans (centromere.bed of the 09 run); a variant counts if
               its midpoint lies inside
"""
import argparse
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
LIN = 50


def merged(iv):
    iv = sorted(iv); m = []
    for s, e in iv:
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    return np.array([x[0] for x in m]), np.array([x[1] for x in m])


def overlaps(arr, s, e):
    a, b = arr
    j = np.searchsorted(a, e) - 1
    return j >= 0 and b[j] > s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--syri", default="syri.after_tri_1_50.vcf.gz")
    ap.add_argument("--indels", default="private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz")
    ap.add_argument("--ins-val", default="insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--del-val", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--depth-ratio", type=float, default=0.70)
    ap.add_argument("--knob-gff", default="J702_flip.fa.mod.EDTA.TEanno.gff3")
    ap.add_argument("--centromere-bed", default="permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic/centromere.bed")
    ap.add_argument("--layout", choices=["stacked", "knob"], default="stacked",
                    help="stacked = knob180 above centromeres; knob = knob180 panel only (3.5 x 1.8 in)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--expected", default=None,
                    help="knob layout only: <out>.fine.tsv from plot_knob_size_expected.py; adds the random "
                         "expectation as a dashed step line (per bp for 1-50, per doubling bin above 50)")
    ap.add_argument("--units-table", default=None,
                    help="knob layout only: j702_knob180_SV_breakpoints_ownanno_TABLE.tsv (script 10); adds a "
                         "bottom panel = number of SVs per knob180 repeat-unit equivalent (column 'Units')")
    ap.add_argument("--bin-svs", action="store_true",
                    help="knob layout + --expected: draw observed SVs (>50 bp) as one bar per doubling bin "
                         "(51-100, 101-200 ...), the same bins as the expected line")
    ap.add_argument("--equal-slots", default=None,
                    help="knob layout + --units-table: <out>.eqbins.tsv from plot_knob_size_expected.py; top panel "
                         "drawn as equal-width slots (indels 1, 2, 3-5, 6-10, 11-20, 21-50 bp; SVs in doubling bins) "
                         "with the same bar width as the bottom panel; observed, expected and p from that table")
    a = ap.parse_args()

    kd = defaultdict(list)
    for l in open(a.knob_gff):
        f = l.split("\t")
        if len(f) > 8 and "Name=knob180;" in f[8]:
            kd[f[0]].append((int(f[3]) - 1, int(f[4])))
    knob = {c: merged(v) for c, v in kd.items()}
    cd = defaultdict(list)
    for l in open(a.centromere_bed):
        c, s, e = l.split()[:3]; cd[c].append((int(s), int(e)))
    cen = {c: merged(v) for c, v in cd.items()}

    def span(p, r, al):            # VCF POS (anchor base) -> 0-based span, midpoint
        n = len(al) - len(r)
        if n > 0:
            return n, (p - 1, p), p - 1
        return n, (p, p + len(r) - 1), p + (len(r) - 1) // 2

    def regions(c, s, e, mid):
        out = []
        if c in knob and overlaps(knob[c], s, e):
            out.append("knob180")
        if c in cen and overlaps(cen[c], mid, mid + 1):
            out.append("Tentative centromeres")
        return out

    R = ("knob180", "Tentative centromeres")
    sizes = {r: {"indel": [], "sv": []} for r in R}
    rows = []
    _, ind = read_vcf(a.indels)
    for c, p, vid, r, al, smp in ind:
        if c not in CHROMS or "N" in (r + al).upper():
            continue
        n, (s, e), mid = span(p, r, al)
        if n == 0 or abs(n) > LIN:
            continue
        for g in regions(c, s, e, mid):
            for sm in smp:
                sizes[g]["indel"].append(abs(n)); rows.append((g, "indel", sm, c, p, vid, "INS" if n > 0 else "DEL", abs(n)))
    val = validated_sv_keys(a.ins_val, a.del_val, a.depth_ratio)
    _, sy = read_vcf(a.syri)
    for c, p, vid, r, al, smp in sy:
        if c not in CHROMS or al.startswith("<") or "N" in (r + al).upper():
            continue
        n, (s, e), mid = span(p, r, al)
        if abs(n) <= LIN:
            continue
        for sm in smp:
            if (c, p, vid, sm) not in val:
                continue
            for g in regions(c, s, e, mid):
                sizes[g]["sv"].append(abs(n)); rows.append((g, "SV", sm, c, p, vid, "INS" if n > 0 else "DEL", abs(n)))
    if a.out is None:
        a.out = "knob180_indel_SV_sizes" if a.layout == "knob" else "knob180_centromere_indel_SV_sizes"
        if a.expected:
            a.out += "_with_expected"
    with open(f"{a.out}.variants.tsv", "w") as fh:
        fh.write("region\tclass\tMA_line\tchrom\tpos\tid\ttype\tsize_bp\n")
        for x in sorted(rows):
            if a.layout == "knob" and x[0] != "knob180":
                continue
            fh.write("\t".join(map(str, x)) + "\n")
    for g in R:
        print(g, {k: len(v) for k, v in sizes[g].items()})

    # x transform: linear 1-50, log10 above (log part twice as wide as the linear part)
    xmax = 6_400 if a.layout == "knob" else 12_800
    K = 2 * LIN / np.log10(xmax / LIN)
    X = lambda v: np.where(np.asarray(v) <= LIN, np.asarray(v, float), LIN + K * np.log10(np.maximum(v, LIN) / LIN))

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "svg.fonttype": "none"})
    if a.layout == "knob":
        R = ("knob180",)
        if a.units_table:
            fig, (ax0, axu) = plt.subplots(2, 1, figsize=(2.6, 3.3),
                                           gridspec_kw={"height_ratios": [1.35, 1], "hspace": 0.45 if a.equal_slots else 0.42})
        else:
            fig, ax0 = plt.subplots(1, 1, figsize=(2.6, 1.85 if a.expected else 1.45))
        axes = [ax0]
    else:
        fig, axes = plt.subplots(2, 1, figsize=(3.5, 3.0), sharex=True, gridspec_kw={"hspace": 0.38})
    sv_bin_max = 0
    ymax = max(np.bincount(v).max() for g in R for v in sizes[g].values() if len(v))
    for ax, g in zip([] if a.equal_slots else axes, R):
        for k, col, w in (("indel", BLUE, 1.0), ("sv", ORANGE, 0.9)):
            v = np.array(sizes[g][k], int)
            if not len(v):
                continue
            if k == "sv" and a.bin_svs and a.expected and g == "knob180":
                ed = [51, 101, 201, 401, 801, 1601, 3201, 6401]          # same bins as the expectation
                cnt = np.array([((v >= lo) & (v < hi)).sum() for lo, hi in zip(ed[:-1], ed[1:])])
                l_ = X(np.array(ed[:-1]) - 1); r_ = X(np.array(ed[1:]) - 1)
                if a.units_table:
                    # same physical bar width as the bottom (repeat-unit) panel: bottom x span = umax + 0.9 units,
                    # bar = 0.8 units; top x span = X(xmax) + 3; bar centred in its log bin
                    import csv as _csv
                    um = max(int(round(float(r["Units"]))) for r in _csv.DictReader(open(a.units_table), delimiter="\t"))
                    wb = 0.8 * (float(X(xmax)) + 3) / (um + 0.9)
                    ax.bar((l_ + r_) / 2, np.where(cnt > 0, cnt, np.nan), width=wb, color=col, ec="none", zorder=2)
                else:
                    gap = 0.12 * (r_ - l_)
                    ax.bar((l_ + gap), np.where(cnt > 0, cnt, np.nan), width=(r_ - l_) - 2 * gap, align="edge",
                           color=col, ec="none", zorder=2)
                sv_bin_max = cnt.max()
                continue
            u, cnt = np.unique(v, return_counts=True)
            ax.bar(X(u), cnt, width=w, color=col, ec="none", zorder=2)
        ax.set_yscale("log")
        ax.set_ylim(0.5, ymax * 1.8)          # bottom 0.5 so count-1 bars are clearly visible on the log axis
        ax.yaxis.set_major_locator(mt.FixedLocator([1, 2, 5, 10, 20] if a.layout == "knob" else [1, 5, 20]))
        if a.expected and g == "knob180":
            # random expectation: one step per bp for 1-50, one flat segment per doubling bin above 50
            floor = 0.1
            xs, ys, ann = [], [], []
            for l in list(open(a.expected))[1:]:
                f_ = l.rstrip("\n").split("\t")
                lo_, hi_, o_, m, pv = int(f_[0]), int(f_[1]), int(f_[2]), float(f_[3]), float(f_[6])
                if lo_ > xmax:
                    continue
                if hi_ <= LIN:
                    x0, x1 = float(X(lo_)) - 0.5, float(X(hi_)) + 0.5
                    top_ = max(o_, m)
                else:
                    x0, x1 = float(X(lo_ - 1)), float(X(min(hi_ + 1, xmax)))
                    sv = np.array(sizes[g]["sv"], int); sv = sv[(sv >= lo_) & (sv <= hi_)]
                    top_ = max([m] + ([len(sv)] if a.bin_svs else list(np.unique(sv, return_counts=True)[1])))
                xs += [x0, x1]; ys += [max(m, floor), max(m, floor)]
                if o_ and pv < 0.05:                 # same rule as the gene-distance figure
                    ann.append(((x0 + x1) / 2, max(top_, floor)))
            ax.plot(xs, ys, color="#202020", lw=0.4, ls=(0, (3, 2)), zorder=3 if a.bin_svs else 1.5, drawstyle="default")
            ymax_e = max(ymax, max(ys), sv_bin_max if a.bin_svs else 0)
            ax.set_ylim(floor, ymax_e * 3.0)
            for xa, ya in ann:
                ax.text(xa, ya * 1.08, "*", ha="center", va="bottom", fontsize=7, zorder=4)
            fig.text(0.01, 0.005, ("* (top) " if a.units_table else "* ") +
                     "empirical two-sided p < 0.05 vs random placement (per bin, uncorrected)",
                     fontsize=4.3, color="#444", va="bottom")
            ax.yaxis.set_major_locator(mt.FixedLocator([1, 2, 5, 10, 20, 50, 100]))
            ax.yaxis.set_minor_locator(mt.NullLocator())
        ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda y, _: f"{y:g}"))
        ax.yaxis.set_minor_formatter(mt.NullFormatter())
        ax.axvline(LIN, color="#222", lw=0.35 if a.expected else 0.7, zorder=1)
        ax.grid(axis="y", color="#ebebeb", lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        if a.layout != "knob":
            ax.set_title(g, loc="left", fontsize=7, fontweight="bold", pad=2)
        lab = (("Indels", "Validated SVs") if a.layout == "knob" else ("DeepVariant indels", "Validated SyRI SVs"))
        hd = [Patch(color=BLUE, label=f"{lab[0]} (n = {len(sizes[g]['indel'])})"),
              Patch(color=ORANGE, label=f"{lab[1]} (n = {len(sizes[g]['sv'])})")]
        if a.expected and g == "knob180":
            hd.append(Line2D([], [], color="#202020", lw=0.4, ls=(0, (3, 2)),
                             label="Random exp. (mean of 10,000)"))
        ax.legend(handles=hd,
                  frameon=False, fontsize=5.5, loc="upper right", handlelength=0.8, handletextpad=0.4,
                  borderaxespad=0.1, labelspacing=0.25)
        ax.tick_params(axis="y", labelsize=6)
    lin_t = [1, 10, 25, 50]
    if a.layout == "knob":
        lin_t = [1, 25, 50]
    log_t = [200, 800, 3200] if a.layout == "knob" else [200, 800, 3200, 12800]
    if a.layout == "knob" and a.bin_svs:
        log_t = [100, 200, 400, 800, 1600, 3200, 6400]           # bin edges (bars sit between them)
    xaxes = [] if a.equal_slots else axes[-1:]
    for ax in xaxes:
        ax.set_xticks(list(X(lin_t)) + list(X(log_t)))
        if a.layout == "knob":
            ax.set_xticklabels([str(t) for t in lin_t] + [f"{t / 1000:g}k" if t >= 1000 else str(t) for t in log_t],
                               fontsize=5.5)
        else:
            ax.set_xticklabels([str(t) for t in lin_t] + [f"{t:,}" for t in log_t], fontsize=6, rotation=45, ha="right",
                               rotation_mode="anchor")
        ax.set_xlim(-1, X(xmax) + 2)
    if a.layout == "knob" and a.equal_slots:
        import csv as _csv
        ax = axes[0]
        rows_u = list(_csv.DictReader(open(a.units_table), delimiter="\t"))
        umax_ = max(int(round(float(r["Units"]))) for r in rows_u)
        eq = [l.rstrip("\n").split("\t") for l in list(open(a.equal_slots))[1:]]
        lo_ = np.array([int(r[0]) for r in eq]); hi_ = np.array([int(r[1]) for r in eq])
        ob = np.array([int(r[2]) for r in eq]); ex = np.array([float(r[3]) for r in eq])
        pv = np.array([float(r[6]) for r in eq])
        nind = int((hi_ <= LIN).sum())
        xs_ = np.arange(len(eq), dtype=float)            # contiguous slots; bin k spans k-0.5 .. k+0.5
        span_top = xs_[-1] + 1.2 - (xs_[0] - 0.7)
        w_ = 0.8 * span_top / (umax_ + 1.2 - 0.3)        # same physical bar width as the bottom panel
        cols_ = [BLUE] * nind + [ORANGE] * (len(eq) - nind)
        ax.bar(xs_, np.where(ob > 0, ob, np.nan), width=w_, color=cols_, ec="none", zorder=2)
        floor = 0.1
        ex_f = np.maximum(ex, floor)
        # dashed expected step: one flat segment per slot, drawn separately for indels and SVs
        for sl in (slice(0, nind), slice(nind, None)):
            xx = np.ravel([[x - 0.5, x + 0.5] for x in xs_[sl]]); yy = np.repeat(ex_f[sl], 2)
            ax.plot(xx, yy, color="#202020", lw=0.4, ls=(0, (3, 2)), zorder=3)
        for k in range(len(eq)):
            if ob[k] and pv[k] < 0.05:                  # same rule as the gene-distance figure
                ax.text(xs_[k], max(ob[k], ex_f[k]) * 1.08, "*", ha="center", va="bottom", fontsize=7, zorder=4)
        ax.axvline((xs_[nind - 1] + xs_[nind]) / 2, color="#222", lw=0.35, zorder=1)
        ax.set_yscale("log")
        ax.set_ylim(floor, max(ob.max(), ex.max()) * 3.0)
        ax.yaxis.set_major_locator(mt.FixedLocator([1, 2, 5, 10, 20, 50, 100]))
        ax.yaxis.set_minor_locator(mt.NullLocator())
        ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda y, _: f"{y:g}"))
        ax.yaxis.set_minor_formatter(mt.NullFormatter())

        def lab_(lo, hi):
            f = lambda v: f"{v / 1000:g}k" if v >= 1000 else str(v)
            if hi >= 10**8:
                return f">{f(lo - 1)}"
            if lo == hi:
                return str(lo)
            if hi >= 1000:                               # 801-1600 -> 0.8–1.6k
                return f"{(lo - 1) / 1000:g}–{hi / 1000:g}k"
            return f"{lo}–{hi}"
        # ticks at bin EDGES, horizontal: a bar holds sizes > left tick and <= right tick
        # (0|1|2|5|10|20|50|100|...|6.4k|  -> bars 1, 2, 3-5, 6-10, ..., 3.2-6.4k, >6.4k)
        fk = lambda v: f"{v / 1000:g}k" if v >= 1000 else str(v)
        edges = [0] + [int(h) for h in hi_[:-1]]
        # all edges get a tick; above 50 bp only every other edge is labelled (50, 200, 800, 3.2k) so the
        # labels do not touch; the bins in between are still doubling bins
        show = [e <= LIN or e in (200, 800, 3200) for e in edges]
        ax.set_xticks(np.r_[xs_ - 0.5])
        ax.set_xticklabels([fk(e) if sh else "" for e, sh in zip(edges, show)], fontsize=5)
        ax.tick_params(axis="x", length=2, pad=1.5)
        ax.set_xlim(xs_[0] - 0.7, xs_[0] - 0.7 + span_top)
        ax.grid(axis="y", color="#ebebeb", lw=0.5, zorder=0); ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("Size (bp)", fontsize=6, labelpad=1.5)
        ax.set_ylabel("Calls (log)", fontsize=6, labelpad=1.5)
        ax.tick_params(axis="both", labelsize=5.5, length=2, pad=1.5)
        ax.legend(handles=[Patch(color=BLUE, label=f"Indels (n = {len(sizes['knob180']['indel'])})"),
                           Patch(color=ORANGE, label=f"Validated SVs (n = {len(sizes['knob180']['sv'])})"),
                           Line2D([], [], color="#202020", lw=0.4, ls=(0, (3, 2)),
                                  label="Random exp. (mean of 10,000)")], ncol=2,
                  frameon=False, fontsize=5, loc="lower right", bbox_to_anchor=(1.0, 1.0), handlelength=1.4,
                  handletextpad=0.4, borderaxespad=0.1, labelspacing=0.25, columnspacing=0.8)
        fig.text(0.01, 0.005, "* (top) empirical two-sided p < 0.05 vs random placement (per bin, uncorrected)",
                 fontsize=4.3, color="#444", va="bottom")
    if a.layout == "knob":
        ax = axes[0]
        if not a.equal_slots:
            ax.set_xlabel("Size (bp)", fontsize=6, labelpad=1.5)
            ax.set_ylabel("Calls (log)", fontsize=6, labelpad=1.5)
            ax.tick_params(axis="both", labelsize=5.5, length=2, pad=1.5)
            if a.expected and not a.units_table:
                fig.text(0.01, 0.99, "knob180", fontsize=6, fontweight="bold", va="top", ha="left")
            elif not a.units_table:
                ax.text(0.01, 0.97, "knob180", transform=ax.transAxes, fontsize=6, fontweight="bold", va="top")
            if a.expected:
                leg = ax.get_legend()
                leg.remove()
                ax.legend(handles=leg.legend_handles, labels=[t.get_text() for t in leg.get_texts()], ncol=2,
                          frameon=False, fontsize=5, loc="lower right", bbox_to_anchor=(1.0, 1.0), handlelength=1.4,
                          handletextpad=0.4, borderaxespad=0.1, labelspacing=0.25, columnspacing=0.8)
            else:
                ax.get_legend().set_bbox_to_anchor((1.0, 1.02))
            for t in ax.get_legend().get_texts():
                t.set_fontsize(5)
        if a.units_table:
            # bottom panel: SVs per knob180 repeat-unit equivalent (length / local unit length, rounded)
            import csv as _csv
            rows_u = list(_csv.DictReader(open(a.units_table), delimiter="\t"))
            un = {t: np.array([int(round(float(r["Units"]))) for r in rows_u if r["Type"] == t]) for t in ("DEL", "INS")}
            umax = max(max(v) for v in un.values() if len(v))
            xu = np.arange(1, umax + 2)
            bot = np.zeros(len(xu))
            for t, col, lab in (("DEL", ORANGE, "Deletions"), ("INS", "#F5B78E", "Insertions")):
                cnt = np.array([(un[t] == k).sum() for k in xu])
                axu.bar(xu, cnt, bottom=bot, width=0.8, color=col, ec="none", zorder=2,
                        label=f"{lab} (n = {len(un[t])})")
                bot += cnt
            axu.set_xlim(0.3, umax + 1.2)
            axu.set_xticks([1, 5, 10, 15, 20] + ([25] if umax >= 25 else []))
            axu.yaxis.set_major_locator(mt.MaxNLocator(integer=True))
            axu.set_ylim(0, bot.max() * 1.25)
            axu.set_xlabel("knob180 repeat units (SV length / local unit length)", fontsize=6, labelpad=1.5)
            axu.set_ylabel("SVs", fontsize=6, labelpad=1.5)
            axu.tick_params(axis="both", labelsize=5.5, length=2, pad=1.5)
            axu.grid(axis="y", color="#ebebeb", lw=0.5, zorder=0); axu.set_axisbelow(True)
            axu.spines[["top", "right"]].set_visible(False)
            axu.legend(frameon=False, fontsize=5, loc="upper right", handlelength=1.0, handletextpad=0.4,
                       borderaxespad=0.1, labelspacing=0.25)
            axu.set_title(f"Validated SVs (n = {len(rows_u)})", loc="left", fontsize=6, fontweight="bold", pad=2)
            fig.subplots_adjust(left=0.13, right=0.99, top=0.885, bottom=0.11)
        else:
            fig.subplots_adjust(left=0.13, right=0.99, top=0.80 if a.expected else 0.97,
                                bottom=0.2 if a.expected else 0.22)
    else:
        axes[-1].set_xlabel("Size (bp; linear to 50, log above)", fontsize=6.5, labelpad=2)
        fig.supylabel("Calls per exact size", fontsize=6.5, x=0.01)
        fig.subplots_adjust(left=0.13, right=0.98, top=0.94, bottom=0.17)
    tight = dict(bbox_inches="tight", pad_inches=0.02) if a.units_table else {}
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=600 if ext == "png" else None, **tight)


if __name__ == "__main__":
    main()
