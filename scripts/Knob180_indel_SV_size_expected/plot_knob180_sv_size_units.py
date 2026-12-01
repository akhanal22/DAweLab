#!/usr/bin/env python3
"""Publication figure: validated knob180 SVs only.

(a) SV size (exact size, log x) with the random expectation per doubling size bin (dashed) and
    asterisks for bins with observed SVs and two-sided empirical p < 0.05.
(b) Number of SVs per knob180 repeat-unit equivalent (SV length / local unit length, rounded),
    deletions and insertions stacked.

Reads saved tables only (no re-shuffling):
  --variants   knob180_indel_SV_sizes_with_expected.variants.tsv  (plot_knob_cen_size_exact.py)
  --expected   knob180_indel_SV_sizes_expected.fine.tsv           (plot_knob_size_expected.py, 10,000 placements)
  --units      j702_knob180_SV_breakpoints_ownanno_TABLE.tsv      (permutation/10-knob180_sv_breakpoints.py)
"""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

DEL_C, INS_C, SV_C = "#D55E00", "#F5B78E", "#D55E00"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", default="knob/knob180_indel_SV_sizes_with_expected.variants.tsv")
    ap.add_argument("--expected", default="knob/knob180_indel_SV_sizes_expected.fine.tsv")
    ap.add_argument("--units", default="permutation/j702_knob180_SV_breakpoints_ownanno_TABLE.tsv")
    ap.add_argument("--xmax", type=int, default=6400)
    ap.add_argument("--out", default="knob/knob180_SV_size_units")
    a = ap.parse_args()

    sv = [r for r in csv.DictReader(open(a.variants), delimiter="\t") if r["class"] == "SV"]
    sizes = np.array([int(r["size_bp"]) for r in sv])
    exp = [r for r in csv.DictReader(open(a.expected), delimiter="\t") if int(r["size_lo_bp"]) > 50
           and int(r["size_lo_bp"]) <= a.xmax]
    units = list(csv.DictReader(open(a.units), delimiter="\t"))

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.minor.width": 0.4, "xtick.major.size": 2, "ytick.major.size": 2,
                         "xtick.minor.size": 1.2, "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, (ax, axu) = plt.subplots(2, 1, figsize=(2.6, 2.7), gridspec_kw={"height_ratios": [1, 1], "hspace": 0.5})

    # (a) size vs random expectation
    u, cnt = np.unique(sizes, return_counts=True)
    ax.bar(u, cnt, width=u * 0.028, color=SV_C, ec="none", zorder=2)
    xs, ys, stars = [], [], []
    for r in exp:
        lo, hi = int(r["size_lo_bp"]) - 1, min(int(r["size_hi_bp"]) + 1, a.xmax)
        m, o, p = float(r["expected_mean"]), int(r["observed"]), float(r["p_two_sided"])
        xs += [lo, hi]; ys += [m, m]
        if o and p < 0.05:
            inbin = cnt[(u >= lo) & (u < hi)]
            stars.append((np.sqrt(lo * hi), max([m] + list(inbin))))
    ax.plot(xs, ys, color="#202020", lw=0.5, ls=(0, (3, 2)), zorder=1.5)
    for x, y in stars:
        ax.text(x, y + 0.15, "*", ha="center", va="bottom", fontsize=7, zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(50, a.xmax)
    ax.xaxis.set_major_locator(mt.FixedLocator([50, 100, 200, 400, 800, 1600, 3200, 6400]))
    ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"))
    ax.xaxis.set_minor_locator(mt.NullLocator())
    ax.set_ylim(0, 6)
    ax.yaxis.set_major_locator(mt.MultipleLocator(1))
    ax.set_xlabel("SV size (bp)", labelpad=1.5)
    ax.set_ylabel("SVs", labelpad=1.5)
    ax.legend(handles=[Patch(color=SV_C, label=f"Validated SVs (n = {len(sizes)})"),
                       Line2D([], [], color="#202020", lw=0.5, ls=(0, (3, 2)), label="Random expectation"),
                       Patch(color="none", label="* p < 0.05")],
              frameon=False, fontsize=5, loc="upper right", handlelength=1.4, handletextpad=0.4,
              borderaxespad=0.0, labelspacing=0.25)

    # (b) repeat-unit equivalents
    un = {t: np.array([int(round(float(r["Units"]))) for r in units if r["Type"] == t]) for t in ("DEL", "INS")}
    umax = max(v.max() for v in un.values())
    xu = np.arange(1, umax + 1)
    bot = np.zeros(len(xu))
    for t, col, lab in (("DEL", DEL_C, "Deletions"), ("INS", INS_C, "Insertions")):
        c = np.array([(un[t] == k).sum() for k in xu])
        axu.bar(xu, c, bottom=bot, width=0.8, color=col, ec="none", zorder=2, label=f"{lab} (n = {len(un[t])})")
        bot += c
    axu.set_xlim(0.3, umax + 0.7)
    axu.set_xticks([1, 5, 10, 15, 20])
    axu.set_ylim(0, bot.max() + 1)
    axu.yaxis.set_major_locator(mt.MultipleLocator(1))
    axu.set_xlabel("knob180 repeat units (SV length / local unit length)", labelpad=1.5)
    axu.set_ylabel("SVs", labelpad=1.5)
    axu.legend(frameon=False, fontsize=5, loc="upper right", handlelength=1.0, handletextpad=0.4,
               borderaxespad=0.0, labelspacing=0.25)

    for x_, lab in ((ax, "a"), (axu, "b")):
        x_.spines[["top", "right"]].set_visible(False)
        x_.tick_params(axis="both", labelsize=5.5, length=2, pad=1.5)
        x_.grid(axis="y", color="#ebebeb", lw=0.5, zorder=0); x_.set_axisbelow(True)
        x_.text(-0.13, 1.02, lab, transform=x_.transAxes, fontsize=7, fontweight="bold", va="bottom")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{a.out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.02)


if __name__ == "__main__":
    main()
