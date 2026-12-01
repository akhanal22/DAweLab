#!/usr/bin/env python3
"""Active TE insertions by named TE family, per mutation-accumulation line (compact version).

Same insertions as plot_active_te_by_family_per_line.py: qualifying active-TE insertions in
<line>_TE_results/combined_matches.csv (>=90% coverage by one EDTA annotation, ends within 10 bp),
first qualifying match per insertion. Each insertion is labelled with its TE family
(annotation_name; maizeTE02052020 names such as DTM_Zm00796, or EDTA de novo names TE_000xxxxx).
Intact LTR retrotransposons only carry coordinate names in EDTA, so their family comes from
permutation/j702_active_TE_LTR_families.tsv (blastn of each element vs maizeTE02052020, best
summed bit score).

One horizontal bar per family, stacked by line (Okabe-Ito colours), families grouped by
superfamily in separate panels. Mutator has its own x scale because DTM_Zm00796 (n = 154) would
flatten every other family.
"""
import csv
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

SAMPLES = ["B73D1", "B73D2", "B73D4", "B73D7c1", "B73D10"]
LINE_COL = {"B73D1": "#0072B2", "B73D2": "#E69F00", "B73D4": "#009E73",
            "B73D7c1": "#CC79A7", "B73D10": "#D55E00"}
LTR_TSV = "permutation/j702_active_TE_LTR_families.tsv"
# panel title, superfamily feature_type prefix(es)
PANELS = [("Mutator (DTM)", ("Mutator",)),
          ("PIF/Harbinger (DTH)", ("PIF_Harbinger",)),
          ("hAT (DTA)", ("hAT",)),
          ("LTR retrotransposons (RLC Copia, RLG Gypsy)", ("Copia", "Gypsy"))]
OUT = "active_te_insertions_by_named_family_per_line"

ltr = {r["EDTA_name"]: r["family"] for r in csv.DictReader(open(LTR_TSV), delimiter="\t")}
counts = defaultdict(Counter)          # family -> line -> n
ftype, klass = {}, {}
for s in SAMPLES:
    seen = set()
    for r in csv.DictReader(open(f"{s}_TE_results/combined_matches.csv")):
        if r["qualifies"] != "True" or r["insertion_id"] in seen:
            continue
        if r["category"] not in ("DNA transposon", "RNA transposon"):
            continue
        seen.add(r["insertion_id"])
        name = r["annotation_name"].replace("_consensus", "")
        fam = ltr.get(name, name)
        counts[fam][s] += 1
        ftype[fam] = r["feature_type"]
        klass.setdefault(fam, Counter())[r["classification"]] += 1

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "xtick.major.size": 2, "pdf.fonttype": 42, "svg.fonttype": "none"})
groups = []
for title, pref in PANELS:
    fams = [f for f in counts if ftype[f].startswith(pref)]
    fams.sort(key=lambda f: (-sum(counts[f].values()), f))
    groups.append((title, fams))
assert sum(len(f) for _, f in groups) == len(counts), "family without a panel"

nrow = [len(f) for _, f in groups]
ROW, GAP, TOP, BOT, LEFT, AXW, RIGHT = 0.092, 0.25, 0.06, 0.12, 0.58, 1.9, 0.62   # inches (GAP holds x tick labels)
W = LEFT + AXW + RIGHT                  # RIGHT holds the line legend
HDR, BGAP = 0.24, 0.12                 # panel-letter header height; extra gap before panel B (x label of A)
PANEL_START = {0: ("A", "DNA transposons"), 3: ("B", "RNA transposons")}
H = TOP + BOT + ROW * sum(nrow) + GAP * (len(groups) - 1) + HDR * len(PANEL_START) + BGAP
fig = plt.figure(figsize=(W, H))
axes, headers, ytop = [], [], H - TOP
for i, n in enumerate(nrow):
    if i in PANEL_START:
        if i:
            ytop -= BGAP
        headers.append((i, ytop))
        ytop -= HDR
    axes.append(fig.add_axes([LEFT / W, (ytop - ROW * n) / H, AXW / W, ROW * n / H]))
    ytop -= ROW * n + GAP
rows = [("panel", "family", "feature_type", "EDTA_classification", *SAMPLES, "total")]
for ax, (title, fams) in zip(axes, groups):
    y = np.arange(len(fams))
    left = np.zeros(len(fams))
    for s in SAMPLES:
        v = np.array([counts[f][s] for f in fams])
        ax.barh(y, v, left=left, height=0.55, color=LINE_COL[s], ec="white", lw=0.25, zorder=2)
        left += v
    xmax = left.max()
    ax.set_yticks(y, fams, fontsize=5.2)
    ax.set_ylim(len(fams) - 0.5, -0.5)
    loc = MaxNLocator(nbins=5, integer=True, steps=[1, 2, 5, 10])
    tv = loc.tick_values(0, xmax)
    ax.set_xlim(0, tv[tv >= xmax][0])          # axis ends on a tick
    ax.xaxis.set_major_locator(loc)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.tick_params(axis="x", labelsize=5, length=1.8, width=0.5, pad=1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(0.5)
    ax.grid(axis="x", color="#ebebeb", lw=0.4, zorder=0); ax.set_axisbelow(True)
    tot = int(left.sum())
    ax.text(-LEFT / AXW, 1.0, (title if title.startswith("LTR") else f"{title} (n = {tot})"), transform=ax.transAxes, ha="left",
            va="bottom", fontsize=5.4, fontweight="bold", color="#333333")
    for f in fams:
        rows.append((title, f, ftype[f], ";".join(k for k, _ in klass[f].most_common()),
                     *[counts[f][s] for s in SAMPLES], sum(counts[f].values())))
ntot = sum(sum(c.values()) for c in counts.values())
for k in [k - 1 for k in PANEL_START if k] + [len(axes) - 1]:      # last axis of each panel
    axes[k].set_xlabel("Active TE insertions", fontsize=5.4, labelpad=1)
for i, ytop_ in headers:
    letter, name = PANEL_START[i]
    last = max(k for k in PANEL_START if k <= i)
    nxt = min([k for k in PANEL_START if k > i] + [len(groups)])
    n = sum(sum(counts[f].values()) for _, fams in groups[i:nxt] for f in fams)
    fig.text(0.0, (ytop_ + 0.005) / H, letter, fontsize=8, fontweight="bold", va="top", ha="left")
    fig.text(0.14 / W, (ytop_ - 0.012) / H, f"{name} (n = {n})", fontsize=6.2, fontweight="bold", va="top", ha="left")
fig.legend([Patch(color=LINE_COL[s]) for s in SAMPLES],
           SAMPLES, title="MA line", title_fontsize=5.4, alignment="left",
           loc="upper left", bbox_to_anchor=((LEFT + AXW + 0.1) / W, (H - TOP - HDR) / H), ncol=1, frameon=False,
           fontsize=5.2, handlelength=0.9, handleheight=0.8, handletextpad=0.3, borderaxespad=0, labelspacing=0.3)
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{OUT}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.02)
with open(f"{OUT}.tsv", "w") as fh:
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"{ntot} insertions, {len(counts)} families")
print(open(f"{OUT}.tsv").read())
