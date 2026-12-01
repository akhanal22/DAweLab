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

SAMPLES = ["B73D1", "B73D2", "B73D4", "B73D7c1", "B73D10"]
LINE_COL = {"B73D1": "#0072B2", "B73D2": "#E69F00", "B73D4": "#009E73",
            "B73D7c1": "#CC79A7", "B73D10": "#D55E00"}
LTR_TSV = "permutation/j702_active_TE_LTR_families.tsv"
# panel title, superfamily feature_type prefix(es)
PANELS = [("Mutator (DTM)", ("Mutator",)),
          ("PIF/Harbinger (DTH)", ("PIF_Harbinger",)),
          ("hAT (DTA)", ("hAT",)),
          ("LTR retrotransposons (RLC, Copia; RLG, Gypsy)", ("Copia", "Gypsy"))]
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
ROW, GAP, TOP, BOT, W, LEFT = 0.13, 0.36, 0.22, 0.30, 3.3, 0.62     # inches
H = TOP + BOT + ROW * sum(nrow) + GAP * (len(groups) - 1)
fig = plt.figure(figsize=(W, H))
axes, ytop = [], H - TOP
for n in nrow:
    axes.append(fig.add_axes([LEFT / W, (ytop - ROW * n) / H, (W - LEFT - 0.12) / W, ROW * n / H]))
    ytop -= ROW * n + GAP
rows = [("panel", "family", "feature_type", "EDTA_classification", *SAMPLES, "total")]
for ax, (title, fams) in zip(axes, groups):
    y = np.arange(len(fams))
    left = np.zeros(len(fams))
    for s in SAMPLES:
        v = np.array([counts[f][s] for f in fams])
        ax.barh(y, v, left=left, height=0.72, color=LINE_COL[s], ec="white", lw=0.3, zorder=2)
        left += v
    xmax = left.max()
    for yi, t in zip(y, left):
        ax.text(t + xmax * 0.012, yi, f"{int(t)}", va="center", ha="left", fontsize=5.3)
    ax.set_yticks(y, fams, fontsize=5.5)
    ax.set_ylim(len(fams) - 0.5, -0.5)
    ax.set_xlim(0, xmax * 1.1)
    ax.xaxis.get_major_locator().set_params(integer=True, nbins=6)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.tick_params(axis="x", labelsize=5.3, pad=1.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#ebebeb", lw=0.5, zorder=0); ax.set_axisbelow(True)
    tot = int(left.sum())
    ax.set_title(f"{title}  n = {tot}", loc="left", fontsize=6, fontweight="bold", pad=1.5)
    for f in fams:
        rows.append((title, f, ftype[f], ";".join(k for k, _ in klass[f].most_common()),
                     *[counts[f][s] for s in SAMPLES], sum(counts[f].values())))
axes[-1].set_xlabel("Active TE insertions", labelpad=1.5)
ntot = sum(sum(c.values()) for c in counts.values())
fig.legend([Patch(color=LINE_COL[s]) for s in SAMPLES],
           [f"{s} ({sum(counts[f][s] for f in counts)})" for s in SAMPLES],
           loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=5, frameon=False, fontsize=5.2,
           handlelength=0.9, handleheight=0.8, handletextpad=0.3, columnspacing=0.7, borderaxespad=0)
for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{OUT}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.02)
with open(f"{OUT}.tsv", "w") as fh:
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"{ntot} insertions, {len(counts)} families")
print(open(f"{OUT}.tsv").read())
