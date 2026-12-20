#!/usr/bin/env python3
"""Promoter CG methylation of the line-specific CDS-CG gain/loss genes.

gbM genes are methylated in the CDS/gene body but NOT at the promoter (TSS
upstream). teM genes are methylated across the promoter too. For each gene in
line_specific_gain_loss_genes_with_NAM_epiallele.tsv this measures weighted CG
methylation (sum modified / sum coverage, pb-cpg-tools "Total" rows) in:
  prom_500   : TSS-500  .. TSS         (core promoter; used for the call)
  prom_1kb   : TSS-1000 .. TSS        (TSS = 5' end of the liftoff gene feature)
  up_1_2kb   : TSS-2000 .. TSS-1000
  tss_500    : TSS-500  .. TSS+500
  tss_100    : TSS-100  .. TSS+100  (--call-region tss_100)
  gene_body  : whole gene feature
for J702 and the five lines, and calls the epiallele of the methylated state.

Run:  module load Pysam/0.22.0-GCC-13.2.0 SciPy-bundle/2023.11-gfbf-2023b
      python3 07-promoter_CG_line_specific.py [--min-cov 40 --max-cov 100]
"""
import argparse
from pathlib import Path
import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent
TOP = HERE.parent
SAMPLES = ["J702", "B73D1", "B73D2", "B73D4", "B73D7c", "B73D10"]

ap = argparse.ArgumentParser()
ap.add_argument("--min-cov", type=float, default=40)
ap.add_argument("--max-cov", type=float, default=100)
ap.add_argument("--min-sites", type=int, default=5, help="min CpGs to report a region value")
ap.add_argument("--prom-meth", type=float, default=0.40, help="promoter mCG >= this = methylated")
ap.add_argument("--prom-um", type=float, default=0.10, help="promoter mCG <= this = unmethylated")
ap.add_argument("--prom-delta", type=float, default=0.15,
                help="min promoter mCG difference (methylated - UM state) for teM-like")
ap.add_argument("--call-region", default="prom_500",
                choices=["prom_500", "tss_100", "tss_500", "prom_1kb"],
                help="region used for the promoter call (tss_100 = TSS-100..TSS+100)")
ap.add_argument("--out", default="line_specific_gain_loss_promoter_CG.tsv")
args = ap.parse_args()

genes = pd.read_csv(HERE / "line_specific_gain_loss_genes_with_NAM_epiallele.tsv", sep="\t")
ids = set(genes.gene_id)

# gene coordinates on the J702 assembly (liftoff); keep the first copy (_0)
coords = {}
with open(TOP / "J702.liftoff.gff3") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        gid = attr.get("ID")
        if gid in ids and gid not in coords:
            coords[gid] = (f[0], int(f[3]) - 1, int(f[4]), f[6])  # 0-based half-open

def regions(chrom, s, e, strand):
    if strand == "+":
        tss = s
        return {"prom_500": (tss - 500, tss), "prom_1kb": (tss - 1000, tss), "up_1_2kb": (tss - 2000, tss - 1000),
                "tss_500": (tss - 500, tss + 500), "tss_100": (tss - 100, tss + 100), "gene_body": (s, e)}
    tss = e
    return {"prom_500": (tss, tss + 500), "prom_1kb": (tss, tss + 1000), "up_1_2kb": (tss + 1000, tss + 2000),
            "tss_500": (tss - 500, tss + 500), "tss_100": (tss - 100, tss + 100), "gene_body": (s, e)}

tbx = {s: pysam.TabixFile(str(TOP / f"{s}.hifireads.pbmm2.combined.bed.gz")) for s in SAMPLES}

def meth(sample, chrom, a, b):
    mod = cov = n = 0
    for row in tbx[sample].fetch(chrom, max(0, a), b, parser=pysam.asTuple()):
        if row[4] != "Total":
            continue
        c = float(row[5])
        if args.min_cov <= c <= args.max_cov:
            mod += float(row[6]); cov += c; n += 1
    return (mod / cov if n >= args.min_sites else float("nan")), n

rows = []
for _, g in genes.iterrows():
    r = {"gene_id": g.gene_id, "change": g.change, "line": g.line}
    if g.gene_id not in coords:
        r["note"] = "not_in_liftoff"; rows.append(r); continue
    chrom, s, e, strand = coords[g.gene_id]
    r.update(J702_chr=chrom, J702_start=s + 1, J702_end=e, strand=strand)
    for reg, (a, b) in regions(chrom, s, e, strand).items():
        for smp in SAMPLES:
            v, n = meth(smp, chrom, a, b)
            r[f"{smp}_{reg}_mCG"] = round(v, 4) if v == v else v
            r[f"{smp}_{reg}_nCG"] = n
    rows.append(r)
out = pd.DataFrame(rows)

# The methylated state is in the changed line for a gain, and in J702 for a loss.
# So for a loss (gene UM in the MA line) the call is read from the J702 promoter.
# Call on the core promoter (TSS-500..TSS), and require the promoter to change
# together with the gene body: promoter methylation present in BOTH states is
# constitutive (usually a flanking TE) and does not tell gbM from teM.
REG = args.call_region
def call(row):
    meth_smp = row.line if row.change == "gain" else "J702"
    um_smp = "J702" if row.change == "gain" else row.line
    p_m = row.get(f"{meth_smp}_{REG}_mCG")
    p_u = row.get(f"{um_smp}_{REG}_mCG")
    d = p_m - p_u if pd.notna(p_m) and pd.notna(p_u) else float("nan")
    if pd.isna(p_m):
        c = "no_promoter_CpGs"
    elif p_m <= args.prom_um:
        c = "gbM-like (promoter UM)"
    elif p_m >= args.prom_meth and pd.notna(d) and d >= args.prom_delta:
        c = "teM-like (promoter methylation changed with body)"
    elif p_m >= args.prom_meth and pd.notna(d):
        c = "promoter methylated in both states (constitutive)"
    else:
        c = "intermediate"
    return pd.Series({"J702_core_prom_mCG": row.get(f"J702_{REG}_mCG"),
                      "line_core_prom_mCG": row.get(f"{row.line}_{REG}_mCG"),
                      "call_based_on": f"{meth_smp} {REG}",
                      "methylated_state_sample": meth_smp,
                      "methylated_state_prom_mCG": p_m,
                      "UM_state_sample": um_smp,
                      "UM_state_prom_mCG": p_u,
                      "promoter_change": d,
                      "promoter_call": c})

out = pd.concat([out, out.apply(call, axis=1)], axis=1)
keep = ["gene_id", "change", "line", "J702_CG_fraction", "NAM_B73_epiallele", "NAM_B73_mCHG",
        "NAM_majority_state", "NAM_n_gbM", "NAM_n_teM", "NAM_n_UM"]
out = out.merge(genes[keep], on=["gene_id", "change", "line"], how="left")
lead = ["gene_id", "change", "line", "promoter_call", "call_based_on", "J702_core_prom_mCG",
        "line_core_prom_mCG", "methylated_state_sample",
        "methylated_state_prom_mCG", "UM_state_sample", "UM_state_prom_mCG", "promoter_change",
        "NAM_B73_epiallele", "NAM_B73_mCHG", "NAM_majority_state", "NAM_n_gbM", "NAM_n_teM",
        "NAM_n_UM", "J702_chr", "J702_start", "J702_end", "strand"]
out = out[lead + [c for c in out.columns if c not in lead + keep]]
out.to_csv(HERE / args.out, sep="\t", index=False)
print(f"wrote {HERE / args.out}")
pd.set_option("display.width", 250)
show = ["gene_id", "change", "line", "call_based_on", "J702_core_prom_mCG", "line_core_prom_mCG",
        "promoter_call", "NAM_B73_epiallele", "NAM_majority_state", "NAM_n_teM"]
print(out[show].round(3).to_string(index=False))
print(out.groupby(["change", "promoter_call"]).size().to_string())
