#!/usr/bin/env python3
"""Collapse per-line CG gain/loss genes into one row per unique gene/change and
annotate each with the epiallele of the same pan-gene in the 26 NAM founders.

NAM data: github.com/dawelab/Natural-methylation-epialleles-correlate-with-gene-expression-in-maize
(Data/<founder>.all.csv, downloaded into nam_founder_epialleles/).
"""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
NAM_DIR = HERE / "nam_founder_epialleles"
# B73D7B and B73all are excluded from the comparison
SAMPLES = ["B73D1", "B73D2", "B73D4", "B73D7c", "B73D10"]
FOUNDERS = ["B73", "B97", "CML103", "CML228", "CML247", "CML277", "CML322", "CML333",
            "CML52", "CML69", "HP301", "Il14H", "Ki11", "Ki3", "Ky21", "M162W", "M37W",
            "Mo18W", "Ms71", "NC350", "NC358", "Oh43", "Oh7B", "P39", "Tx303", "Tzi8"]
STATES = ["gbM", "teM", "UM", "ambiguous"]

# ---- 1. unique gain/loss genes across lines --------------------------------
rows = []
for s in SAMPLES:
    for change in ("gain", "loss"):
        df = pd.read_csv(HERE / f"{s}.{change}.tsv", sep="\t")
        df["line"] = s
        rows.append(df)
gl = pd.concat(rows, ignore_index=True)

uniq = (gl.groupby(["gene_id", "change"])
          .agg(lines=("line", lambda x: ",".join(sorted(set(x), key=SAMPLES.index))),
               n_lines=("line", "nunique"),
               J702_CG_fraction=("J702_CG_fraction", "max"),
               sample_CG_fraction_mean=("sample_CG_fraction", "mean"),
               sample_CG_fraction_min=("sample_CG_fraction", "min"),
               sample_CG_fraction_max=("sample_CG_fraction", "max"))
          .reset_index())
uniq["private_to_one_line"] = uniq["n_lines"] == 1
both = set(uniq.loc[uniq.change == "gain", "gene_id"]) & set(uniq.loc[uniq.change == "loss", "gene_id"])
uniq["gain_and_loss_in_different_lines"] = uniq["gene_id"].isin(both)
for s in SAMPLES:
    hit = set(gl.loc[gl.line == s, "gene_id"] + "|" + gl.loc[gl.line == s, "change"])
    uniq[s] = (uniq.gene_id + "|" + uniq.change).isin(hit).astype(int)

# ---- 2. NAM founder epiallele per pan-gene ---------------------------------
nam = {f: pd.read_csv(NAM_DIR / f"{f}.all.csv", low_memory=False) for f in FOUNDERS}
b73 = nam["B73"].set_index("gene")[["chr", "start", "end", "pan", "class", "epiallele", "mCG", "mCHG"]]
b73.columns = ["B73v5_chr", "B73v5_start", "B73v5_end", "pan_gene", "pan_class",
               "B73_epiallele", "B73_mCG", "B73_mCHG"]
out = uniq.merge(b73, left_on="gene_id", right_index=True, how="left")

pans = set(out["pan_gene"].dropna())
for f in FOUNDERS:
    d = nam[f][nam[f]["pan"].isin(pans)]
    # a pan-gene can have >1 copy in a founder -> join all copies' calls
    ep = d.groupby("pan")["epiallele"].agg(lambda x: ";".join(sorted(set(x))))
    out[f] = out["pan_gene"].map(ep).fillna("absent")
    out.loc[out["pan_gene"].isna(), f] = "no_pan_id"

def tally(row):
    calls = [row[f] for f in FOUNDERS]
    t = {st: sum(st in c.split(";") for c in calls) for st in STATES}
    t["absent"] = sum(c == "absent" for c in calls)
    return pd.Series({f"NAM_n_{k}": v for k, v in t.items()})

out = pd.concat([out, out.apply(tally, axis=1)], axis=1)
called = out[[f"NAM_n_{s}" for s in ["gbM", "teM", "UM"]]]
out["NAM_majority_state"] = called.idxmax(axis=1).str.replace("NAM_n_", "")
out.loc[called.sum(axis=1) == 0, "NAM_majority_state"] = "none"

cols = (["gene_id", "change", "n_lines", "lines", "private_to_one_line",
         "gain_and_loss_in_different_lines", "J702_CG_fraction", "sample_CG_fraction_mean",
         "sample_CG_fraction_min", "sample_CG_fraction_max"] + SAMPLES +
        ["B73v5_chr", "B73v5_start", "B73v5_end", "pan_gene", "pan_class", "B73_epiallele",
         "B73_mCG", "B73_mCHG", "NAM_majority_state"] +
        [f"NAM_n_{k}" for k in STATES + ["absent"]] + FOUNDERS)
out = out[cols].sort_values(["change", "n_lines", "gene_id"], ascending=[True, False, True])
outfile = HERE / "unique_gain_loss_genes_with_NAM_epiallele.tsv"
out.to_csv(outfile, sep="\t", index=False)

# ---- 3. line-specific table: gene gained (or lost) in exactly ONE line -----
# Only the five individual lines; B73D7B and B73all are excluded entirely
# (a change also seen in B73D7B/B73all does not stop a gene being line-specific).
LINES5 = SAMPLES
g5 = gl[gl.line.isin(LINES5)]
n5 = g5.groupby(["gene_id", "change"])["line"].agg(["nunique", "first"]).reset_index()
n5 = n5[n5["nunique"] == 1].rename(columns={"first": "line"}).drop(columns="nunique")

# methylation status of each gene in J702 (B73 reference line) and in every line
allg = {s: pd.read_csv(HERE / f"{s}.all_genes.tsv", sep="\t").set_index("gene_id")
        for s in LINES5}
priv = n5.copy()
priv["J702_status"] = [allg[l].at[g, "J702_status"] for g, l in zip(priv.gene_id, priv.line)]
priv["J702_CG_fraction"] = [allg[l].at[g, "J702_CG_fraction"] for g, l in zip(priv.gene_id, priv.line)]
for s in LINES5:
    st = allg[s].reindex(priv.gene_id)
    priv[f"{s}_status"] = st["sample_status"].fillna("not_tested").values
    priv[f"{s}_CG_fraction"] = st["sample_CG_fraction"].values
status_cols = [f"{s}_status" for s in LINES5]
priv["n_lines_CG_methylated"] = (priv[status_cols] == "CG_methylated").sum(axis=1)
priv["n_lines_UM"] = (priv[status_cols] == "UM").sum(axis=1)

nam_cols = (["B73v5_chr", "B73v5_start", "B73v5_end", "pan_gene", "pan_class",
             "B73_epiallele", "B73_mCG", "B73_mCHG", "NAM_majority_state"] +
            [f"NAM_n_{k}" for k in STATES + ["absent"]] + FOUNDERS)
priv = priv.merge(out[["gene_id", "change"] + nam_cols], on=["gene_id", "change"], how="left")
priv = priv.rename(columns={"B73_epiallele": "NAM_B73_epiallele", "B73_mCG": "NAM_B73_mCG",
                            "B73_mCHG": "NAM_B73_mCHG"})
priv["line"] = pd.Categorical(priv["line"], LINES5, ordered=True)
priv = priv.sort_values(["change", "line", "gene_id"])
privfile = HERE / "line_specific_gain_loss_genes_with_NAM_epiallele.tsv"
priv.to_csv(privfile, sep="\t", index=False)
print(f"wrote {privfile}")
print(priv.groupby(["change", "line"], observed=True).size().to_string())

# short summary to stdout
print(f"wrote {outfile}")
for ch in ("gain", "loss"):
    sub = out[out.change == ch]
    print(f"\n{ch}: {len(sub)} unique genes ({sub.private_to_one_line.sum()} private to one line)")
    print(sub[["gene_id", "n_lines", "lines", "pan_gene", "B73_epiallele", "NAM_majority_state",
               "NAM_n_gbM", "NAM_n_teM", "NAM_n_UM", "NAM_n_ambiguous", "NAM_n_absent"]]
          .to_string(index=False))
