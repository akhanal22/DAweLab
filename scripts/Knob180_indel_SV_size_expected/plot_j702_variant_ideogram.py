#!/usr/bin/env python3
"""Per-chromosome line plot of private variants on J702.

SVs (>50 bp)       : SyRI VCF (INS/DEL with |len(ALT)-len(REF)| > 50), only
                     validated ones (same rule as plot_three_row.py: depth
                     ratio >= 0.70, all three junction/span checks PASS, and
                     the validated sample carries the call in the VCF)
Variants whose REF or ALT contains N are dropped.
Genes (Liftoff 'gene' features) and intact TEs (EDTA intact elements) are
drawn as per-bin density strips under each chromosome, followed by a
knob180 strip (bp of EDTA TEanno 'knob180' hits per bin).
Validated SVs that are active TE insertions (qualifying rows in each
<sample>_TE_results/combined_matches.csv) are coloured by TE superfamily.
Indels (<=50 bp)   : DeepVariant private biallelic indels
SNPs               : DeepVariant private biallelic SNPs
"""
import argparse
import csv
import gzip

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

CHROMS = [f"chr{i}_RagTag" for i in range(1, 11)]

CENTROMERES = {  # spans from plot_three_row.py (tentative J702 centromeres)
    "chr1_RagTag": (137822536, 139057024),
    "chr2_RagTag": (96062225, 98111512),
    "chr3_RagTag": (86349928, 88239902),
    "chr4_RagTag": (109019215, 110699213),
    "chr5_RagTag": (104490280, 106310257),
    "chr6_RagTag": (61044759, 63221738),
    "chr7_RagTag": (56189237, 57761908),
    "chr8_RagTag": (50558812, 52448798),
    "chr9_RagTag": (61572438, 63207422),
    "chr10_RagTag": (50772346, 52708768),
}

CEN_COLOR = "#222222"
COLORS = {"SNP": "#2a78b5", "Indel": "#e08a1e", "SV": "#c22a3a"}
SAMPLES = ["B73D1", "B73D2", "B73D4", "B73D7c1", "B73D10"]
# active-TE SV colours, by superfamily (EDTA feature_type in combined_matches.csv)
TE_SV_FAMILIES = {
    "Mutator_TIR_transposon": ("Mutator (DTM)", "#009999"),
    "PIF_Harbinger_TIR_transposon": ("PIF/Harbinger (DTH)", "#e7298a"),
    "hAT_TIR_transposon": ("hAT (DTA)", "#7fbc41"),
    "Copia_LTR_retrotransposon": ("Copia (RLC)", "#3f2a8c"),
    "Gypsy_LTR_retrotransposon": ("Gypsy (RLG)", "#111111"),
}


def read_vcf(path):
    lengths, recs = {}, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##contig="):
                body = line.strip()[len("##contig=<"):-1]
                kv = dict(x.split("=", 1) for x in body.split(","))
                lengths[kv["ID"]] = int(kv["length"])
            elif not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                samples = {lab for lab, gt in zip(header[9:], f[9:])
                           if gt.split(":")[0] not in (".", "./.", "0", "0/0")}
                recs.append((f[0], int(f[1]), f[2], f[3], f[4], samples))
            elif line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
    return lengths, recs


TE_TYPES = {  # intact element features in the EDTA intact GFF (no LTR/TSD sub-parts)
    "Gypsy_LTR_retrotransposon", "Copia_LTR_retrotransposon", "LTR_retrotransposon",
    "PIF_Harbinger_TIR_transposon", "hAT_TIR_transposon", "Mutator_TIR_transposon",
    "CACTA_TIR_transposon", "Tc1_Mariner_TIR_transposon", "helitron",
}


def gff_midpoints(path, keep):
    """Midpoints (bp) of features whose type is in `keep`, per chromosome."""
    out = {c: [] for c in CHROMS}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            if len(f) > 4 and f[0] in out and f[2] in keep:
                out[f[0]].append((int(f[3]) + int(f[4])) / 2)
    return out


def knob_bp_per_bin(path, lengths, binbp, name="knob180"):
    """bp of `name` hits per bin, split exactly across bin boundaries."""
    out = {c: np.zeros(int(lengths[c] // binbp) + 1) for c in CHROMS}
    tag = f"Name={name};"
    with open(path) as fh:
        for line in fh:
            if tag not in line or line.startswith("#"):
                continue
            f = line.split("\t", 5)
            if f[0] not in out:
                continue
            s, e = int(f[3]) - 1, int(f[4])  # half-open, 0-based
            while s < e:
                b = int(s // binbp)
                nxt = min(e, (b + 1) * binbp)
                out[f[0]][b] += nxt - s
                s = nxt
    return out


def active_te_svs(syri_path, samples, results_tmpl):
    """Map (J702 chrom, pos, SyRI id, sample) -> EDTA feature_type for every
    qualifying row of <sample>_TE_results/combined_matches.csv. Rows are joined
    to the SyRI VCF on the query coordinates (ChrB, StartB, EndB)."""
    by_b = {}
    with gzip.open(syri_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            by_b[(info.get("ChrB"), info.get("StartB"), info.get("EndB"))] = (f[0], int(f[1]), f[2])
    out, unmatched = {}, 0
    for smp in samples:
        with open(results_tmpl.format(sample=smp)) as fh:
            for r in csv.DictReader(fh):
                if r["qualifies"] != "True":
                    continue
                hit = by_b.get((r["chromosome"], r["input_start"], r["input_end"]))
                if hit is None:
                    unmatched += 1
                    continue
                out[(*hit, smp)] = r["feature_type"]
    if unmatched:
        print(f"WARNING: {unmatched} active-TE rows did not match the SyRI VCF")
    return out


def validated_sv_keys(ins_tsv, del_tsv, min_ratio):
    keys = set()
    for path, kind in ((ins_tsv, "INS"), (del_tsv, "DEL")):
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                try:
                    if kind == "INS":
                        ratio = float(row["own_depth_ratio"])
                        checks = [row["own_start_pass"], row["own_end_pass"], row["j702_junction_pass"]]
                    else:
                        ratio = float(row["j702_depth_ratio"])
                        checks = [row["own_junction_pass"], row["j702_start_pass"], row["j702_end_pass"]]
                except (KeyError, ValueError, TypeError):
                    continue
                if ratio >= min_ratio and all(c.upper() == "PASS" for c in checks):
                    keys.add((row["chrom"], int(row["pos"]), row["id"], row["sample"]))
    return keys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--syri", default="syri.after_tri_1_50.vcf.gz")
    ap.add_argument("--indels", default="private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz")
    ap.add_argument("--snps", default="private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz")
    ap.add_argument("--ins-val", default="insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--del-val", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--depth-ratio", type=float, default=0.70)
    ap.add_argument("--genes", default="J702.liftoff.gff3")
    ap.add_argument("--tes", default="J702_flip.fa.mod.EDTA.intact.gff3")
    ap.add_argument("--knob-gff", default="J702_flip.fa.mod.EDTA.TEanno.gff3")
    ap.add_argument("--te-results", default="{sample}_TE_results/combined_matches.csv",
                    help="per-sample active-TE table; {sample} is substituted")
    ap.add_argument("--bin-mb", type=float, default=1.0, help="density bin size (Mb)")
    ap.add_argument("--sv-min", type=int, default=50, help="SV = size > this")
    ap.add_argument("--out", default="J702_private_variants_per_chromosome")
    a = ap.parse_args()

    lengths, syri = read_vcf(a.syri)
    _, indels = read_vcf(a.indels)
    _, snps = read_vcf(a.snps)

    val = validated_sv_keys(a.ins_val, a.del_val, a.depth_ratio)
    active = active_te_svs(a.syri, SAMPLES, a.te_results)
    te_sv = {c: [] for c in CHROMS}  # (pos, feature_type) of validated active-TE SVs
    pos = {t: {c: [] for c in CHROMS} for t in COLORS}
    size = lambda r, al: abs(len(al) - len(r))
    hasN = lambda r, al: "N" in (r + al).upper()
    drop = {"SV_not_validated": 0, "SV_N": 0, "Indel_N": 0, "SNP_N": 0}
    for c, p, vid, r, al, smp in syri:
        if c not in pos["SV"] or al.startswith("<") or size(r, al) <= a.sv_min:
            continue
        if hasN(r, al):
            drop["SV_N"] += 1
        elif not any((c, p, vid, s_) in val for s_ in smp):
            drop["SV_not_validated"] += 1
        else:
            pos["SV"][c].append(p)
            fam = next((active[(c, p, vid, s_)] for s_ in smp
                        if (c, p, vid, s_) in val and (c, p, vid, s_) in active), None)
            if fam is not None:
                te_sv[c].append((p, fam))
    for c, p, vid, r, al, smp in indels:
        if c in pos["Indel"] and size(r, al) <= a.sv_min:
            if hasN(r, al):
                drop["Indel_N"] += 1
            else:
                pos["Indel"][c].append(p)
    for c, p, vid, r, al, smp in snps:
        if c in pos["SNP"]:
            if hasN(r, al):
                drop["SNP_N"] += 1
            else:
                pos["SNP"][c].append(p)
    print("dropped:", drop)

    genes = gff_midpoints(a.genes, {"gene"})
    tes = gff_midpoints(a.tes, TE_TYPES)
    binbp = a.bin_mb * 1e6
    dens = {}
    for name, d in (("Gene", genes), ("TE", tes)):
        dens[name] = {c: np.bincount((np.array(d[c]) // binbp).astype(int),
                                     minlength=int(lengths[c] // binbp) + 1)
                      for c in CHROMS}
    knob = knob_bp_per_bin(a.knob_gff, lengths, binbp)
    dens["Knob"] = {c: v / 1e3 for c, v in knob.items()}  # kb per bin
    vmax = {k: np.percentile(np.concatenate(list(v.values())), 99) for k, v in dens.items()}
    cmaps = {"Gene": plt.get_cmap("Greens"), "TE": plt.get_cmap("Purples"),
             "Knob": LinearSegmentedColormap.from_list("knob", ["#ffffff", "#d8b365", "#8c510a", "#3d2203"])}
    print("knob180 kb per chrom:", {c.replace("_RagTag", ""): round(knob[c].sum() / 1e3) for c in CHROMS},
          "| colour scale max (kb/bin):", round(vmax["Knob"], 1))

    maxlen = max(lengths[c] for c in CHROMS) / 1e6
    fig, ax = plt.subplots(figsize=(14, 15.5))
    # vertical layout per chromosome (offsets from the row centre y)
    lanes = {"SNP": 0.33, "Indel": 0.15, "SV": -0.03}  # indel lane sits on the backbone
    half = 0.075
    strips = {"Gene": -0.18, "TE": -0.31, "Knob": -0.44}  # centre of each density strip
    sh = 0.11  # strip height

    for i, c in enumerate(CHROMS):
        y = len(CHROMS) - 1 - i
        L = lengths[c] / 1e6
        yb = y + lanes["Indel"]
        cs, ce = CENTROMERES[c]
        # centromere: translucent dark band with outline, drawn over all tracks,
        # plus a marker above so narrow spans (~1-2 Mb) are still easy to spot
        ax.add_patch(plt.Rectangle((cs / 1e6, y - 0.51), (ce - cs) / 1e6, 0.93,
                                   fc=CEN_COLOR, alpha=0.35, ec="none", zorder=4))
        ax.add_patch(plt.Rectangle((cs / 1e6, y - 0.51), (ce - cs) / 1e6, 0.93,
                                   fill=False, ec=CEN_COLOR, lw=0.9, zorder=4))
        ax.plot((cs + ce) / 2e6, y + 0.45, marker="v", ms=6, color=CEN_COLOR,
                zorder=5, clip_on=False)
        ax.plot([0, L], [yb, yb], color="#9a9a9a", lw=1.2, zorder=1, solid_capstyle="round")
        te_pos = {p for p, _ in te_sv[c]}
        for t, off in lanes.items():
            xs = [p / 1e6 for p in pos[t][c] if not (t == "SV" and p in te_pos)]
            ax.vlines(xs, y + off - half, y + off + half, color=COLORS[t],
                      lw=0.6 if t == "SNP" else 0.8, alpha=0.55 if t == "SNP" else 0.85,
                      zorder=2 if t != "SV" else 3)
        # active-TE SVs: same lane, coloured by superfamily, slightly taller, on top
        for ft, (_, col) in TE_SV_FAMILIES.items():
            xs = [p / 1e6 for p, f_ in te_sv[c] if f_ == ft]
            ax.vlines(xs, y + lanes["SV"] - half * 1.25, y + lanes["SV"] + half * 1.25,
                      color=col, lw=1.0, zorder=3.5)
        for name, off in strips.items():
            row = dens[name][c][None, :].astype(float)
            ax.imshow(row, aspect="auto", cmap=cmaps[name], vmin=0, vmax=vmax[name],
                      extent=(0, len(row[0]) * a.bin_mb, y + off - sh / 2, y + off + sh / 2),
                      interpolation="nearest", zorder=2)
            ax.add_patch(plt.Rectangle((0, y + off - sh / 2), L, sh, fill=False,
                                       ec="#bbbbbb", lw=0.4, zorder=3))
        n = {t: len(pos[t][c]) for t in COLORS}
        # one count label per row, aligned with that row (like the gene/TE/knob strips)
        ax.text(L + 2, y + lanes["SNP"], f"SNVs {n['SNP']:,}", va="center", fontsize=7, color="#1f5f91")
        ax.text(L + 2, y + lanes["Indel"], f"Indels {n['Indel']:,}", va="center", fontsize=7, color="#a8620c")
        ax.text(L + 2, y + lanes["SV"], f"SVs {n['SV']:,} (active TE {len(te_sv[c])})", va="center",
                fontsize=7, color="#c22a3a")
        ax.text(L + 2, y + strips["Gene"], f"Genes {len(genes[c]):,}", va="center", fontsize=7, color="#2e7d32")
        ax.text(L + 2, y + strips["TE"], f"TEs {len(tes[c]):,}", va="center", fontsize=7, color="#5e35b1")
        ax.text(L + 2, y + strips["Knob"], f"knob180 {knob[c].sum() / 1e6:.2f} Mb", va="center",
                fontsize=7, color="#8c510a")

    ax.set_yticks([len(CHROMS) - 1 - i + lanes["Indel"] for i in range(len(CHROMS))])
    ax.set_yticklabels([c.replace("_RagTag", "") for c in CHROMS])
    ax.set_xlim(-2, maxlen + 60)
    ax.set_ylim(-0.6, len(CHROMS) - 0.5)
    ax.set_xlabel("Position on J702 (Mb)")
    ax.set_title("Private variants, genes, TEs and knob180 along J702 chromosomes", loc="left", fontsize=13)
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)
    ax.tick_params(axis="y", length=0)

    tot = {t: sum(len(v) for v in pos[t].values()) for t in COLORS}
    handles = [Line2D([0], [0], color=COLORS[t], lw=3,
                      label=f"{lab} (n={tot[t]:,})")
               for t, lab in [("SNP", "SNV (DeepVariant)"),
                              ("Indel", f"Indel ≤{a.sv_min} bp (DeepVariant)"),
                              ("SV", f"Validated SV >{a.sv_min} bp (SyRI), no active TE")]]
    n_te = sum(len(v) for v in te_sv.values())
    handles[-1].set_label(f"Validated SV >{a.sv_min} bp (SyRI), no active TE (n={tot['SV'] - n_te:,})")
    fam_n = {ft: sum(f_ == ft for v in te_sv.values() for _, f_ in v) for ft in TE_SV_FAMILIES}
    handles += [Line2D([0], [0], color=col, lw=3, label=f"  SV = active TE: {lab} (n={fam_n[ft]})")
                for ft, (lab, col) in TE_SV_FAMILIES.items()]
    handles += [
        plt.Rectangle((0, 0), 1, 1, color=cmaps["Gene"](0.75),
                      label=f"Gene density per {a.bin_mb:g} Mb (Liftoff, n={sum(map(len, genes.values())):,})"),
        plt.Rectangle((0, 0), 1, 1, color=cmaps["TE"](0.75),
                      label=f"Intact TE density per {a.bin_mb:g} Mb (EDTA, n={sum(map(len, tes.values())):,})"),
        plt.Rectangle((0, 0), 1, 1, color=cmaps["Knob"](0.75),
                      label=f"knob180 kb per {a.bin_mb:g} Mb (EDTA TEanno, {sum(v.sum() for v in knob.values()) / 1e6:.1f} Mb)"),
        plt.Rectangle((0, 0), 1, 1, fc=CEN_COLOR, alpha=0.5, ec=CEN_COLOR,
                      label="Centromere (tentative) ▼"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.045), ncol=3,
              frameon=False, fontsize=8.5, columnspacing=1.5, handlelength=1.8)

    # small colour bars for the density strips
    cb_labels = {"Gene": f"Genes per {a.bin_mb:g} Mb", "TE": f"TEs per {a.bin_mb:g} Mb",
                 "Knob": f"knob180 kb per {a.bin_mb:g} Mb"}
    for k, (name, x0) in enumerate((("Gene", 0.62), ("TE", 0.74), ("Knob", 0.86))):
        cax = fig.add_axes([x0, 0.215, 0.10, 0.007])
        cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmaps[name],
                          norm=plt.Normalize(0, vmax[name])), cax=cax, orientation="horizontal")
        cb.ax.tick_params(labelsize=7, length=2)
        cb.set_label(cb_labels[name], fontsize=7)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.965, bottom=0.12)
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=300)
    print(tot, "| active-TE SVs:", n_te, fam_n)


if __name__ == "__main__":
    main()
