#!/usr/bin/env python3
"""Screen validated MA-line deletions (relative to J702) for solo-LTR formation.

A deletion is called a solo LTR when it removes the internal region plus one LTR of an
intact J702 LTR retrotransposon: its left cut falls inside (or within --tolerance bp of)
the left LTR and its right cut inside (or within --tolerance bp of) the right LTR.
Cuts anywhere inside the LTRs are accepted because the two LTRs of a young element are
(nearly) identical, so the breakpoint position inside them is arbitrary; the default
5 bp tolerance absorbs left-normalisation of the VCF deletion (e.g. DEL9700 is 1 bp off).

Every deletion overlapping an intact LTR element is also classified and written to
overlapping_deletions.tsv:
  solo_LTR             internal + one LTR removed (the call above)
  whole_element_lost   deletion covers the whole element (both LTRs) plus flanking DNA
  partial              any other overlap (both cuts not in the two LTRs)

Family names: each solo-LTR element is extracted from J702 and compared by blastn with
the maizeTE library; the family with the highest summed bit score is reported.
Requires BLAST+ on PATH (module load BLAST+/2.14.1-gompi-2023a); without it the family
columns are left empty.

Inputs (defaults are the files used for the paper):
  J702_flip.fa.mod.EDTA.intact.gff3                                       EDTA intact annotation
  deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv       deletion validation table
  J702_flip.fa (+ .fai)                                                   J702 genome
  maizeTE02052020                                                         maizeTE library (fasta)
Validated deletion = length > 50 bp, J702 depth ratio >= 0.70, own_junction / j702_start /
j702_end all PASS (174 deletions).

Usage:
  module load BLAST+/2.14.1-gompi-2023a
  python3 screen.py --gff ... --deletions ... --genome ... --te-lib ... --outdir .
Outputs (in --outdir): solo_LTR_candidates.tsv, overlapping_deletions.tsv, summary.json
"""

import argparse
import csv
import json
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--gff", default="J702_flip.fa.mod.EDTA.intact.gff3")
ap.add_argument("--deletions", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
ap.add_argument("--genome", default="J702_flip.fa")
ap.add_argument("--te-lib", default="maizeTE02052020")
ap.add_argument("--outdir", default=".")
ap.add_argument("--tolerance", type=int, default=5, help="max bp a cut may lie outside an LTR (default 5)")
ap.add_argument("--min-length", type=int, default=50)
ap.add_argument("--min-depth-ratio", type=float, default=0.70)
args = ap.parse_args()
OUTDIR = Path(args.outdir)
OUTDIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- intact LTR elements
# GFF3 1-based inclusive -> 0-based half-open
parents, ltrs_by_parent = {}, defaultdict(list)
with open(args.gff) as handle:
    for line in handle:
        if line.startswith("##FASTA"):
            break
        if line.startswith("#"):
            continue
        col = line.rstrip("\n").split("\t")
        if len(col) != 9 or col[2] not in {"repeat_region", "long_terminal_repeat"}:
            continue
        attrs = dict(x.split("=", 1) for x in col[8].split(";") if "=" in x)
        if col[2] == "repeat_region":
            parents[attrs["ID"]] = attrs
        else:
            ltrs_by_parent[attrs["Parent"]].append((col[0], int(col[3]) - 1, int(col[4])))

elements_by_chrom = defaultdict(list)
for pid, ltrs in ltrs_by_parent.items():
    if len(ltrs) != 2:
        raise ValueError(f"{pid} has {len(ltrs)} LTRs, expected 2")
    (chrom, a, b), (chrom2, c, d) = sorted(ltrs, key=lambda x: x[1])
    if chrom != chrom2 or b > c:
        raise ValueError(f"invalid LTR pair for {pid}")
    elements_by_chrom[chrom].append((pid, a, b, c, d))

# ---------------------------------------------------------------- deletions
REQUIRED = ("own_junction_pass", "j702_start_pass", "j702_end_pass")
validated, overlaps, solo = 0, [], []
with open(args.deletions, newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        length, depth = int(row["length"]), float(row["j702_depth_ratio"])
        if length <= args.min_length or not depth >= args.min_depth_ratio:
            continue
        if any(row[c] != "PASS" for c in REQUIRED):
            continue
        validated += 1
        chrom, pos, end = row["chrom"], int(row["pos"]), int(row["end"])
        # VCF POS is the anchor base: deleted bases are POS+1..END, i.e. 0-based cuts POS and END
        if end - pos != length:
            raise ValueError(f"{row['sample']} {row['id']}: END - POS != length")
        for pid, a, b, c, d in elements_by_chrom[chrom]:
            if not (pos < d and end > a):
                continue
            left = max(a - pos, 0, pos - b)        # 0 when the cut is inside the left LTR
            right = max(c - end, 0, end - d)       # 0 when the cut is inside the right LTR
            if left <= args.tolerance and right <= args.tolerance:
                category = "solo_LTR"
            elif pos <= a and end >= d:
                category = "whole_element_lost"
            else:
                category = "partial"
            rec = dict(sample=row["sample"], id=row["id"], chrom=chrom, vcf_pos_1based=pos,
                       deleted_start_1based=pos + 1, deleted_end_1based=end, deletion_length=length,
                       element_id=pid, classification=parents[pid].get("classification", ""),
                       element_start_1based=a + 1, element_end_1based=d, element_length=d - a,
                       left_LTR_start_1based=a + 1, left_LTR_end_1based=b,
                       right_LTR_start_1based=c + 1, right_LTR_end_1based=d,
                       left_LTR_length=b - a, right_LTR_length=d - c,
                       breakpoint_distance_left_bp=left, breakpoint_distance_right_bp=right,
                       LTR_identity=parents[pid].get("ltr_identity", ""),
                       remaining_element_bp=(d - a) - (min(end, d) - max(pos, a)),
                       expected_solo_LTR_deletion_bp=(d - a) - (b - a),
                       depth_ratio=round(depth, 3), category=category)
            overlaps.append(rec)
            if category == "solo_LTR":
                solo.append(rec)


# ---------------------------------------------------------------- family names (blastn vs maizeTE)
def read_fai(path):
    return {f[0]: tuple(map(int, f[1:5])) for f in (l.split("\t") for l in open(path + ".fai"))}


def fetch(fh, fai, name, start, end):  # 1-based inclusive
    length, off, lb, lw = fai[name]
    s0, e0 = start - 1, min(end, length)
    a = off + (s0 // lb) * lw + s0 % lb
    b = off + ((e0 - 1) // lb) * lw + (e0 - 1) % lb + 1
    fh.seek(a)
    return fh.read(b - a).replace(b"\n", b"").replace(b"\r", b"").decode()


families = {}
if solo and shutil.which("blastn") and Path(args.te_lib).exists():
    fai = read_fai(args.genome)
    with tempfile.TemporaryDirectory() as tmp, open(args.genome, "rb") as gfh:
        q = Path(tmp) / "elements.fa"
        with q.open("w") as out:
            for r in {(r["element_id"], r["chrom"], r["element_start_1based"], r["element_end_1based"]) for r in solo}:
                out.write(f">{r[0]}\n{fetch(gfh, fai, r[1], r[2], r[3])}\n")
        res = subprocess.run(["blastn", "-query", str(q), "-subject", args.te_lib, "-evalue", "1e-20",
                              "-outfmt", "6 qseqid sseqid pident length bitscore"],
                             check=True, capture_output=True, text=True).stdout
    score = defaultdict(lambda: defaultdict(float))
    for line in res.splitlines():
        qid, sid, _, _, bits = line.split("\t")
        score[qid][sid] += float(bits)
    for qid, hits in score.items():
        ranked = sorted(hits, key=hits.get, reverse=True)
        families[qid] = (ranked[0], ranked[1] if len(ranked) > 1 else "")
else:
    print("NOTE: blastn not on PATH or --te-lib missing; family columns left empty "
          "(module load BLAST+/2.14.1-gompi-2023a)")

for r in solo:
    best, second = families.get(r["element_id"], ("", ""))
    r["family"] = best.split("_")[0] if best else ""          # e.g. CRM2, prem1, huck
    r["maizeTE_superfamily"] = best.split("#")[1] if "#" in best else ""   # e.g. LTR/Gypsy, LTR/CRM
    r["maizeTE_best_hit"], r["maizeTE_second_hit"] = best, second

# ---------------------------------------------------------------- write
SOLO_COLS = ["sample", "id", "chrom", "deleted_start_1based", "deleted_end_1based", "deletion_length",
             "expected_solo_LTR_deletion_bp", "element_id", "classification", "family", "maizeTE_superfamily", "maizeTE_best_hit",
             "maizeTE_second_hit", "element_start_1based", "element_end_1based", "element_length",
             "left_LTR_start_1based", "left_LTR_end_1based", "right_LTR_start_1based", "right_LTR_end_1based",
             "left_LTR_length", "right_LTR_length", "LTR_identity", "breakpoint_distance_left_bp",
             "breakpoint_distance_right_bp", "remaining_element_bp", "depth_ratio"]
OVL_COLS = [c for c in SOLO_COLS if c not in ("family", "maizeTE_superfamily", "maizeTE_best_hit", "maizeTE_second_hit")] + ["category"]
key = lambda r: (r["chrom"], r["deleted_start_1based"])
for name, rows, cols in (("solo_LTR_candidates.tsv", solo, SOLO_COLS),
                         ("overlapping_deletions.tsv", overlaps, OVL_COLS)):
    with (OUTDIR / name).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(rows, key=key))

cats = defaultdict(int)
for r in overlaps:
    cats[r["category"]] += 1
summary = {
    "breakpoint_tolerance_bp": args.tolerance,
    "intact_LTR_elements": len(ltrs_by_parent),
    "validated_deletions": validated,
    "deletions_overlapping_intact_LTR_elements": len({(r["sample"], r["id"]) for r in overlaps}),
    "overlap_categories": dict(sorted(cats.items())),
    "solo_LTR_deletions": len({(r["sample"], r["id"]) for r in solo}),
    "solo_LTR_exact_breakpoints": sum(r["breakpoint_distance_left_bp"] == 0 and r["breakpoint_distance_right_bp"] == 0 for r in solo),
    "solo_LTR_families": {f: sum(r["family"] == f for r in solo) for f in sorted({r["family"] for r in solo})},
}
(OUTDIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
for r in sorted(solo, key=key):
    print(f"{r['sample']:8s} {r['id']:9s} {r['chrom']}:{r['deleted_start_1based']:,}-{r['deleted_end_1based']:,} "
          f"{r['deletion_length']} bp  {r['classification']:12s} {r['family']:6s} "
          f"cut offsets {r['breakpoint_distance_left_bp']}/{r['breakpoint_distance_right_bp']}")
