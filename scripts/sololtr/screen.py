#!/usr/bin/env python3
"""Find solo LTRs formed in the MA lines: deletions (relative to J702) that remove the internal
region of an intact J702 LTR retrotransposon and leave one LTR behind.

Biology
-------
Recombination between the two LTRs of one element deletes the internal region and one LTR
equivalent. Because the two LTRs are near-identical, the crossover can happen anywhere inside
them: the product is a solo LTR built from the start of the left LTR and the end of the right
LTR (e.g. 153 bp of left + 1,524 bp of right). Hence:

  solo LTR  =  one deletion cut inside the LEFT LTR and the other inside the RIGHT LTR
               (anywhere inside; +/- --tolerance bp for breakpoint placement / VCF left-alignment)

The LTR sequence left behind (left part + right part) should equal about one LTR length; it is
reported (ltr_left_behind_bp, ltr_length_difference_bp) as a check, not used as a filter.
"Left" and "right" are genome orientation (J702 forward strand), not 5'/3' of the element.

Each cut of every deletion that overlaps an intact element is placed in one of five zones:
  left_flank | left_LTR | internal | right_LTR | right_flank
and the deletion is classified:
  solo_LTR            left_LTR  -> right_LTR
  whole_element_lost  left_flank -> right_flank (element removed inside a larger deletion)
  partial             anything else (zones are given in the table)

Inputs (defaults = file names in final_vcf/)
-------------------------------------------
  --gff        EDTA intact GFF3 for J702 (repeat_region + two long_terminal_repeat children)
  --deletions  deletion validation table (sample, id, chrom, pos, end, length, j702_depth_ratio,
               own_junction_pass, j702_start_pass, j702_end_pass)
  --genome     J702 fasta with .fai           (only for family names)
  --te-lib     maizeTE library fasta          (only for family names)
Validated deletion: length > 50 bp, depth ratio >= 0.70, all three junction checks PASS.
Family: blastn (e-value 1e-20) of the whole J702 element against --te-lib; the library entry with
the largest summed bit score. Needs BLAST+ on PATH; otherwise the family columns are empty.

Run (from final_vcf/)
---------------------
  module load BLAST+/2.14.1-gompi-2023a
  python3 screen.py --te-lib ../sv_detection_modified/sololtr/EDTA/database/maizeTE02052020 --outdir sololtr

Outputs (in --outdir)
---------------------
  solo_LTR_candidates.tsv     one row per solo LTR, with family and LTR pieces left behind
  overlapping_deletions.tsv   every deletion x intact-element overlap, with cut zones and class
  summary.json                counts
"""

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


# --------------------------------------------------------------------------- data
@dataclass
class Element:
    """Intact LTR element; 0-based half-open coordinates."""
    id: str
    chrom: str
    l_start: int   # left LTR
    l_end: int
    r_start: int   # right LTR
    r_end: int
    classification: str
    ltr_identity: str

    @property
    def start(self):
        return self.l_start

    @property
    def end(self):
        return self.r_end


@dataclass
class Deletion:
    """Deleted J702 bases are [cut1, cut2) in 0-based half-open coordinates."""
    sample: str
    id: str
    chrom: str
    cut1: int
    cut2: int
    depth_ratio: float

    @property
    def length(self):
        return self.cut2 - self.cut1


# --------------------------------------------------------------------------- input
def gff_attrs(field):
    return dict(x.split("=", 1) for x in field.strip().split(";") if "=" in x)


def read_elements(path):
    """Intact LTR elements from the EDTA intact GFF3, grouped by chromosome."""
    info, ltrs = {}, defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            at = gff_attrs(f[8])
            if f[2] == "repeat_region":
                info[at["ID"]] = at
            elif f[2] == "long_terminal_repeat":
                ltrs[at["Parent"]].append((f[0], int(f[3]) - 1, int(f[4])))
    by_chrom = defaultdict(list)
    for pid, pair in ltrs.items():
        if len(pair) != 2:
            sys.exit(f"{pid}: {len(pair)} LTRs, expected 2")
        (c1, a, b), (c2, c, d) = sorted(pair, key=lambda x: x[1])
        if c1 != c2 or b > c:
            sys.exit(f"{pid}: invalid LTR pair")
        at = info.get(pid, {})
        by_chrom[c1].append(Element(pid, c1, a, b, c, d, at.get("classification", ""), at.get("ltr_identity", "")))
    return by_chrom


def read_deletions(path, min_len, min_depth):
    """Validated deletions. VCF POS is the anchor base, so the 0-based cuts are POS and END."""
    keep = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            length, depth = int(r["length"]), float(r["j702_depth_ratio"])
            if length <= min_len or not depth >= min_depth:
                continue
            if any(r[k] != "PASS" for k in ("own_junction_pass", "j702_start_pass", "j702_end_pass")):
                continue
            pos, end = int(r["pos"]), int(r["end"])
            if end - pos != length:
                sys.exit(f"{r['sample']} {r['id']}: END - POS != length")
            keep.append(Deletion(r["sample"], r["id"], r["chrom"], pos, end, depth))
    return keep


# --------------------------------------------------------------------------- geometry
def zone(cut, e, tol):
    """Where a cut (0-based boundary) falls in an element; LTR zones are widened by tol bp."""
    if e.l_start - tol <= cut <= e.l_end + tol:
        return "left_LTR"
    if e.r_start - tol <= cut <= e.r_end + tol:
        return "right_LTR"
    if cut < e.l_start:
        return "left_flank"
    if cut > e.r_end:
        return "right_flank"
    return "internal"


def classify(d, e, tol):
    z1, z2 = zone(d.cut1, e, tol), zone(d.cut2, e, tol)
    if z1 == "left_LTR" and z2 == "right_LTR":
        cls = "solo_LTR"
    elif z1 == "left_flank" and z2 == "right_flank":
        cls = "whole_element_lost"
    else:
        cls = "partial"
    clamp = lambda x, lo, hi: min(max(x, lo), hi)
    left_kept = clamp(d.cut1, e.l_start, e.l_end) - e.l_start     # start of the left LTR that remains
    right_kept = e.r_end - clamp(d.cut2, e.r_start, e.r_end)      # end of the right LTR that remains
    ltr_len = ((e.l_end - e.l_start) + (e.r_end - e.r_start)) / 2
    return dict(
        sample=d.sample, id=d.id, chrom=d.chrom,
        deleted_start_1based=d.cut1 + 1, deleted_end_1based=d.cut2, deletion_length=d.length,
        element_id=e.id, classification=e.classification, LTR_identity=e.ltr_identity,
        element_start_1based=e.start + 1, element_end_1based=e.end, element_length=e.end - e.start,
        left_LTR_1based=f"{e.l_start + 1}-{e.l_end}", right_LTR_1based=f"{e.r_start + 1}-{e.r_end}",
        left_LTR_length=e.l_end - e.l_start, right_LTR_length=e.r_end - e.r_start,
        cut1_zone=z1, cut2_zone=z2,
        cut1_offset_in_left_LTR=d.cut1 - e.l_start, cut2_offset_in_right_LTR=d.cut2 - e.r_start,
        ltr_left_part_kept_bp=left_kept, ltr_right_part_kept_bp=right_kept,
        ltr_left_behind_bp=left_kept + right_kept,
        ltr_length_difference_bp=round(left_kept + right_kept - ltr_len),
        depth_ratio=round(d.depth_ratio, 3), category=cls)


# --------------------------------------------------------------------------- families
class Fasta:
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {f[0]: tuple(map(int, f[1:5])) for f in (l.split("\t") for l in open(f"{path}.fai"))}

    def fetch(self, name, start0, end0):
        length, off, lb, lw = self.idx[name]
        end0 = min(end0, length)
        a = off + (start0 // lb) * lw + start0 % lb
        b = off + ((end0 - 1) // lb) * lw + (end0 - 1) % lb + 1
        self.fh.seek(a)
        return self.fh.read(b - a).replace(b"\n", b"").replace(b"\r", b"").decode()


def assign_families(elements, genome, te_lib):
    """element_id -> (best library hit, second hit) by summed blastn bit score."""
    if not elements:
        return {}
    if not shutil.which("blastn") or not Path(te_lib).exists() or not Path(genome).exists():
        print("NOTE: blastn, --te-lib or --genome missing; family columns left empty "
              "(module load BLAST+/2.14.1-gompi-2023a)", file=sys.stderr)
        return {}
    fa = Fasta(genome)
    with tempfile.TemporaryDirectory() as tmp:
        q = Path(tmp) / "elements.fa"
        q.write_text("".join(f">{e.id}\n{fa.fetch(e.chrom, e.start, e.end)}\n" for e in elements))
        out = subprocess.run(["blastn", "-query", str(q), "-subject", te_lib, "-evalue", "1e-20",
                              "-outfmt", "6 qseqid sseqid bitscore"],
                             check=True, capture_output=True, text=True).stdout
    score = defaultdict(Counter)
    for line in out.splitlines():
        qid, sid, bits = line.split("\t")
        score[qid][sid] += float(bits)
    return {qid: tuple((h + ["", ""])[:2]) for qid, s in score.items() for h in [[x for x, _ in s.most_common(2)]]}


# --------------------------------------------------------------------------- main
def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gff", default="J702_flip.fa.mod.EDTA.intact.gff3")
    ap.add_argument("--deletions", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--genome", default="J702_flip.fa")
    ap.add_argument("--te-lib", default="maizeTE02052020")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--tolerance", type=int, default=5,
                    help="bp a cut may lie outside an LTR and still count as in it (default 5)")
    ap.add_argument("--min-length", type=int, default=50)
    ap.add_argument("--min-depth-ratio", type=float, default=0.70)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    elements = read_elements(a.gff)
    deletions = read_deletions(a.deletions, a.min_length, a.min_depth_ratio)

    rows = [classify(d, e, a.tolerance)
            for d in deletions for e in elements.get(d.chrom, [])
            if d.cut1 < e.end and d.cut2 > e.start]
    rows.sort(key=lambda r: (r["chrom"], r["deleted_start_1based"]))
    solo = [r for r in rows if r["category"] == "solo_LTR"]

    solo_elements = {r["element_id"]: e for r in solo for e in elements[r["chrom"]] if e.id == r["element_id"]}
    fams = assign_families(list(solo_elements.values()), a.genome, a.te_lib)
    for r in solo:
        best, second = fams.get(r["element_id"], ("", ""))
        r["family"] = best.split("_")[0] if best else ""                # e.g. CRM2, prem1, huck
        r["superfamily"] = best.split("#", 1)[1] if "#" in best else ""  # e.g. LTR/Gypsy
        r["maizeTE_best_hit"], r["maizeTE_second_hit"] = best, second

    base = ["sample", "id", "chrom", "deleted_start_1based", "deleted_end_1based", "deletion_length",
            "element_id", "classification"]
    geom = ["element_start_1based", "element_end_1based", "element_length", "left_LTR_1based",
            "right_LTR_1based", "left_LTR_length", "right_LTR_length", "LTR_identity", "cut1_zone",
            "cut2_zone", "cut1_offset_in_left_LTR", "cut2_offset_in_right_LTR"]
    kept = ["ltr_left_part_kept_bp", "ltr_right_part_kept_bp", "ltr_left_behind_bp", "ltr_length_difference_bp"]
    write_tsv(out / "solo_LTR_candidates.tsv", solo,
              base + ["family", "superfamily", "maizeTE_best_hit", "maizeTE_second_hit"] + geom + kept + ["depth_ratio"])
    write_tsv(out / "overlapping_deletions.tsv", rows, base + geom + ["depth_ratio", "category"])

    summary = {
        "breakpoint_tolerance_bp": a.tolerance,
        "intact_LTR_elements": sum(map(len, elements.values())),
        "validated_deletions": len(deletions),
        "deletions_overlapping_intact_LTR_elements": len({(r["sample"], r["id"]) for r in rows}),
        "overlap_categories": dict(sorted(Counter(r["category"] for r in rows).items())),
        "solo_LTR_deletions": len({(r["sample"], r["id"]) for r in solo}),
        "solo_LTR_cuts_inside_both_LTRs": sum(r["ltr_left_part_kept_bp"] > 0 and r["ltr_right_part_kept_bp"] > 0 for r in solo),
        "solo_LTR_per_line": dict(sorted(Counter(r["sample"] for r in solo).items())),
        "solo_LTR_families": dict(sorted(Counter(r["family"] for r in solo).items())),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"\n{'line':8s} {'SV':9s} {'J702 deletion':32s} {'bp':>6s}  {'family':7s} LTR left behind (left + right part)")
    for r in solo:
        loc = f"{r['chrom'].replace('_RagTag', '')}:{r['deleted_start_1based']:,}-{r['deleted_end_1based']:,}"
        print(f"{r['sample']:8s} {r['id']:9s} {loc:32s} {r['deletion_length']:6d}  {r['family']:7s} "
              f"{r['ltr_left_behind_bp']} = {r['ltr_left_part_kept_bp']} + {r['ltr_right_part_kept_bp']} "
              f"(LTR {r['left_LTR_length']}/{r['right_LTR_length']})")


if __name__ == "__main__":
    main()
