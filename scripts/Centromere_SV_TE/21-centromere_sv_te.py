#!/usr/bin/env python3
"""Validated SVs inside tentative J702 centromeres: which repeat each one is,
and whether the centromeres show net repeat gain or loss.

Inputs (defaults are relative to final_vcf/):
  centromere BED      permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic/centromere.bed
  SV VCF              syri.private.500kb.filtered.snps_indels.merged.vcf.gz
  validation tables   insertion_/deletion_validation_*.tsv (junction checks PASS, depth ratio >= 0.70,
                      same rule as plot_indel_sv_size_knob_cen.py)
  maizeTE library     maizeTE02052020 (blastn, E <= 1e-10)
  J702 EDTA intact    for LTR coordinates of the host element (solo-LTR test)

Outputs:
  centromere_validated_SV_TE_table.tsv   one row per SV with family, class, repeat units, interpretation
  centromere_repeat_gain_loss.tsv        bp / units gained vs lost per repeat type

Run (needs BLAST+ in the same shell):
  module load BLAST+ && python 21-centromere_sv_te.py
"""
import argparse, csv, gzip, os, subprocess, tempfile
from collections import defaultdict

CENTC_UNIT = 156  # CentC monomer length in maizeTE02052020


def load_bed(p):
    d = defaultdict(list)
    for l in open(p):
        x = l.split()
        d[x[0]].append((int(x[1]), int(x[2])))
    return d


def validated(ins_tsv, del_tsv, min_ratio):
    """Same rule as plot_j702_variant_ideogram.validated_sv_keys: junction checks PASS and depth ratio >= min_ratio."""
    keep = set()
    for path, kind in ((ins_tsv, "INS"), (del_tsv, "DEL")):
        for r in csv.DictReader(open(path), delimiter="\t"):
            try:
                if kind == "INS":
                    ratio = float(r["own_depth_ratio"]); checks = [r["own_start_pass"], r["own_end_pass"], r["j702_junction_pass"]]
                else:
                    ratio = float(r["j702_depth_ratio"]); checks = [r["own_junction_pass"], r["j702_start_pass"], r["j702_end_pass"]]
            except (KeyError, ValueError):
                continue
            if ratio >= min_ratio and all(c.upper() == "PASS" for c in checks):
                keep.add((r["sample"], r["chrom"], r["pos"], r["id"]))
    return keep


def intact_ltrs(gff):
    """element (chrom, start, end, strand) -> LTR length, keyed by repeat_region parent."""
    el, ltr = {}, defaultdict(list)
    for l in open(gff):
        if l[0] == "#":
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "long_terminal_repeat":
            ltr[a.get("Parent")].append(int(f[4]) - int(f[3]) + 1)
        elif f[2].endswith("retrotransposon") and "Parent" in a:
            el[a["Parent"]] = (f[0], int(f[3]), int(f[4]))
    return [(c, s, e, max(ltr[p]) if ltr[p] else 0) for p, (c, s, e) in el.items()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cen", default="permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic/centromere.bed")
    ap.add_argument("--vcf", default="syri.private.500kb.filtered.snps_indels.merged.vcf.gz")
    ap.add_argument("--ins-val", default="insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--del-val", default="deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv")
    ap.add_argument("--lib", default="/scratch/ak18787/B73_project/edta_t2t/EDTA_scaffold_lib_B73D10_re_v2/maizeTE02052020.fa")
    ap.add_argument("--intact", default="J702_flip.fa.mod.EDTA.intact.gff3")
    ap.add_argument("--min-size", type=int, default=50)
    ap.add_argument("--out", default="centromere_validated_SV_TE_table.tsv")
    ap.add_argument("--out-summary", default="centromere_repeat_gain_loss.tsv")
    a = ap.parse_args()

    cen = load_bed(a.cen)
    val = validated(a.ins_val, a.del_val, 0.70)
    samples = None
    svs = []
    for l in gzip.open(a.vcf, "rt"):
        if l.startswith("#CHROM"):
            samples = l.rstrip("\n").split("\t")[9:]
            continue
        if l[0] == "#":
            continue
        f = l.rstrip("\n").split("\t")
        ref, alt = f[3], f[4]
        typ = "INS" if len(alt) > len(ref) else "DEL"
        seq = alt[1:] if typ == "INS" else ref[1:]
        if len(seq) < a.min_size:
            continue
        pos = int(f[1])
        if not any(s <= pos < e for s, e in cen.get(f[0], [])):
            continue
        for s, g in zip(samples, f[9:]):
            if g.split(":")[0] not in (".", "0") and (s, f[0], f[1], f[2]) in val:
                svs.append(dict(line=s, chrom=f[0], pos=pos, id=f[2], type=typ, size=len(seq), seq=seq))

    # blastn vs maizeTE
    hits = defaultdict(list)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        for v in svs:
            q.write(">%s\n%s\n" % (v["id"], v["seq"]))
    out = subprocess.run(["blastn", "-query", q.name, "-subject", a.lib, "-evalue", "1e-10",
                          "-outfmt", "6 qseqid sseqid pident length qstart qend bitscore"],
                         check=True, capture_output=True, text=True).stdout
    os.unlink(q.name)
    for l in out.splitlines():
        qid, sid, pid, ln, qs, qe, bs = l.split("\t")
        hits[qid].append((sid, float(pid), int(qs), int(qe), float(bs)))

    elements = intact_ltrs(a.intact)
    rows = []
    for v in svs:
        h = hits.get(v["id"], [])
        fam = defaultdict(lambda: [set(), 0.0])  # family -> covered positions, best identity
        for sid, pid, qs, qe, bs in h:
            name = sid.split("#")[0]
            name = "CentC" if name == "CentC" else name.split("_")[0]
            fam[name][0].update(range(min(qs, qe), max(qs, qe) + 1))
            fam[name][1] = max(fam[name][1], pid)
        if fam:
            best = max(fam, key=lambda k: len(fam[k][0]))
            cov = len(fam[best][0]) / v["size"]
            cls = next(s.split("#")[1] for s, *_ in h if s.split("#")[0].split("_")[0] == best or s.startswith(best))
            ident = fam[best][1]
        else:
            best, cov, cls, ident = "none", 0.0, "unknown", 0.0
        units, interp = "", ""
        if best == "CentC":
            n = len(fam[best][0]) / CENTC_UNIT
            units = "%.1f" % n
            interp = "CentC array %s (~%.0f monomers)" % ("expansion" if v["type"] == "INS" else "contraction", max(n, 1))
            rtype = "CentC satellite"
        elif "LTR" in cls or "CRM" in cls:
            rtype = "LTR retrotransposon"
            interp = "%s sequence %s" % (best, "gained" if v["type"] == "INS" else "lost")
            if v["type"] == "DEL":
                for c, s, e, L in elements:
                    if c == v["chrom"] and s - 5 <= v["pos"] + 1 <= e and abs((e - s + 1) - L - v["size"]) <= 5:
                        interp = "solo-LTR formation: %d = %d element - %d LTR" % (v["size"], e - s + 1, L)
                        units = "1 element"
        else:
            rtype = "unknown"
            interp = "insertion of unknown origin" if v["type"] == "INS" else "deletion of unannotated sequence"
        rows.append([v["line"], v["chrom"].replace("_RagTag", ""), v["pos"], v["id"], v["type"], v["size"],
                     best, cls, rtype, "%.2f" % cov, "%.1f" % ident, units, interp])

    rows.sort(key=lambda r: (int(r[1][3:]), r[2]))
    hdr = ["MA_line", "chrom", "pos_J702", "SyRI_id", "type", "size_bp", "maizeTE_family", "maizeTE_class",
           "repeat_type", "fraction_covered", "best_identity_pct", "repeat_units", "interpretation"]
    with open(a.out, "w") as o:
        o.write("\t".join(hdr) + "\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")

    # gain vs loss per repeat type
    agg = defaultdict(lambda: {"INS": [0, 0, 0.0], "DEL": [0, 0, 0.0]})
    for r in rows:
        t = agg[r[8]][r[4]]
        t[0] += 1
        t[1] += r[5]
        t[2] += float(r[11]) if r[11] and r[11][0].isdigit() and "element" not in r[11] else (1 if "element" in r[11] else 0)
    with open(a.out_summary, "w") as o:
        o.write("repeat_type\tn_gain_INS\tbp_gained\tunits_gained\tn_loss_DEL\tbp_lost\tunits_lost\tnet_bp\tunit\n")
        tot = [0, 0, 0, 0]
        for k in ("CentC satellite", "LTR retrotransposon", "unknown"):
            if k not in agg:
                continue
            g, l = agg[k]["INS"], agg[k]["DEL"]
            unit = "CentC monomers (156 bp)" if k.startswith("CentC") else ("whole elements -> solo LTR" if k.startswith("LTR") else "")
            o.write("%s\t%d\t%d\t%.1f\t%d\t%d\t%.1f\t%+d\t%s\n" % (k, g[0], g[1], g[2], l[0], l[1], l[2], g[1] - l[1], unit))
            tot = [tot[0] + g[0], tot[1] + g[1], tot[2] + l[0], tot[3] + l[1]]
        o.write("all\t%d\t%d\t\t%d\t%d\t\t%+d\t\n" % (tot[0], tot[1], tot[2], tot[3], tot[1] - tot[3]))
    print(open(a.out).read())
    print(open(a.out_summary).read())


if __name__ == "__main__":
    main()
