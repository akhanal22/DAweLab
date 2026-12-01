# Active TE insertions: distance to the nearest gene

Makes `j702_active_TE_gene_distance_by_family.{png,pdf,svg}` (bars stacked by TE family; default) or
`j702_active_TE_gene_distance.{png,pdf,svg}` (bars coloured upstream / gene / downstream, `--color-by position`). Each private active TE insertion (n = 255) is placed on a
strand-aware axis around its nearest Liftoff gene (gene body, or 5 kb bins up to 100 kb upstream/downstream).
The observed counts are compared with 10,000 random placements on the same chromosomes, excluding AGP gaps.
Full methods, results and the figure legend are in `METHODS_and_legend.txt`.

## Scripts
- `04-active_te_gene_distance.py`: main script
- `01-run_agp_gap_excluded_permutation.py`: imported by 04 (chromosome lengths, AGP gaps, event loader). Keep it in the same folder.

## Run
```bash
python 04-active_te_gene_distance.py --input-dir . --gene-gff J702.liftoff.gff3 \
    --window-kb 100 --bin-kb 5 --permutations 10000 --seed 20261119 \
    --te-results-dir ..        # folder holding <line>_TE_results/combined_matches.csv
# redraw only (no permutations), from the saved .bins.tsv / .insertions.tsv:
python 04-active_te_gene_distance.py --plot-only                      # by TE family
python 04-active_te_gene_distance.py --plot-only --color-by position  # original colours
```
Bars are stacked by named TE family (compact single-panel figure, about 4.1 x 1.9 in):
DTM_Zm00796 (Mutator), DTH_ZM00358 (PIF/Harbinger), PIF/Harbinger other (7 families), DTA_ZM00039 and
DTA_ZM00243 (hAT), hAT other (3 families), RLC_giepum and RLC_nowuv (Copia), RLG_prem1 (Gypsy).
The random expectation is for all insertions together.

LTR family names: EDTA gives intact LTRs only coordinate names, so the 13 LTR insertions were
extracted from the MA assemblies (`samtools faidx`) and searched against maizeTE02052020 with
`blastn -evalue 1e-20 -outfmt "6 qseqid sseqid pident length qlen slen bitscore"`; the family is the
library entry with the highest summed bit score. Results are in `LTR_family/`
(`j702_active_TE_LTR_families.tsv` is read by the script; keep it next to the script).
Needs Python 3.10 (numpy, pandas, matplotlib).

## Inputs
- `active_TE_J702_reference_insertion_sites.tsv` (MA_line, chrom, J702_insertion_POS_1based, TE_insertion_ID)
- `J702.liftoff.gff3`
- `<line>_TE_results/combined_matches.csv` for B73D1, B73D2, B73D4, B73D7c1, B73D10 (TE family; first
  qualifying match per insertion)
- `01-...py` also opens the SNV/indel VCFs and SV validation tables listed in
  `../Region_enrichment_allchr_knob_genic/README.md`, so those must be in `--input-dir` too.

## Outputs
- `.insertions.tsv`: signed distance, bin, TE superfamily, family and family class for each insertion
- `.bins.tsv`: observed vs null for each bin, fold, one- and two-sided p
- `.summary.tsv`: gene body, ±0-5 kb, ±0-100 kb, >100 kb

`figures/` has the current figure (by family) and the insertions / bins / summary tables.
