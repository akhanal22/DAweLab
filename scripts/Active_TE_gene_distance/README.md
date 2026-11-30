# Active TE insertions: distance to the nearest gene

Makes `j702_active_TE_gene_distance.{png,pdf,svg}`. Each private active TE insertion (n = 255) is placed on a
strand-aware axis around its nearest Liftoff gene (gene body, or 5 kb bins up to 100 kb upstream/downstream).
The observed counts are compared with 10,000 random placements on the same chromosomes, excluding AGP gaps.
Full methods, results and the figure legend are in `METHODS_and_legend.txt`.

## Scripts
- `04-active_te_gene_distance.py`: main script
- `01-run_agp_gap_excluded_permutation.py`: imported by 04 (chromosome lengths, AGP gaps, event loader). Keep it in the same folder.

## Run
```bash
python 04-active_te_gene_distance.py --input-dir . --gene-gff J702.liftoff.gff3 \
    --window-kb 100 --bin-kb 5 --permutations 10000 --seed 20261119
```
Needs Python 3.10 (numpy, pandas, matplotlib).

## Inputs
- `active_TE_J702_reference_insertion_sites.tsv` (MA_line, chrom, J702_insertion_POS_1based, TE_insertion_ID)
- `J702.liftoff.gff3`
- `01-...py` also opens the SNV/indel VCFs and SV validation tables listed in
  `../Region_enrichment_allchr_knob_genic/README.md`, so those must be in `--input-dir` too.

## Outputs
- `.insertions.tsv`: signed distance and bin for each insertion
- `.bins.tsv`: observed vs null for each bin, fold, one- and two-sided p
- `.summary.tsv`: gene body, ±0-5 kb, ±0-100 kb, >100 kb
