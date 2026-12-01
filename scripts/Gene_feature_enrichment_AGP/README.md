# Enrichment of private mutations in gene features (J702, AGP gaps excluded)

Makes `j702_AGP_enrichment_single_chart_clear_numbers.{png,pdf,svg}` (about 6.0 x 2.5 in). The figure shows
fold enrichment (observed / expected) of private SNVs, indels (1-50 bp), validated SVs (>50 bp) and active TE
insertions in CDS, UTR, intron and intergenic sequence of J702 chromosomes 1-10.
- Bars: pooled observed / expected.
- Dots: the five MA lines.
- Error bars: 95% t CI of the line mean.
- `*`: BH q < 0.05 across 16 tests.

Full methods, results and the figure legend are in `METHODS_and_legend.txt`.

## Scripts
1. `14-proportion.sh` builds the feature BEDs from `J702.liftoff.gff3` with bedtools:
   `CDS.bed`, `UTR.bed` (UTR minus CDS), `intron.bed` (genes minus exons) and `intergenic.bed` (complement of genes).
2. `01-run_agp_gap_excluded_permutation.py` runs the null model. It uses 10,000 random placements per mutation
   on its own chromosome, with the same MA line and length, outside RagTag AGP U gaps. The gaps are embedded in
   the script.
   ```bash
   python 01-run_agp_gap_excluded_permutation.py --input-dir . --permutations 10000 --seed 20261117
   ```
   Outputs:
   - `j702_AGP_gap_excluded_permutation_results.tsv` (pooled; p and BH q)
   - `j702_AGP_gap_excluded_individual_enrichments.tsv` (per line)
   - `j702_AGP_gap_overlapping_observed_variants.tsv` (empty: no observed mutation overlaps a gap)
3. `02-enrichment_plot.py` draws the figure from the two tables. Keep them in the same folder.
   ```bash
   python 02-enrichment_plot.py
   ```

Needs Python 3.10 (numpy, pandas, scipy, statsmodels, matplotlib) and bedtools.

## Inputs (in `--input-dir`)
- `private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz`, `private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz`
  (also in `../Enrichment_figure/Upload/`)
- `insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv`, `deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv`
- `active_TE_J702_reference_insertion_sites.tsv`
- `CDS.bed`, `UTR.bed`, `intron.bed`, `intergenic.bed`

`figures/` has the figure and both result tables.
