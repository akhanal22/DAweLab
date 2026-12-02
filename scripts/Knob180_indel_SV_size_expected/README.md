# knob180 indel and SV sizes: observed vs random expectation

**Figure: `figures/knob180_indel_SV_sizes_with_expected_units_linlog.{png,pdf,svg}`**
- Top: private indels (blue, 1-50 bp) and validated SVs (orange, >50 bp) that overlap knob180 repeats in the
  five MA lines, with the random expectation (dashed). x axis linear 1-50 bp (one bin per bp) and log above
  50 bp (doubling bins 51-100, 101-200, 201-400, 401-800, 801-1,600, 1,601-3,200, 3,201-6,400 bp); observed
  and expected use the same bins. Asterisks = bins with observed calls and two-sided empirical p < 0.05.
- Bottom: the 32 knob180 SVs by length in knob180 repeat units (deletions and insertions stacked).
- Random expectation: 10,000 placements of all calls on their OWN chromosome (same MA line, type and size),
  outside AGP gaps and that line's SyRI 500 kb bad bins. Indels 21 observed vs 119.8 expected; SVs 32 vs 14.7.
- Methods, results and figure legend: `METHODS_and_legend.txt`.

## Run
```bash
python plot_knob_size_expected.py --shuffles 10000 --seed 20261130 \
    --run-dir permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic \
    --out knob/knob180_indel_SV_sizes_expected_samechrom          # ~40 s
python plot_knob_cen_size_exact.py --layout knob --bin-svs \
    --expected knob/knob180_indel_SV_sizes_expected_samechrom.fine.tsv \
    --units-table permutation/j702_knob180_SV_breakpoints_ownanno_TABLE.tsv \
    --out knob/knob180_indel_SV_sizes_with_expected_units_linlog
```
Needs Python 3 (numpy, matplotlib).

## Scripts
- `plot_knob_size_expected.py`: Monte Carlo expectation (own-chromosome placement by default). Writes
  `<out>.fine.tsv` (the bins used in the figure: observed, expected mean, 95% interval, two-sided p) and
  `<out>.tsv` (coarse bins + indel/SV totals).
- `plot_knob_cen_size_exact.py`: draws the figure (`--layout knob --bin-svs --expected ... --units-table ...`).
- `plot_j702_variant_ideogram.py`: imported by both (chromosome names, VCF reader, SV validation rule); keep it
  in the same folder.

## Inputs
- `private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz` (DeepVariant private indels)
- `syri.after_tri_1_50.vcf.gz` (SyRI SVs)
- `insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv`,
  `deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv` (SV validation; depth ratio >= 0.70 + all PASS)
- `J702_flip.fa.mod.EDTA.TEanno.gff3` (knob180 = `Name=knob180`)
- `<run-dir>/genome.txt` and `<run-dir>/<line>/excluded_gaps_badbins.bed` from the 09 run in
  `../Region_enrichment_allchr_knob_genic`
- `j702_knob180_SV_breakpoints_ownanno_TABLE.tsv` (bottom panel; copy in `figures/`)

## figures/
- the figure (`.png/.pdf/.svg`) and `.variants.tsv` (the 53 knob180 calls: 21 indels, 32 SVs)
- `knob180_indel_SV_sizes_expected_samechrom.fine.tsv` / `.tsv` (expectation tables)
- `j702_knob180_SV_breakpoints_ownanno_TABLE.tsv` (repeat units)
