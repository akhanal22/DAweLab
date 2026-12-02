# knob180 indel and SV sizes: observed vs random expectation

**Publication figure (2026-12-02): `figures/knob180_indel_SV_sizes_with_expected_units_linlog.{png,pdf,svg}`**
- Top: knob180 indels and validated SVs vs the random expectation. x axis linear 1-50 bp (indels, one bin
  per bp) and log above 50 bp (SVs, doubling bins 51-100 ... 3.2-6.4 kb); the dashed expected line uses
  the same bins. SV bars are as wide as the bottom-panel bars.
- Bottom: SVs per knob180 repeat-unit equivalent.
- Random placement is on each call's OWN chromosome (same rule as the AGP enrichment chart and the
  gene-distance null); `--genome-wide` gives the old anywhere-on-chr1-10 placement. Indels 21 vs 119.8
  expected, SVs 32 vs 14.7.
- Methods, results and legend: `METHODS_and_legend.txt`.
- Alternative with equal-width slots for every bin: `figures/knob180_indel_SV_sizes_with_expected_units_equalbins.*`
  (`--equal-slots <.eqbins.tsv>` instead of `--bin-svs`).

```bash
python plot_knob_size_expected.py --shuffles 10000 --seed 20261130 \
    --run-dir permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic \
    --out knob/knob180_indel_SV_sizes_expected_samechrom          # ~40 s; .tsv, .fine.tsv, .eqbins.tsv
python plot_knob_cen_size_exact.py --layout knob --bin-svs \
    --expected knob/knob180_indel_SV_sizes_expected_samechrom.fine.tsv \
    --units-table permutation/j702_knob180_SV_breakpoints_ownanno_TABLE.tsv \
    --out knob/knob180_indel_SV_sizes_with_expected_units_linlog
```

## Previous versions (2026-12-01, genome-wide placement, exact-size bars)
The sections below describe the earlier figures (`knob180_indel_SV_sizes_with_expected_units.*`,
`knob180_SV_size_units.*`). Their methods text is in git history / `METHODS_and_legend_SV_only.txt`.

Earlier figure: `knob180_indel_SV_sizes_with_expected_units.{png,pdf,svg}` (indels + SVs on top,
repeat units below; no heading, tight margins; command under "Run" below; text in `METHODS_and_legend.txt`).

Alternative (validated SVs only): `knob180_SV_size_units.{png,pdf,svg}`, made by
`plot_knob180_sv_size_units.py` from the saved tables (run the two commands below first):
(a) SV size with the random expectation per doubling size bin and asterisks (p < 0.05);
(b) SVs per knob180 repeat-unit equivalent, deletions and insertions stacked.
Methods/results/legend: `METHODS_and_legend_SV_only.txt`.
```bash
python plot_knob180_sv_size_units.py \
    --variants knob/knob180_indel_SV_sizes_with_expected.variants.tsv \
    --expected knob/knob180_indel_SV_sizes_expected.fine.tsv \
    --units permutation/j702_knob180_SV_breakpoints_ownanno_TABLE.tsv --out knob/knob180_SV_size_units
```

## Indel + SV version

Makes `knob180_indel_SV_sizes_with_expected_units.{png,pdf,svg}`: top panel as below, bottom panel = number of
knob180 SVs per knob180 repeat-unit equivalent (SV length / local unit length, from the breakpoint table of
`permutation/10-knob180_sv_breakpoints.py`, deletions and insertions stacked). Without `--units-table` the script
makes the top panel alone (`knob180_indel_SV_sizes_with_expected.*`). The top panel shows private DeepVariant indels (1-50 bp) and
validated SyRI SVs (>50 bp) that overlap knob180 repeats, one bar per exact size (x linear to 50 bp and log above;
y log). The dashed line is the mean of 10,000 random placements of all calls (same MA line, type and size), outside
AGP gaps and SyRI 500 kb bad bins. Asterisks mark bins with observed calls and two-sided empirical p < 0.05.
Full methods, results and the figure legend are in `METHODS_and_legend.txt`.

## Scripts
- `plot_knob_size_expected.py`: Monte Carlo expectation. Writes `knob180_indel_SV_sizes_expected.tsv` (coarse
  size bins) and `.fine.tsv` (1 bp bins to 50 bp, doubling bins above; used by the figure). It also draws a
  coarse-bin summary figure (`knob180_indel_SV_sizes_expected.{png,pdf,svg}`).
- `plot_knob_cen_size_exact.py`: exact-size figure. Add `--expected <fine.tsv>` for the dashed line and asterisks.
  Without `--expected` it makes the original figure (`--layout knob`) or the knob180 + centromere figure.
- `plot_j702_variant_ideogram.py`: imported by both (chromosome names, VCF reader, SV validation rule). Keep it in
  the same folder.

## Run
```bash
python plot_knob_size_expected.py --shuffles 10000 --seed 20261130 \
    --run-dir permutation/perline_badbin_knob_allchr_genomewide_pieces1Mb_genic \
    --genome-wide --out knob/knob180_indel_SV_sizes_expected                  # ~20 s
python plot_knob_cen_size_exact.py --layout knob \
    --expected knob/knob180_indel_SV_sizes_expected.fine.tsv \
    --units-table permutation/j702_knob180_SV_breakpoints_ownanno_TABLE.tsv \
    --out knob/knob180_indel_SV_sizes_with_expected_units
```
Needs Python 3 (numpy, matplotlib).

## Inputs
- `private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz` (DeepVariant private indels)
- `syri.after_tri_1_50.vcf.gz` (SyRI SVs)
- `insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv`,
  `deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv` (SV validation; depth ratio >= 0.70 + all PASS)
- `J702_flip.fa.mod.EDTA.TEanno.gff3` (knob180 = `Name=knob180`)
- `<run-dir>/genome.txt` and `<run-dir>/<line>/excluded_gaps_badbins.bed` from the 09 run in
  `../Region_enrichment_allchr_knob_genic`
- `j702_knob180_SV_breakpoints_ownanno_TABLE.tsv` (bottom panel; copy in `figures/`)
- `plot_knob_cen_size_exact.py` (no `--layout knob`) also reads `<run-dir>/centromere.bed`

## Outputs
- `.tsv` / `.fine.tsv`: observed, expected mean, 95% interval, two-sided p per size bin
- `.variants.tsv`: the 53 knob180 calls (21 indels, 32 SVs) with line, position, type and size

`figures/` has the figure and both tables.
