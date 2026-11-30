# Mutation density in knob180 (all chr), centromeres, CDS, UTR, intron and intergenic regions

Compares observed SNV, indel (1-50 bp) and validated SV (>50 bp) density (events per Mb per MA line) with
1,000 genome-wide `bedtools shuffle` replicates. Each MA line is handled separately, with its own SyRI 500 kb
bad bins. Knob180 blocks are cut into pieces of at most 1 Mb **for shuffling only**, so the largest blocks
(up to 26.3 Mb) can still be placed near chromosome ends.

There are two versions of the figure. They differ only in how SVs are counted:

| figure (in `figures/`) | SV counting | run script | methods / results / legend |
|---|---|---|---|
| `..._pieces1Mb_genic.density` | each SV at its midpoint | `09-run_perline_genomewide_allchr_genic_pieces1Mb.sh` | `METHODS_and_legend.txt` |
| `..._pieces1Mb_genic_svfrac.density` | each SV split between regions by the fraction of its span in each (no midpoint) | `09-run_perline_genomewide_allchr_genic_svfrac_pieces1Mb.sh` | `METHODS_and_legend_SVfraction.txt` |

`09-run_perline_genomewide_allchr_genic.sh` is the earlier version that shuffled whole knob180 blocks (no 1 Mb pieces).

## Scripts (keep them all in one folder; each imports the one before it)
| file | role |
|---|---|
| `01-run_agp_gap_excluded_permutation.py` | chromosome lengths, AGP gaps, loads SNV/indel/SV/active TE events |
| `03-region_enrichment_vs_snv.py` | gene / region helpers |
| `06-region_enrichment_raw_knob180_shuffle.py` | knob180 + centromere helpers |
| `08-region_enrichment_badbin_knob.py` | bad-bin knob blocks, shuffling, plotting functions |
| `09-region_enrichment_perline_badbin_knob.py` | **main script**: per-line regions and shuffles, tables, figures |

Main options of `09`: `--genome-wide --knob-chroms all --genic-parts --knob-piece-mb 1` and, for the
span-fraction version, `--sv-fraction`. The midpoint run takes about 35 min and the SV-fraction run about 50 min,
each on 32 CPUs.

## Run
```bash
sbatch 09-run_perline_genomewide_allchr_genic_pieces1Mb.sh          # midpoint
sbatch 09-run_perline_genomewide_allchr_genic_svfrac_pieces1Mb.sh   # SV span fraction
# redraw from saved tables: same python command as in the .sh plus --plot-only
```
Needs Python 3.10 (numpy, pandas, scipy, matplotlib) and bedtools 2.31.1.

## Inputs (in the run folder unless noted)
- `private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz`, `private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz`
- `insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv`, `deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv`
- `J702.liftoff.gff3`, `CDS.bed`, `UTR.bed`, `intron.bed`
- `../J702_flip.fa.mod.EDTA.TEanno.gff3` (knob180 annotations; set with `--knob-gff`)
- SyRI bad bins `{line}.bad_500kb_bins.bed`. The default path points at the cluster; use
  `--bad-bins ../Enrichment_figure/Upload/{file_line}.bad_500kb_bins.bed` for the copies in this repo.

## Outputs
`<prefix>.tsv` (pooled results and p values), `.per_line.tsv`, `.null.tsv` (every shuffle), `.density.*`, `.fold.*`
