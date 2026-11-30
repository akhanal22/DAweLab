# Mutation density in knob180 (all chr), centromeres, CDS, UTR, intron and intergenic regions

Makes the figure `j702_region_perline_badbin_knob_allchr_genomewide_genic.density.{png,pdf,svg}`
(and `.fold.*`). It compares observed SNV, indel (1-50 bp) and validated SV (>50 bp) density with 1,000
genome-wide `bedtools shuffle` replicates. Each MA line is handled separately, with its own SyRI 500 kb bad bins.
Full methods, results and the figure legend are in `METHODS_and_legend.txt`.

## Scripts (keep them all in one folder; each imports the one before it)
| file | role |
|---|---|
| `01-run_agp_gap_excluded_permutation.py` | chromosome lengths, AGP gaps, loads SNV/indel/SV/active TE events |
| `03-region_enrichment_vs_snv.py` | gene / region helpers |
| `06-region_enrichment_raw_knob180_shuffle.py` | knob180 + centromere helpers |
| `08-region_enrichment_badbin_knob.py` | bad-bin knob blocks, shuffling, plotting functions |
| `09-region_enrichment_perline_badbin_knob.py` | **main script**: per-line regions and shuffles, tables, figures |
| `09-run_perline_genomewide_allchr_genic.sh` | SLURM job (32 CPUs, about 25 min) |

## Run
```bash
sbatch 09-run_perline_genomewide_allchr_genic.sh
# redraw figures from the saved tables only:
python 09-region_enrichment_perline_badbin_knob.py --genome-wide --knob-chroms all --genic-parts --plot-only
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
