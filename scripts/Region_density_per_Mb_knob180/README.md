# Mutation density per Mb: knob180 (chr7 + chr8), centromeres and intergenic sequence

Makes `j702_region_perline_badbin_knob_genomewide_pieces1Mb.density.{png,pdf,svg}`, a three-panel figure of
SNVs, indels (1-50 bp) and validated SVs (>50 bp) per Mb per MA line. Each region is compared with
1,000 genome-wide `bedtools shuffle` replicates, done separately for each MA line with its own SyRI 500 kb bad
bins. Knob180 blocks are cut into pieces of at most 1 Mb before shuffling. Full methods, results and the
figure legend are in `METHODS_and_legend.txt`.

`knob180_region_density.py` is **standalone**: it imports no other script in this repo.

## Run
```bash
sbatch run_knob180_region_density.sh
# or
python knob180_region_density.py --bedtools /path/to/bedtools --threads 32 --n-shuffle 1000
```
Needs Python 3.10 (numpy, pandas, scipy, matplotlib) and bedtools 2.31.1.

## Inputs (`--input-dir`, default = script folder)
- `private_biallelic_snps.exactly_one_line.chr1-10.vcf.gz`, `private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz`
- `insertion_validation_with_cigar_with500kbfilteredvcfagainstj702.tsv`, `deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv`
- `J702.liftoff.gff3` (`--gene-gff`), `../J702_flip.fa.mod.EDTA.TEanno.gff3` (`--knob-gff`)
- Per-line bad bins. The default path points at the cluster; use
  `--bad-bins ../Enrichment_figure/Upload/{file_line}.bad_500kb_bins.bed` for the copies in this repo.

## Outputs
`<prefix>.density.tsv` (pooled observed vs shuffled, p values), `.density_per_line.tsv`, `.density_null.tsv`, figures.

For the version with knob180 from all chromosomes plus CDS/UTR/intron, see `../Region_enrichment_allchr_knob_genic/`.
