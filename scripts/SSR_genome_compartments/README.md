# SSR content and indel-in-SSR rates across genome compartments (J702)

Asks whether DeepVariant private indels (1–50 bp) in UTRs fall in simple sequence repeats (SSRs) more often
than indels in CDS, introns or intergenic DNA, and how SSR-rich each compartment is.

## SSR definition (perfect tandem repeats, MISA-style minimum copy number)
| Motif length | Strict (MISA default) | Relaxed (includes strict) |
|---|---|---|
| 1 bp (mono) | ≥10 copies | ≥6 copies |
| 2 bp (di) | ≥6 copies | ≥3 copies |
| 3–6 bp (tri–hexa) | ≥5 copies | ≥3 copies |
Relaxed runs must also be ≥8 bp. Only primitive motifs are counted (e.g. ATAT is a 2 bp repeat). A trailing partial copy extends a run.

## Scripts (run in order)
1. `16-make_compartments.sh`: builds non-overlapping compartments on chr1–10 with AGP gaps removed. Priority is CDS > 5′ UTR > 3′ UTR > intron > intergenic, using `CDS/UTR/intron/intergenic.bed` from the permutation analysis plus 5′ UTR labels from `J702.liftoff.gff3`. The compartments cover the whole non-gap genome (2,192,109,901 bp).
2. `16a-run_genome_ssr_scan.sh` (sbatch) runs `16a-genome_ssr_scan.py` and writes `J702_SSR.bed`: chrom, start, end, motif, motif length, copies, strict/relaxed. That is about 3.0 M runs, of which 210,800 are strict.
3. `16b-compartment_ssr.py` (needs scipy and matplotlib) reports the SSR bp % and SSR loci per Mb for each compartment. It assigns each indel to a compartment and to SSR or not; a deletion counts as in an SSR if its deleted bases overlap one, and an insertion if its insertion point touches one. It reports indels per Mb inside and outside SSRs and runs the tests (Fisher's exact on the fraction of indels in SSRs; conditional binomial on the in-SSR rate). It also draws the figure.

## Results per compartment
SSR % bp = SSR bases in the compartment ÷ all bases in the compartment × 100 (so 0.81 means 0.81% of bases, not 81%).

| Compartment | Mb | SSR % bp (strict) | SSR % bp (relaxed) | Indels | % in SSR (strict) | % in SSR (relaxed) |
|---|---|---|---|---|---|---|
| CDS | 43.3 | 0.25 | 2.38 | 29 | 17.2 | 34.5 |
| 5′ UTR | 8.9 | 0.81 | 4.46 | 38 | 63.2 | 84.2 |
| 3′ UTR | 11.9 | 0.48 | 2.54 | 40 | 57.5 | 82.5 |
| UTR (5′+3′) | 20.8 | 0.62 | 3.37 | 78 (15 INS / 63 DEL) | 60.3 | 83.3 |
| Intron | 108.9 | 0.32 | 1.76 | 247 | 72.5 | 84.2 |
| Intergenic | 2019.1 | 0.16 | 1.36 | 4493 | 66.3 | 80.9 |

UTRs are the most SSR-rich compartment. The share of UTR indels in SSRs is higher than in CDS (OR 7.3, P = 1e-4) but not higher than in introns (P = 0.048, lower) or intergenic DNA (P = 0.28).
See `results/`.

## Genome-wide: all 1–50 bp indels in SSRs
4. `14-utr_indel_ssr.py` scores every 1–50 bp DeepVariant private indel (`private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz`) against SSRs found in an ±80 bp window of `J702_flip.fa`. It writes `ALL_indels_SSR.tsv`, one row per indel with its motif, SSR length, unit match and sequence context, plus the UTR subset.
5. `17-all_indel_ssr_tables_fig.py [--ssr relaxed|strict]` (default relaxed; needs matplotlib; panel D also needs `compartments/compartment_ssr_summary.tsv` from 16b) writes `ALL_indels_SSR_tables_relaxed.tsv` and `ALL_indels_SSR_distribution_relaxed.pdf/.png`. Motifs are collapsed to a canonical class, merging rotations and the reverse complement (e.g. AG = AG/CT/GA/TC). The figure legend is in `results/ALL_indels_SSR_distribution_relaxed_LEGEND.txt`.
   Panels: A size distribution in vs not in SSRs; B % in SSRs by size; C top 12 motifs (DEL/INS); D SSR content (% of compartment bp) for CDS, UTR (5′+3′), intron, intergenic.

**3,925 of 4,854 indels (80.9%) fall in relaxed SSRs** (strict: 3,221, 66.4%). In 3,899 of the 3,925 (99.3%) the indel is a whole number of repeat units.

| Set | Indels | In relaxed SSR | % |
|---|---|---|---|
| All | 4,854 | 3,925 | 80.9 |
| Deletions | 3,951 | 3,183 | 80.6 |
| Insertions | 903 | 742 | 82.2 |
| Per line | 847–1,038 | | 78.8–82.2 |

| Indel size (bp) | 1 | 2 | 3 | 4 | 5 | 6–10 | 11–20 | 21–50 |
|---|---|---|---|---|---|---|---|---|
| Indels | 3,030 | 1,299 | 184 | 61 | 38 | 75 | 107 | 60 |
| % in relaxed SSR | 79.7 | 96.9 | 71.7 | 75.4 | 52.6 | 44.0 | 15.9 | 3.3 |

| Motif | SSR indels | % of SSR indels | DEL / INS |
|---|---|---|---|
| C/G (mono) | 2,511 | 64.0 | 2,188 / 323 |
| A/T (mono) | 563 | 14.3 | 527 / 36 |
| AT (di) | 531 | 13.5 | 231 / 300 |
| AG/CT (di) | 120 | 3.1 | 85 / 35 |
| All tri–hexa | 165 | 4.2 | |

By motif class: mono 78.3%, di 17.5%, tri 2.6%, tetra/penta/hexa < 1% each. Most SSR indels change the repeat by a single unit (mono 78%, di 95%), which fits replication slippage. C/G homopolymer contractions dominate. AT dinucleotide changes are the only major class where insertions outnumber deletions.
