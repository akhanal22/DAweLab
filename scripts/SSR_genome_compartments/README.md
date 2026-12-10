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

## Results (strict SSRs)
| Compartment | Mb | SSR % bp | Indels | % in SSR |
|---|---|---|---|---|
| CDS | 43.3 | 0.25 | 29 | 17.2 |
| 5′ UTR | 8.9 | 0.81 | 38 | 63.2 |
| 3′ UTR | 11.9 | 0.48 | 40 | 57.5 |
| UTR (5′+3′) | 20.8 | 0.62 | 78 (15 INS / 63 DEL) | 60.3 (47: 8 INS / 39 DEL) |
| Intron | 108.9 | 0.32 | 247 | 72.5 |
| Intergenic | 2019.1 | 0.16 | 4493 | 66.3 |

UTRs are the most SSR-rich compartment. The share of UTR indels in SSRs is higher than in CDS (OR 7.3, P = 1e-4) but not higher than in introns (P = 0.048, lower) or intergenic DNA (P = 0.28).
See `results/`.

## Genome-wide: all 1–50 bp indels in SSRs
4. `14-utr_indel_ssr.py` scores every 1–50 bp DeepVariant private indel (`private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz`) against SSRs found in an ±80 bp window of `J702_flip.fa`. It writes `ALL_indels_SSR.tsv`, one row per indel with its motif, SSR length, unit match and sequence context, plus the UTR subset.
5. `17-all_indel_ssr_tables_fig.py` (needs matplotlib) writes `ALL_indels_SSR_tables.tsv` and `ALL_indels_SSR_distribution.pdf/.png`. Motifs are collapsed to a canonical class, merging rotations and the reverse complement (e.g. AG = AG/CT/GA/TC).

**3,221 of 4,854 indels (66.4%) fall in strict SSRs.** In 3,213 of them (66.2%) the indel is a whole number of repeat units.

| Set | Indels | In SSR | % |
|---|---|---|---|
| All | 4,854 | 3,221 | 66.4 |
| Deletions | 3,951 | 2,596 | 65.7 |
| Insertions | 903 | 625 | 69.2 |
| Per line | 847–1,038 | | 65.2–68.6 |

| Indel size (bp) | 1 | 2 | 3 | 4 | 5 | 6–10 | 11–20 | 21–50 |
|---|---|---|---|---|---|---|---|---|
| Indels | 3,030 | 1,299 | 184 | 61 | 38 | 75 | 107 | 60 |
| % in SSR | 59.8 | 93.4 | 60.9 | 62.3 | 36.8 | 25.3 | 11.2 | 0 |

| Motif | SSR indels | % of SSR indels |
|---|---|---|
| C/G (mono) | 2,154 | 66.9 |
| AT (di) | 527 | 16.4 |
| A/T (mono) | 306 | 9.5 |
| AG/CT (di) | 109 | 3.4 |
| All tri–hexa | 105 | 3.3 |

By motif class: mono 76.4%, di 20.4%, tri 2.2%, tetra/penta/hexa < 1% each. Most SSR indels change the repeat by a single unit (mono 74%, di 95%), which fits replication slippage. Most hits are contractions of 10–17 bp poly-G/poly-C runs (1,899 DEL vs 255 INS). AT dinucleotide changes are the only class where insertions outnumber deletions.
