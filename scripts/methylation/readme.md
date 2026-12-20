This folder contains script i used for analysing methylation status.
01- script for mapping hifi reads to J702 genome using pbmm2 and the bam file is converted to .pbmm2 to summarize site probabilities for 5mC methy
lation.
02- select methylation status for genes

03- `03-unique_gain_loss_nam_epiallele.py`: collapses the per-line CDS CG gain/loss genes, keeps genes gained (or lost) in exactly one of the five MA lines (B73D1, B73D2, B73D4, B73D7c, B73D10; B73D7B and B73all are excluded), and adds the epiallele of the same pan-gene in the 26 NAM founders (dawelab Natural-methylation-epialleles data). Output: `results/line_specific_gain_loss_genes_with_NAM_epiallele.tsv` (31 genes: 21 gains, 10 losses).

04- `04-promoter_CG_line_specific.py`: promoter CG methylation of those 31 genes, to separate gbM from teM. gbM genes are methylated in the gene body but not at the promoter; teM genes are methylated at the promoter too.

### How the promoter is defined
- Gene coordinates come from `J702.liftoff.gff3` (the `gene` feature, first copy). All lines are mapped to J702, so the same coordinates are used for every sample.
- The TSS is the 5′ end of the gene feature: the gene start for `+` strand genes and the gene end for `−` strand genes. The gene feature includes the 5′ UTR, so this is the annotated transcription start.
- Core promoter (used for the call) = the 500 bp immediately upstream of the TSS: `TSS−500 … TSS` on `+` genes, `TSS … TSS+500` on `−` genes. It does not include any of the gene.
- For reference the script also reports `prom_1kb` (TSS−1000…TSS), `up_1_2kb` (TSS−2000…TSS−1000), `tss_500` (TSS±500), `tss_100` (TSS±100) and `gene_body`. `--call-region` picks the window used for the call (default `prom_500`; `tss_100` below).
- Methylation = sum of modified reads ÷ sum of coverage over CpGs in the window (pb-cpg-tools "Total" rows, coverage 40–100, same as the CDS analysis); at least 5 CpGs are needed.

### Which sample's promoter is used
- Gain (UM in J702 → CG methylated in one MA line): the gained MA line's promoter.
- Loss (CG methylated in J702 → UM in one MA line): the **J702** promoter, because J702 carries the methylated state.
Both values are in the table (`J702_core_prom_mCG`, `line_core_prom_mCG`); `call_based_on` says which one was used.

### Call
| promoter_call | rule (core promoter of the methylated state) |
|---|---|
| gbM-like (promoter UM) | mCG ≤ 0.10 |
| teM-like (promoter methylation changed with body) | mCG ≥ 0.40 and ≥ 0.15 higher than in the UM state |
| promoter methylated in both states (constitutive) | mCG ≥ 0.40 and changed < 0.15 from the UM state; promoter did not change, usually a flanking TE, so gbM vs teM cannot be told from the promoter |
| intermediate | 0.10 < mCG < 0.40 (or ≥ 0.40 in the methylated state but no UM-state value) |

The methylated cut-off is 0.40 because teM promoters are heavily methylated; 0.10–0.40 is left as intermediate.

The 1 kb upstream window is not used for the call: 1–2 kb upstream is ~0.9 mCG in both J702 and the MA lines for most genes (flanking TEs).
HiFi gives CG methylation only, so CHG (used by the NAM teM definition) cannot be checked.

### Results (`results/line_specific_gain_loss_promoter_CG.tsv`)
| | gbM-like | teM-like | constitutive | intermediate |
|---|---|---|---|---|
| Gain (21) | 7 | 3 | 6 | 5 |
| Loss (10) | 6 | 0 | 4 | 0 |

teM-like gains: Zm00001eb181220 (B73D2, 0.54→0.97), Zm00001eb274920 (B73D2, 0.43→0.94), Zm00001eb369230 (B73D10, 0.80→0.97).

### TSS ±100 bp call (`--call-region tss_100`)

#### Method
- Genes: the same 31 line-specific CDS CG genes from script 03 (21 gains: UM in J702 → CG methylated in one MA line; 10 losses: CG methylated in J702 → UM in one MA line). Their CDS UM / CG-methylated status is not changed here.
- Window: 100 bp upstream to 100 bp downstream of the TSS, `TSS−100 … TSS+100` (TSS = 5′ end of the J702 liftoff `gene` feature, strand-aware), so it covers the transcription start itself and is less affected by TEs further upstream.
- Methylation: sum of modified reads ÷ sum of coverage over CpGs in the window (pb-cpg-tools "Total" rows, coverage 40–100); at least 5 CpGs, otherwise NA.
- TSS±100 status of each sample (J702 and the line):

| TSS±100 status | mCG |
|---|---|
| UM | < 0.05 |
| intermediate | 0.05–0.20 |
| methylated | > 0.20 |

- The call is read from the sample in the CG-methylated CDS state (the MA line for a gain, J702 for a loss); the other sample is the UM state:

| promoter_call | rule |
|---|---|
| gbM-like (promoter UM) | methylated-state TSS±100 is UM (< 0.05) |
| teM-like (promoter methylation changed with body) | methylated-state TSS±100 is methylated (> 0.20), UM-state TSS±100 is not methylated (≤ 0.20), and it rose by ≥ 0.15 |
| promoter methylated in both states (constitutive) | TSS±100 is methylated (> 0.20) in both states; the TSS did not change with the body, so gbM vs teM cannot be told from it |
| intermediate | anything else (0.05–0.20 in the methylated state, or > 0.20 but rose < 0.15, or no UM-state value) |
| NA (< 5 CpGs) | fewer than 5 CpGs at TSS±100 |

These cut-offs (0.05 / 0.20) are only for TSS±100; the TSS−500 call above still uses 0.10 / 0.40.

#### Output
`results/line_specific_gain_loss_TSS100_CG.tsv` (full table; `call_based_on` = `<sample> tss_100`; `*_core_prom_mCG` hold the TSS±100 values; `J702_prom_status` / `line_prom_status` hold the TSS±100 status) and `results/line_specific_TSS100_status_J702_line_NAM.tsv` (compact: CDS status in J702 and the line, TSS±100 mCG and status in J702 and the line, call, NAM epiallele counts).

#### Results
| | gbM-like | teM-like | constitutive | intermediate | NA (< 5 CpGs) |
|---|---|---|---|---|---|
| Gain (21) | 13 | 2 | 2 | 1 | 3 |
| Loss (10) | 5 | 0 | 2 | 1 | 2 |

teM-like gains: Zm00001eb181220 (B73D2, J702 0.10 → 0.95) and Zm00001eb274920 (B73D2, J702 0.03 → 0.95). Zm00001eb369230 (B73D10, J702 0.23 → 0.96) is teM-like with TSS−500 but constitutive here, because J702 TSS±100 is already above 0.20. Zm00001eb307310 (B73D2, J702 0.18 → 0.25) is intermediate: the line is above 0.20 but rose only 0.07.

Compared with TSS−500 (31 genes): 5 intermediate and 2 constitutive genes become gbM-like (the methylated upstream region does not reach the TSS), 4 constitutive genes have < 5 CpGs at TSS±100, 3 stay constitutive, and 1 teM-like becomes constitutive (Zm00001eb369230).

Run: `module load Pysam/0.22.0-GCC-13.2.0 SciPy-bundle/2023.11-gfbf-2023b; python3 04-promoter_CG_line_specific.py` (TSS−500 call; add `--call-region tss_100` for TSS±100) (from the folder with the `*.tsv` gain/loss tables; bed.gz/GFF are read from the parent folder).
