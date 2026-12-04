# Solo-LTR screen (MA-line deletions relative to J702)

`screen.py` asks which validated deletions turned an intact J702 LTR retrotransposon into a solo LTR.
That happens when recombination between the two LTRs removes the internal region plus one LTR.

## Run
```
module load BLAST+/2.14.1-gompi-2023a        # needed only for the family names
python3 screen.py \
  --gff J702_flip.fa.mod.EDTA.intact.gff3 \
  --deletions deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv \
  --genome J702_flip.fa \
  --te-lib maizeTE02052020 \
  --outdir .
```

## Rules
- **Validated deletion:** longer than 50 bp, J702 depth ratio ≥ 0.70, and `own_junction_pass`, `j702_start_pass`, `j702_end_pass` all PASS (174 deletions).
- **Intact LTR element:** a `repeat_region` in the EDTA intact GFF3 that has two `long_terminal_repeat` children (58,489 elements).
- **Solo LTR:** the left cut lies inside the left LTR and the right cut inside the right LTR, or within `--tolerance` bp of them (default 5).
  - Cuts anywhere inside the LTRs are accepted because the two LTRs are near-identical, so the exact breakpoint inside them is arbitrary.
  - The tolerance absorbs VCF left-normalisation. DEL9700 is shifted 1 bp at both ends, but its length equals element − one LTR exactly.
- **Other overlaps:**
  - `whole_element_lost`: the deletion covers both LTRs plus flanking DNA.
  - `partial`: any other overlap.
- **Family:** the element sequence from J702 is compared with the maizeTE library by blastn (e-value 1e-20). The library entry with the highest summed bit score is reported, and `family` is its prefix (e.g. CRM2, prem1).

## Outputs
| file | content |
|---|---|
| `solo_LTR_candidates.tsv` | the solo-LTR deletions with element coordinates, LTR lengths and identity, cut offsets, and family |
| `overlapping_deletions.tsv` | all 22 deletions overlapping an intact LTR element, with a category for each |
| `summary.json` | counts |

## Result (current inputs)
- 174 validated deletions; 22 overlap an intact LTR element:
  - 7 solo LTR
  - 4 whole element lost inside larger 28–51 kb deletions
  - 11 partial
- 6 of the 7 solo LTRs have exact LTR breakpoints. DEL9700 is 1 bp off.
  - Earlier versions of this folder reported 6 because they required exact breakpoints.

| line | SV | J702 position | deletion (bp) | family (superfamily) | LTR (bp) |
|---|---|---|---|---|---|
| B73D10 | DEL1629 | chr1:150,759,943–150,772,083 | 12,141 | huck (Gypsy) | 1,659 |
| B73D1 | DEL9700 | chr3:86,394,529–86,401,170 | 6,642 | CRM2 (Gypsy/CRM) | 930 |
| B73D1 | DEL9706 | chr3:87,435,601–87,442,240 | 6,640 | CRM2 (Gypsy/CRM) | 930 |
| B73D4 | DEL15866 | chr5:135,984,105–135,991,211 | 7,107 | egisu (Gypsy) | 3,490 |
| B73D2 | DEL20086 | chr7:58,362,069–58,368,710 | 6,642 | CRM2 (Gypsy/CRM) | 930 |
| B73D10 | DEL25668 | chr7:113,933,828–113,940,440 | 6,613 | wiwa (Copia) | 1,274 |
| B73D7c1 | DEL20215 | chr7:132,948,447–132,953,410 | 4,964 | prem1 (Gypsy) | 3,713 |
