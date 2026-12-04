# Solo-LTR screen (MA-line deletions relative to J702)

`screen.py` asks which validated deletions turned an intact J702 LTR retrotransposon into a solo LTR.
That happens when recombination between the two LTRs removes the internal region plus one LTR.

## Run (from final_vcf/)
```
module load BLAST+/2.14.1-gompi-2023a        # needed only for the family names
python3 screen.py --te-lib ../sv_detection_modified/sololtr/EDTA/database/maizeTE02052020 --outdir sololtr
# other inputs default to: J702_flip.fa.mod.EDTA.intact.gff3,
#   deletion_validation_withcigar_for500kbfilteredvcfagainstj702.tsv, J702_flip.fa
```

## Rules
- **Validated deletion:** longer than 50 bp, J702 depth ratio ≥ 0.70, and all three junction checks PASS (174 deletions).
- **Intact LTR element:** an EDTA intact `repeat_region` with two `long_terminal_repeat` children (58,489 elements).
- **Cut zones:** each deletion cut is placed in `left_flank`, `left_LTR`, `internal`, `right_LTR` or `right_flank`. The LTR zones are widened by `--tolerance` bp (default 5) to absorb VCF left-alignment.
- **`solo_LTR`:** one cut in the left LTR and the other in the right LTR, anywhere inside them.
  - Recombination between near-identical LTRs can cross over at any point, so the solo LTR left behind can be the start of the left LTR joined to the end of the right LTR (e.g. DEL1629 keeps 153 + 1,524 bp).
  - `ltr_left_behind_bp` should be about one LTR length. It is reported as a check, not used as a filter.
- **`whole_element_lost`:** both cuts lie in the flanks, so the element is removed inside a larger deletion.
- **`partial`:** every other overlap.
- **Family:** blastn of the J702 element against the maizeTE library; the hit with the highest summed bit score.

## Outputs
| file | content |
|---|---|
| `solo_LTR_candidates.tsv` | the solo-LTR deletions: family, LTR coordinates and identity, cut zones and offsets, LTR pieces left behind |
| `overlapping_deletions.tsv` | all 22 deletions overlapping an intact LTR element, with cut zones and a category for each |
| `summary.json` | counts |

## Result (current inputs)
- 174 validated deletions; 22 overlap an intact LTR element:
  - 7 solo LTR
  - 4 whole element lost inside larger 28–51 kb deletions
  - 11 partial
- 6 of the 7 solo LTRs have exact LTR breakpoints. DEL9700 is 1 bp off.
  - Earlier versions of this folder reported 6 because they required exact breakpoints.

| line | SV | J702 position | deletion (bp) | family (superfamily) | LTR (bp) | LTR left behind (left + right part) |
|---|---|---|---|---|---|---|
| B73D10 | DEL1629 | chr1:150,759,943–150,772,083 | 12,141 | huck (Gypsy) | 1,659 | 1,677 = 153 + 1,524 |
| B73D1 | DEL9700 | chr3:86,394,529–86,401,170 | 6,642 | CRM2 (Gypsy/CRM) | 930 | 930 = 0 + 930 |
| B73D1 | DEL9706 | chr3:87,435,601–87,442,240 | 6,640 | CRM2 (Gypsy/CRM) | 930 | 930 = 0 + 930 |
| B73D4 | DEL15866 | chr5:135,984,105–135,991,211 | 7,107 | egisu (Gypsy) | 3,490 | 3,496 = 274 + 3,222 |
| B73D2 | DEL20086 | chr7:58,362,069–58,368,710 | 6,642 | CRM2 (Gypsy/CRM) | 930 | 930 = 0 + 930 |
| B73D10 | DEL25668 | chr7:113,933,828–113,940,440 | 6,613 | wiwa (Copia) | 1,274 | 1,274 = 0 + 1,274 |
| B73D7c1 | DEL20215 | chr7:132,948,447–132,953,410 | 4,964 | prem1 (Gypsy) | 3,713 | 3,713 = 24 + 3,689 |
