# Validated SVs in the tentative J702 centromeres

`21-centromere_sv_te.py` takes the validated SVs (50 bp or larger) whose position falls inside the tentative J702 centromeres (`centromere.bed`). For each one it:

- names the repeat with blastn against maizeTE02052020 (E ≤ 1e-10);
- counts CentC monomers (156 bp);
- tests for solo-LTR formation: deletion size = intact element length − one LTR length, from the J702 EDTA intact GFF, within ±5 bp.

It uses the same validation rule as the knob180/centromere size figure: all junction checks PASS and depth ratio ≥ 0.70.

```
module load BLAST+
python 21-centromere_sv_te.py      # run from final_vcf/
```

## Results

| Line | Chr | Pos (J702) | ID | Type | bp | Repeat | Interpretation |
|---|---|---|---|---|---|---|---|
| B73D1 | chr1 | 138,280,064 | DEL1573 | DEL | 161 | CentC | contraction, ~1 monomer |
| B73D1 | chr3 | 86,394,528 | DEL9700 | DEL | 6,642 | CRM2 (LTR/Gypsy) | solo LTR (7,572 − 930) |
| B73D1 | chr3 | 87,435,600 | DEL9706 | DEL | 6,640 | CRM2 (LTR/Gypsy) | solo LTR (7,570 − 930) |
| B73D10 | chr6 | 61,922,516 | INS23320 | INS | 1,079 | CentC | expansion, ~7 monomers (tandem copy of adjacent array) |
| B73D7c1 | chr6 | 62,397,044 | DEL17677 | DEL | 2,322 | CentC | contraction, ~15 monomers |
| B73D2 | chr7 | 56,817,133 | INS20082 | INS | 1,551 | CentC | expansion, ~9 monomers (tandem copy of adjacent array) |
| B73D2 | chr9 | 62,189,971 | INS24583 | INS | 341 | none | unknown origin, inside an intact uwum LTR element (chr9:62,187,261-62,192,123) |

Gain vs loss (`results/centromere_repeat_gain_loss.tsv`):

| Repeat | Gained | Lost | Net |
|---|---|---|---|
| CentC | 2 events, 2,630 bp (~15.7 monomers) | 2 events, 2,483 bp (~15.4 monomers) | +147 bp |
| CRM2 | 0 | 2 elements reduced to solo LTRs, 13,282 bp | −13,282 bp |
| Unknown | 341 bp | 0 | +341 bp |
| **All** | 2,971 bp | 15,765 bp | **−12,794 bp** |

- CentC turnover is balanced: gains and losses are equal in number and size. That fits unequal exchange within the arrays rather than a net trend.
- The net loss comes entirely from the two CRM2 solo-LTR events in B73D1.
- With 7 events, none of these differences is statistically testable.

`results/centromere_variants_table.tsv` lists all 36 private variants in the centromeres: the 7 SVs plus 29 DeepVariant indels of 1–50 bp, with the J702 EDTA annotation at each site.
