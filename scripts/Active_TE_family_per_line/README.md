# Active TE insertions by named TE family, per MA line

`plot_active_te_by_named_family_per_line.py` makes `active_te_insertions_by_named_family_per_line.{png,pdf,svg,tsv}`
(about 2.5 x 2.6 in), panel A DNA transposons and panel B RNA transposons. There is one thin horizontal bar per TE family, stacked by MA line (Okabe-Ito colours),
with the total at the end of the bar. Families are listed under their superfamily heading: Mutator (DTM),
PIF/Harbinger (DTH), hAT (DTA) and LTR retrotransposons (RLC Copia, RLG Gypsy). There is no x axis; within each
superfamily the longest bar spans the full width, because DTM_Zm00796 (n = 154) would flatten the other families.

## Insertions and family names
- Qualifying active-TE insertions in `<line>_TE_results/combined_matches.csv` for B73D1, B73D2, B73D4, B73D7c1
  and B73D10 (>= 90% coverage by one EDTA annotation, ends within 10 bp). The first qualifying match per
  insertion is used, giving 255 insertions in 17 families.
- DNA transposon family = EDTA `annotation_name`. These are maizeTE02052020 names (e.g. DTM_Zm00796) or EDTA
  de novo names (TE_000xxxxx).
- Intact LTR retrotransposons have only coordinate names in EDTA. Each of the 13 was extracted from its
  MA line assembly (`samtools faidx`) and searched against maizeTE02052020:
  `blastn -query j702_active_TE_LTR_insertions.fa -subject maizeTE02052020 -evalue 1e-20 -outfmt "6 qseqid sseqid pident length qlen slen bitscore"`.
  The family is the library entry with the highest summed bit score:
  - RLC_giepum: 7 (96-98% identity)
  - RLC_nowuv: 1 (100%)
  - RLG_prem1: 5 (93-96%; RLG_egisu was second in every case)

  The table is in `LTR_family/j702_active_TE_LTR_families.tsv`.

## Run
From the folder holding `<line>_TE_results/` (the script reads `permutation/j702_active_TE_LTR_families.tsv`;
edit `LTR_TSV` if it is elsewhere):
```bash
python plot_active_te_by_named_family_per_line.py
```
Needs Python 3 with matplotlib and numpy.

## Figure legend (draft)
Private active TE insertions in the five MA lines by TE family (n = 255). (A) DNA transposons (n = 242). (B) RNA (LTR) transposons (n = 13). Each bar is one family, stacked
by MA line; the number at the end of a bar is the total, and the number after each line in the key is
its total over all families. Families are named with the Wicker code of their superfamily (DTM, Mutator;
DTH, PIF/Harbinger; DTA, hAT; RLC, Copia; RLG, Gypsy). Names are maizeTE02052020 families or, for
TE_000xxxxx, EDTA de novo families. LTR retrotransposon families were assigned by blastn against
maizeTE02052020. Bar lengths are scaled within each superfamily (the largest family spans the full
width); compare counts across superfamilies using the numbers.
