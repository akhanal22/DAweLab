#!/bin/bash
# Non-overlapping genome compartments for J702 chr1-10 (AGP gaps removed).
# Priority: CDS > 5'UTR > 3'UTR > intron > intergenic. Outputs compartments/p_*.bed
# CDS/UTR/intron/intergenic BEDs from permutation/; 5' vs 3' UTR labels from the liftoff GFF.
set -euo pipefail
module load BEDTools 2>/dev/null || true
FV=/scratch/ak18787/B73_project/final_vcf
P=$FV/permutation
OUT=$FV/utr_ssr/compartments
mkdir -p $OUT && cd $OUT
CHR='^chr([1-9]|10)_RagTag$'

awk -v r="$CHR" '$1~r{print $1"\t0\t"$2}' $FV/J702_flip.fa.fai | sort -k1,1 -k2,2n > genome.bed
sort -k1,1 -k2,2n $P/J702_RagTag_AGP_U_gaps_0based.bed > gaps.bed
bedtools subtract -a genome.bed -b gaps.bed > nongap.bed

gff(){ grep -v "^#" $FV/J702.liftoff.gff3 | awk -v t=$1 -v r="$CHR" 'BEGIN{OFS="\t"}$3==t && $1~r{print $1,$4-1,$5}' | sort -k1,1 -k2,2n | bedtools merge; }
gff five_prime_UTR > u5_gff.bed
mrg(){ awk -v r="$CHR" '$1~r' $1 | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge; }
mrg $P/CDS.bed > cds_in.bed; mrg $P/UTR.bed > utr_in.bed
mrg $P/intron.bed > intron_in.bed; mrg $P/intergenic.bed > intergenic_in.bed

bedtools intersect -a cds_in.bed -b nongap.bed > p_CDS.bed
bedtools intersect -a utr_in.bed -b u5_gff.bed | sort -k1,1 -k2,2n | bedtools merge \
  | bedtools subtract -a - -b p_CDS.bed | bedtools intersect -a - -b nongap.bed > p_UTR5.bed
bedtools subtract -a utr_in.bed -b p_UTR5.bed | bedtools subtract -a - -b p_CDS.bed \
  | bedtools intersect -a - -b nongap.bed > p_UTR3.bed
cat p_CDS.bed p_UTR5.bed p_UTR3.bed | sort -k1,1 -k2,2n | bedtools merge > _exonic.bed
bedtools subtract -a intron_in.bed -b _exonic.bed | bedtools intersect -a - -b nongap.bed > p_intron.bed
cat _exonic.bed p_intron.bed | sort -k1,1 -k2,2n | bedtools merge > _genic.bed
bedtools subtract -a intergenic_in.bed -b _genic.bed | bedtools intersect -a - -b nongap.bed > p_intergenic.bed
rm -f _exonic.bed _genic.bed

for f in p_*.bed; do echo "$f $(awk '{s+=$3-$2}END{print s}' $f)"; done
echo "partition $(cat p_*.bed | sort -k1,1 -k2,2n | bedtools merge | awk '{s+=$3-$2}END{print s}') / nongap $(awk '{s+=$3-$2}END{print s}' nongap.bed)"
