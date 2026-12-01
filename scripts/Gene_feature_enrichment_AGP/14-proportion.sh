
gff="../J702_v3_modified_ragtag_re/J702.liftoff.gff3"
genome="callable_snps_indels_mean_2sd/chr1-10.genome"
features="callable_by_feature"
mkdir -p "$features"

merge_bed() {
    bedtools sort -g "$genome" -i stdin | bedtools merge -i stdin
}

extract() {
    awk -F '\t' -v types="$1" '
        BEGIN {
            OFS = "\t"
            n = split(types, names, ",")
            for (i = 1; i <= n; i++) keep[names[i]] = 1
        }
        /^##FASTA/ {exit}
        !/^#/ && NF == 9 &&
        $1 ~ /^chr([1-9]|10)_RagTag$/ && ($3 in keep) {
            print $1, $4 - 1, $5
        }
    ' "$gff" | merge_bed
}

extract "gene,pseudogene,ncRNA_gene" > "$features/genes.bed"
extract "exon" > "$features/exons.bed"
extract "CDS" > "$features/CDS.bed"
extract "five_prime_UTR,three_prime_UTR,UTR,5UTR,3UTR" > "$features/UTR.raw.bed"

for name in genes exons CDS UTR.raw; do
    [[ -s "$features/$name.bed" ]] || {
        echo "No $name intervals found. Check the feature types and chromosome names in $gff." >&2
        exit 1
    }
done

bedtools subtract -a "$features/UTR.raw.bed" -b "$features/CDS.bed" \
    > "$features/UTR.bed"

cat "$features/exons.bed" "$features/CDS.bed" "$features/UTR.bed" |
    merge_bed > "$features/all_exonic.bed"

bedtools subtract -a "$features/genes.bed" -b "$features/all_exonic.bed" \
    > "$features/intron.bed"

bedtools complement -i "$features/genes.bed" -g "$genome" \
    > "$features/intergenic.bed"
