#!/bin/bash

# =========================================================
# COSMIC + ClinVar + RegulomeDB Complete Pipeline
# =========================================================

set -e

echo "======================================="
echo " Starting Variant Analysis Pipeline"
echo "======================================="

# =========================================================
# 1. COSMIC → extract all mutations
# =========================================================

echo ""
echo "[1/15] Extracting COSMIC mutations..."

awk -F'\t' 'BEGIN{OFS="\t"}

NR>1 {

    pos = $21

    # Keep valid genomic coordinates
    if(pos == "" || pos !~ /^[0-9XY]+:[0-9]+-[0-9]+$/)
        next

    split(pos,a,":")
    split(a[2],b,"-")

    chrom = a[1]
    start = b[1]-1
    end = b[2]

    gene = $1
    cancer = $24
    patients = $23

    print "chr"chrom,start,end,gene,cancer,patients

}' cmc_export.tsv \
> cosmic_all_mutations.bed


# =========================================================
# 2. ClinVar → extract all variants
# =========================================================

echo ""
echo "[2/15] Extracting ClinVar variants..."

awk -F'\t' 'BEGIN{OFS="\t"}

NR>1 &&
$17=="GRCh38" &&
$20!="" &&
$21!="" {

    chr = "chr"$19
    start = $20 - 1
    end = $21

    print chr,start,end,"CLINVAR","CLINVAR","NA"

}' clinvar_variant_summary.txt \
> clinvar_all_mutations.bed


# =========================================================
# 3. Create ClinVar gene annotation file
# =========================================================

echo ""
echo "[3/15] Preparing ClinVar gene annotations..."

awk -F'\t' 'BEGIN{OFS="\t"}

NR>1 &&
$17=="GRCh38" &&
$20!="" &&
$21!="" {

    chr = "chr"$19
    start = $20 - 1
    end = $21
    gene = $5

    if(gene=="")
        gene="NA"

    print chr,start,end,gene

}' clinvar_variant_summary.txt \
> clinvar_gene_annotations.bed


# =========================================================
# 4. Merge COSMIC + ClinVar
# =========================================================

echo ""
echo "[4/15] Merging datasets..."

cat cosmic_all_mutations.bed \
    clinvar_all_mutations.bed | \
sort -u \
> merged_all_mutations.bed


# =========================================================
# 5. Remove duplicate coordinates
# =========================================================

echo ""
echo "[5/15] Removing duplicate coordinates..."

awk '!seen[$1,$2,$3]++' \
merged_all_mutations.bed \
> merged_unique_mutations.bed


# =========================================================
# 6. Select 397 random mutations
# =========================================================

echo ""
echo "[6/15] Selecting 397 random mutations..."

shuf merged_unique_mutations.bed | \
head -397 \
> random_397_mutations.bed


# =========================================================
# 7. Prepare RegulomeDB coordinates
# =========================================================

echo ""
echo "[7/15] Preparing RegulomeDB coordinates..."

tail -n +2 ENCFF250UJY.tsv | \
awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3
}' \
> regulome_coords.bed


# =========================================================
# 8. Remove duplicate RegulomeDB coordinates
# =========================================================

echo ""
echo "[8/15] Removing duplicate RegulomeDB coordinates..."

sort -u regulome_coords.bed \
> regulome_unique.bed


# =========================================================
# 9. Prepare random mutation coordinates
# =========================================================

echo ""
echo "[9/15] Preparing random mutation coordinates..."

awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3
}' random_397_mutations.bed \
> random_397_coords.bed



# =========================================================
# 11. FIND COMMON RANDOM VARIANTS
# =========================================================

echo ""
echo "[11/15] Finding common random variants..."

bedtools intersect \
-a random_397_coords.bed \
-b regulome_unique.bed \
-wa \
> random_common_variants.bed


# =========================================================
# 12. FIND RARE / NOVEL VARIANTS
# =========================================================

echo ""
echo "[12/15] Finding rare / novel variants..."

bedtools intersect \
-a random_397_coords.bed \
-b regulome_unique.bed \
-v \
> random_rare_variants.bed


# =========================================================
# 13. Clean common variant coordinates
# =========================================================

echo ""
echo "[13/15] Cleaning common variant coordinates..."

awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3
}' random_common_variants.bed \
> random_common_clean.bed


# =========================================================
# 14. Annotate with COSMIC + ClinVar genes
# =========================================================

echo ""
echo "[14/15] Annotating variants with genes..."

# COSMIC annotation
bedtools intersect \
-a random_common_clean.bed \
-b cosmic_all_mutations.bed \
-wa -wb \
> cosmic_annotations.bed

awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3,$7
}' cosmic_annotations.bed \
> cosmic_gene_names.bed


# ClinVar annotation
bedtools intersect \
-a random_common_clean.bed \
-b clinvar_gene_annotations.bed \
-wa -wb \
-f 1.0 \
-r \
> clinvar_annotations.bed

awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3,$7
}' clinvar_annotations.bed \
> clinvar_gene_names.bed


# =========================================================
# 15. Merge final annotations + export CSV
# =========================================================

echo ""
echo "[15/15] Creating final annotation files..."

cat cosmic_gene_names.bed \
    clinvar_gene_names.bed | \
sort -u \
> final_gene_annotations.bed


# Export CSV
awk 'BEGIN{OFS=","}
{
    print $1,$2,$3,$4
}' final_gene_annotations.bed \
> final_gene_annotations.csv


# =========================================================
# SUMMARY
# =========================================================

echo ""
echo "======================================="
echo "         PIPELINE COMPLETED"
echo "======================================="

merged=$(wc -l < merged_unique_mutations.bed)
random=$(wc -l < random_397_mutations.bed)
common=$(wc -l < random_common_variants.bed)
rare=$(wc -l < random_rare_variants.bed)
genes=$(wc -l < final_gene_annotations.bed)

echo ""
echo "Merged mutations       : $merged"
echo "Random mutations       : $random"
echo "Common variants        : $common"
echo "Rare variants          : $rare"
echo "Annotated genes        : $genes"

echo ""
echo "Final output:"
echo "final_gene_annotations.csv"

echo ""
echo "======================================="
echo "          ANALYSIS FINISHED"
echo "======================================="