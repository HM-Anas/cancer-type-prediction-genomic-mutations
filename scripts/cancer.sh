#!/bin/bash


# =========================================================
# CANCER SNP PIPELINE
# COSMIC + ClinVar + dbSNP / RegulomeDB
# =========================================================


# =========================================================
# 1. FILTER CLINVAR
# GRCh38 + Pathogenic only
# =========================================================

awk -F'\t' 'BEGIN{OFS="\t"}

NR>1 &&
$17=="GRCh38" &&
$20!="" &&
$21!="" &&
$7 ~ /Pathogenic/ {

    chr = "chr"$19
    start = $20 - 1
    end = $21

    if(start >= 0)
        print chr,start,end

}' clinvar_variant_summary.txt > clinvar_pathogenic.bed


# =========================================================
# 2. CLEAN COSMIC
# Extract coordinates + disease + patients
# =========================================================

awk -F'\t' 'BEGIN{OFS="\t"}

NR>1 {

    pos = $21

    # keep valid positions only
    if(pos == "" || pos !~ /^[0-9XY]+:[0-9]+-[0-9]+$/)
        next

    split(pos,a,":")
    split(a[2],b,"-")

    chrom = a[1]
    start = b[1]
    end = b[2]

    if(chrom=="" || start=="" || end=="")
        next

    if(start<=0 || end<=0)
        next

    chr = "chr"chrom
    start = start - 1

    gene = $1
    disease = $24
    patients = $23

    # remove invalid disease
    if(disease=="" || disease=="NS")
        next

    # keep first disease only
    split(disease,d,";")
    split(d[1],e,"=")

    if(e[1] !~ /\//)
        next

    split(e[1],f,"/")

    if(length(f)<2)
        next

    cancer = f[1]"/"f[2]

    # remove noisy labels
    if(cancer ~ /^NS/)
        next

    if(cancer ~ /benign/i)
        next

    if(cancer ~ /normal/i)
        next

    print chr,start,end,gene,cancer,patients

}' cmc_export.tsv > cosmic_clean_final.bed

#Filter it more
awk -F'\t' 'BEGIN{OFS="\t"}

$5 !~ /^NS/ &&
tolower($5) !~ /benign/ &&
tolower($5) !~ /normal/

' cosmic_clean_final.bed > cosmic_filtered_final.bed

# =========================================================
# 3. KEEP ONLY SNVs
# =========================================================

awk '($3-$2)==1' cosmic_filtered_final.bed > cosmic_snv.bed

awk '($3-$2)==1' clinvar_pathogenic.bed > clinvar_snv.bed


# =========================================================
# 4. SORT FILES
# =========================================================

sort -k1,1 -k2,2n cosmic_snv.bed \
> cosmic_snv.sorted.bed

sort -k1,1 -k2,2n clinvar_snv.bed \
> clinvar_snv.sorted.bed


# =========================================================
# 5. INTERSECT COSMIC ∩ CLINVAR
# =========================================================

bedtools intersect \
-a cosmic_snv.sorted.bed \
-b clinvar_snv.sorted.bed \
-wa \
> final_overlap_snp.bed


# =========================================================
# 6. REMOVE EXACT DUPLICATES
# =========================================================

awk '!seen[$0]++' final_overlap_snp.bed \
> final_clean_intersect.bed


# =========================================================
# 7. GROUP REPEATED HOTSPOTS
# SUM patient counts
# =========================================================

awk -F'\t' 'BEGIN{OFS="\t"}

{
    key = $1 FS $2 FS $3 FS $4 FS $5
    sum[key] += $6
}

END{
    for(k in sum)
        print k,sum[k]
}' final_clean_intersect.bed > final_grouped.bed


sort -k1,1 -k2,2n final_grouped.bed \
> final_clean_intersection.bed


# =========================================================
# 8. PREPARE RegulomeDB POSITIONS (ENCFF250UJY, ENCODE)
# Steps 8-14 were exploratory and are not reported in the thesis
# =========================================================

tail -n +2 ENCFF250UJY.tsv > dbsnp_noheader.tsv


awk 'BEGIN{OFS="\t"}
{
    print $1,$2,$3
}' dbsnp_noheader.tsv > dbsnp_common.bed


sort -k1,1 -k2,2n dbsnp_common.bed \
> dbsnp_common.sorted.bed


# =========================================================
# 9. FIND EXACT COMMON VARIANTS
# =========================================================

bedtools intersect \
-a final_clean_intersection.bed \
-b dbsnp_common.sorted.bed \
-wa -u \
> exact_common_variants.bed


# =========================================================
# 10. FIND RARE / NOVEL VARIANTS
# =========================================================

bedtools intersect \
-a final_clean_intersection.bed \
-b dbsnp_common.sorted.bed \
-v \
> rare_variants.bed


# =========================================================
# 11. EXTEND SNPs ±5 bp
# =========================================================

awk 'BEGIN{OFS="\t"}

{
    start = $2 - 5

    if(start < 0)
        start = 0

    end = $3 + 5

    print $1,start,end,$4,$5,$6

}' final_clean_intersection.bed \
> final_extended_5bp.bed


# =========================================================
# 12. INTERSECT EXTENDED SNPs WITH dbSNP
# =========================================================

bedtools intersect \
-a final_extended_5bp.bed \
-b dbsnp_common.sorted.bed \
-wa -wb \
> nearby_dbsnp_raw.bed


# remove duplicate LEFT-side regions
awk '!seen[$1,$2,$3,$4,$5,$6]++' \
nearby_dbsnp_raw.bed \
> nearby_dbsnp_unique.bed


# =========================================================
# 13. INTERSECT EXTENDED SNPs WITH CLINVAR
# =========================================================

bedtools intersect \
-a final_extended_5bp.bed \
-b clinvar_snv.sorted.bed \
-wa -wb \
> nearby_clinvar_raw.bed


awk '!seen[$1,$2,$3,$4,$5,$6]++' \
nearby_clinvar_raw.bed \
> nearby_clinvar_unique.bed


# =========================================================
# 14. INTERSECT EXTENDED SNPs WITH COSMIC
# =========================================================

bedtools intersect \
-a final_extended_5bp.bed \
-b cosmic_snv.sorted.bed \
-wa -wb \
> nearby_cosmic_raw.bed


awk '!seen[$1,$2,$3,$4,$5,$6]++' \
nearby_cosmic_raw.bed \
> nearby_cosmic_unique.bed


# =========================================================
# 15. SUMMARY
# =========================================================

echo "======================================="
echo "PIPELINE COMPLETED"
echo "======================================="

echo ""
echo "Final pathogenic cancer SNPs:"
wc -l final_clean_intersection.bed

echo ""
echo "Exact common SNPs:"
wc -l exact_common_variants.bed

echo ""
echo "Rare / novel variants:"
wc -l rare_variants.bed

echo ""
echo "Nearby common dbSNP SNPs (±5 bp):"
wc -l nearby_dbsnp_unique.bed

echo ""
echo "Nearby ClinVar SNPs (±5 bp):"
wc -l nearby_clinvar_unique.bed

echo ""
echo "Nearby COSMIC SNPs (±5 bp):"
wc -l nearby_cosmic_unique.bed

echo ""
echo "======================================="
echo "DONE"
echo "======================================="
#Run
#dos2unix cancer.sh