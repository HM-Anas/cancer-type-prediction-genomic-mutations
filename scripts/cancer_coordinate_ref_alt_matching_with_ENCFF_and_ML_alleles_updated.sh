#!/usr/bin/env bash
# ============================================================
# COSMIC + ClinVar SNV PIPELINE — COORDINATE FIRST, ALT SECOND
# Reference assembly: GRCh38
#
# STAGE 1: Find candidate records using coordinates only:
#          chromosome + BED start + BED end.
#          Retain BOTH sources' REF and ALT in the intermediate file.
#
# STAGE 2: Starting ONLY from the Stage 1 intermediate file, retain
#          rows where COSMIC_ALT == ClinVar_ALT.
#          REF is retained for QC but is NOT used as a match condition.
#
# No +/- bp extension is performed.
# ============================================================

set -Eeuo pipefail

CLINVAR="clinvar_variant_summary.txt"
COSMIC="cmc_export.tsv"
ENCFF_FILE="${ENCFF_FILE:-ENCFF250UJY.tsv}"

for f in "$CLINVAR" "$COSMIC" "$ENCFF_FILE"; do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: Input file is missing or empty: $f" >&2
        exit 1
    fi
done

command -v bedtools >/dev/null 2>&1 || {
    echo "ERROR: bedtools is not installed or not on PATH." >&2
    exit 1
}
mkdir -p pipeline_logs

echo "Starting coordinate-first COSMIC–ClinVar pipeline with REF/ALT matching and ENCFF interval comparison"
echo "Working directory: $PWD"

# ============================================================
# 1. CLINVAR: reproduce the ORIGINAL coordinate-only filter,
# while retaining REF and ALT as additional columns.
#
# IMPORTANT: Do not filter on REF/ALT validity at Stage 1.
# This is deliberate: the original 397-record workflow selected
# SNVs by BED interval width, not by the allele strings.
#
# Output: chr,start0,end0,ClinVar_REF,ClinVar_ALT
# ============================================================
awk -F'\t' 'BEGIN { OFS="\t" }
NR > 1 &&
$17 == "GRCh38" &&
$20 != "" && $21 != "" &&
$7 ~ /Pathogenic/ {
    chrom = $19
    start1 = $20 + 0
    end1 = $21 + 0
    if (chrom == "" || start1 < 1 || end1 < start1) next

    bed_start = start1 - 1
    bed_end = end1

    # Retain raw allele strings for the intermediate file.
    # Normalize case and trim surrounding whitespace only.
    ref = toupper($33)
    alt = toupper($34)
    gsub(/^[ \r]+|[ \r]+$/, "", ref)
    gsub(/^[ \r]+|[ \r]+$/, "", alt)

    print "chr" chrom, bed_start, bed_end, ref, alt
}' "$CLINVAR" > clinvar_pathogenic_with_alleles.raw.bed

# The original pipeline kept only one-base BED intervals.
awk '($3 - $2) == 1' clinvar_pathogenic_with_alleles.raw.bed \
    > clinvar_pathogenic_snv_alleles.raw.bed

# Exact complete-record deduplication, matching the original handling.
awk '!seen[$0]++' clinvar_pathogenic_snv_alleles.raw.bed \
    > clinvar_pathogenic_snv_alleles.bed

sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 \
    clinvar_pathogenic_snv_alleles.bed \
    > clinvar_pathogenic_snv_alleles.sorted.bed

# ============================================================
# 2. COSMIC: reproduce the ORIGINAL COSMIC disease/coordinate
# filters and one-base interval selection, but retain REF/ALT.
#
# Output:
# chr,start0,end0,COSMIC_REF,COSMIC_ALT,Gene,Cancer_type,Sample_count
#
# REF/ALT are NOT used to decide whether a Stage 1 coordinate
# candidate is retained.
# ============================================================
awk -F'\t' 'BEGIN { OFS="\t" }
NR > 1 {
    pos = $21
    if (pos == "" || pos !~ /^[0-9XY]+:[0-9]+-[0-9]+$/) next

    split(pos, a, ":")
    split(a[2], b, "-")
    chrom = a[1]
    start1 = b[1] + 0
    end1 = b[2] + 0
    if (chrom == "" || start1 < 1 || end1 < start1) next

    bed_start = start1 - 1
    bed_end = end1

    disease = $24
    if (disease == "" || disease == "NS") next

    split(disease, d, ";")
    split(d[1], e, "=")
    if (e[1] !~ /\//) next
    split(e[1], f, "/")
    if (length(f) < 2) next

    cancer = f[1] "/" f[2]
    if (cancer ~ /^NS/ || cancer ~ /benign/i || cancer ~ /normal/i) next

    gene = $1
    sample_count = $23
    if (sample_count == "" || sample_count !~ /^[0-9]+([.][0-9]+)?$/)
        sample_count = 0

    # Retain alleles even if blank/ambiguous; validate only at Stage 2.
    ref = toupper($12)
    alt = toupper($13)
    gsub(/^[ \r]+|[ \r]+$/, "", ref)
    gsub(/^[ \r]+|[ \r]+$/, "", alt)

    print "chr" chrom, bed_start, bed_end, ref, alt, gene, cancer, sample_count
}' "$COSMIC" > cosmic_clean_with_alleles.raw.bed

# Reproduce original coordinate-width SNV filter.
awk '($3 - $2) == 1' cosmic_clean_with_alleles.raw.bed \
    > cosmic_snv_alleles.raw.bed

# Reproduce the additional original cancer-label cleanup.
awk -F'\t' 'BEGIN { OFS="\t" }
$7 !~ /^NS/ &&
tolower($7) !~ /benign/ &&
tolower($7) !~ /normal/ {
    print
}' cosmic_snv_alleles.raw.bed > cosmic_snv_alleles.filtered.bed

# Keep unique full allele-bearing COSMIC records for the join.
awk '!seen[$0]++' cosmic_snv_alleles.filtered.bed \
    > cosmic_snv_alleles.bed

sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 \
    cosmic_snv_alleles.bed > cosmic_snv_alleles.sorted.bed

if [[ ! -s clinvar_pathogenic_snv_alleles.sorted.bed ]]; then
    echo "ERROR: No ClinVar records passed the original coordinate-SNV filters." >&2
    exit 1
fi
if [[ ! -s cosmic_snv_alleles.sorted.bed ]]; then
    echo "ERROR: No COSMIC records passed the original coordinate-SNV filters." >&2
    exit 1
fi

# ============================================================
# 3. STAGE 1 — COORDINATE-ONLY INTERSECTION
#
# Join on chromosome + BED start + BED end ONLY.
# Retain both sources' REF/ALT in the intermediate file.
#
# Intermediate columns:
#  1 chr, 2 start0, 3 end0,
#  4 COSMIC_REF, 5 COSMIC_ALT,
#  6 Gene, 7 Cancer_type, 8 Sample_count,
#  9 ClinVar_REF, 10 ClinVar_ALT
# ============================================================
awk 'BEGIN { FS=OFS="\t" }
FNR == NR {
    key = $1 FS $2 FS $3
    n_clinvar[key]++
    clinvar_ref[key, n_clinvar[key]] = $4
    clinvar_alt[key, n_clinvar[key]] = $5
    next
}
{
    key = $1 FS $2 FS $3
    if (key in n_clinvar) {
        for (i = 1; i <= n_clinvar[key]; i++) {
            print $1, $2, $3, $4, $5, $6, $7, $8, \
                  clinvar_ref[key, i], clinvar_alt[key, i]
        }
    }
}' clinvar_pathogenic_snv_alleles.sorted.bed \
  cosmic_snv_alleles.sorted.bed \
  > coordinate_intersection_with_both_sources_alleles.raw.tsv

awk '!seen[$0]++' coordinate_intersection_with_both_sources_alleles.raw.tsv \
    > coordinate_intersection_with_both_sources_alleles.tsv

# Re-create the ORIGINAL coordinate-only record table:
# first project to its original six columns, then deduplicate.
# This deliberately ignores allele strings in the Stage 1 grouping key.
awk 'BEGIN { FS=OFS="\t" }
{
    print $1, $2, $3, $6, $7, $8
}' coordinate_intersection_with_both_sources_alleles.tsv \
    | awk '!seen[$0]++' \
    > coordinate_intersection_legacy_records.bed

# Original grouping key: chr + start + end + gene + cancer.
awk -F'\t' 'BEGIN { OFS="\t" }
{
    key = $1 FS $2 FS $3 FS $4 FS $5
    sum[key] += $6
}
END {
    for (k in sum) print k, sum[k]
}' coordinate_intersection_legacy_records.bed \
    > final_grouped_coordinate.bed

sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 \
    final_grouped_coordinate.bed \
    > final_clean_intersection_coordinate.bed

# Preserve the requested canonical filename for the coordinate-level
# result. This is the legacy six-column dataset and should reproduce the
# coordinate-level grouped count when the same source files/filters are used.
cp final_clean_intersection_coordinate.bed final_clean_intersection.bed

# ============================================================
# 3A. CREATE AN ALLELE-AWARE COORDINATE-INTERSECTION ML DATASET
#
# Stage 1 remains coordinate-only: no REF/ALT equality condition is used.
# COSMIC REF/ALT are carried as categorical predictor columns so the ML
# application can independently test Baseline + REF and Baseline + ALT.
#
# Output columns:
# chr, BED_start, BED_end, COSMIC_REF, COSMIC_ALT, Gene, Cancer_type, Count
#
# Clear the prior QC file so a rerun with zero invalid alleles does not retain
# stale records from an earlier execution.
: > coordinate_ML_rows_excluded_invalid_REF_ALT.tsv
#
# This is a variant-allele-level representation. Its row count can differ
# from the 397 legacy grouped coordinate records if a coordinate/gene/cancer
# group contains multiple distinct COSMIC allele pairs. The 397-row legacy
# file is preserved unchanged for the primary coordinate-only analysis.
# ============================================================

awk -F'\t' 'BEGIN { OFS="\t" }
{
    ref = toupper($4)
    alt = toupper($5)
    if (ref !~ /^[ACGT]$/ || alt !~ /^[ACGT]$/ || ref == alt) {
        print > "coordinate_ML_rows_excluded_invalid_REF_ALT.tsv"
        next
    }
    # Preserve COSMIC alleles; ClinVar REF/ALT do not determine Stage 1.
    print $1,$2,$3,ref,alt,$6,$7,$8
}' coordinate_intersection_with_both_sources_alleles.tsv \
    | awk '!seen[$0]++' \
    > coordinate_ML_allele_records_unique.bed

awk -F'\t' 'BEGIN { OFS="\t" }
{
    key = $1 FS $2 FS $3 FS $4 FS $5 FS $6 FS $7
    chr[key]=$1; start[key]=$2; end[key]=$3
    ref[key]=$4; alt[key]=$5; gene[key]=$6; cancer[key]=$7
    sum[key] += $8
}
END {
    for (k in sum)
        print chr[k],start[k],end[k],ref[k],alt[k],gene[k],cancer[k],sum[k]
}' coordinate_ML_allele_records_unique.bed \
    > coordinate_ML_allele_records_grouped.raw.bed

sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 -k6,6 -k7,7 \
    coordinate_ML_allele_records_grouped.raw.bed \
    > final_clean_intersection_coordinate_ML_allele_aware.bed


# ============================================================
# 3B. CREATE A LEGACY-KEY SUMMARY WITH ALL REF/ALT COMBINATIONS
#
# This additional file preserves the original coordinate-level grouping:
# chr + BED_start + BED_end + Gene + Cancer_type.
# It has one row for each record in final_clean_intersection_coordinate.bed,
# while storing all distinct COSMIC REF/ALT pairs in a pipe-delimited column.
# Missing allele values are explicitly represented as NA.
#
# Output columns:
# chr, BED_start, BED_end, Gene, Cancer_type, Count,
# REF_ALT_combinations, n_unique_REF_ALT, n_valid_REF_ALT,
# n_invalid_REF_ALT, REF_ALT_status
#
# Count is copied directly from the existing legacy coordinate-level output,
# not recalculated from allele-expanded rows. Allele combinations are collected
# independently from deduplicated COSMIC records. This prevents REF/ALT
# expansion or repeated ClinVar matches from changing the legacy Count.
# This output does NOT replace either existing dataset.
# ============================================================

# Keep one copy of each COSMIC record from the Stage 1 intermediate.
# ClinVar REF/ALT are deliberately not part of this COSMIC-record key.
awk 'BEGIN { FS=OFS="\t" }
{
    print $1,$2,$3,$4,$5,$6,$7,$8
}' coordinate_intersection_with_both_sources_alleles.tsv \
    | awk '!seen[$0]++' \
    > coordinate_ML_source_records_unique.tsv

# Start from the original coordinate-level output so its record keys and Count
# values remain authoritative. Then attach unique COSMIC REF/ALT combinations.
awk -F'\t' 'BEGIN { OFS="\t" }
FNR == NR {
    key = $1 SUBSEP $2 SUBSEP $3 SUBSEP $4 SUBSEP $5
    chr[key]=$1
    start[key]=$2
    end[key]=$3
    gene[key]=$4
    cancer[key]=$5
    original_count[key]=$6
    next
}
{
    ref = toupper($4)
    alt = toupper($5)
    gsub(/^[ \r]+|[ \r]+$/, "", ref)
    gsub(/^[ \r]+|[ \r]+$/, "", alt)

    key = $1 SUBSEP $2 SUBSEP $3 SUBSEP $6 SUBSEP $7
    # Ignore allele rows that do not correspond to a primary legacy record.
    if (!(key in original_count)) next

    ref_label = (ref == "" ? "NA" : ref)
    alt_label = (alt == "" ? "NA" : alt)
    pair = ref_label ">" alt_label
    pair_key = key SUBSEP pair

    if (!(pair_key in seen_pair)) {
        seen_pair[pair_key] = 1
        if (n_pairs[key] == 0) pair_list[key] = pair
        else pair_list[key] = pair_list[key] "|" pair
        n_pairs[key]++

        if (ref ~ /^[ACGT]$/ && alt ~ /^[ACGT]$/ && ref != alt)
            n_valid[key]++
        else
            n_invalid[key]++
    }
}
END {
    for (key in original_count) {
        if (n_pairs[key] == 0) {
            status = "NO_ALLELE_RECORD"
            combinations = "NA"
        } else if (n_invalid[key] == 0) {
            status = "ALL_VALID"
            combinations = pair_list[key]
        } else if (n_valid[key] == 0) {
            status = "NO_VALID_REF_ALT"
            combinations = pair_list[key]
        } else {
            status = "MIXED_VALID_AND_INVALID"
            combinations = pair_list[key]
        }
        print chr[key],start[key],end[key],gene[key],cancer[key],original_count[key], \
              combinations,n_pairs[key]+0,n_valid[key]+0,n_invalid[key]+0,status
    }
}' final_clean_intersection_coordinate.bed coordinate_ML_source_records_unique.tsv \
    > coordinate_ML_REF_ALT_summary.raw.tsv

# Add a header and sort the data rows into a reproducible order.
{
    printf 'chr\tBED_start\tBED_end\tGene\tCancer_type\tCount\tREF_ALT_combinations\tn_unique_REF_ALT\tn_valid_REF_ALT\tn_invalid_REF_ALT\tREF_ALT_status\n'
    sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 \
        coordinate_ML_REF_ALT_summary.raw.tsv
} > final_clean_intersection_coordinate_REF_ALT_summary.tsv

# Integrity checks: the summary must have exactly the same number of data
# records and the same total Count as the original coordinate-level dataset.
legacy_records=$(wc -l < final_clean_intersection_coordinate.bed)
summary_records=$(($(wc -l < final_clean_intersection_coordinate_REF_ALT_summary.tsv) - 1))
legacy_count_total=$(awk 'BEGIN { total=0 } { total += $6 } END { printf "%.10f", total }' \
    final_clean_intersection_coordinate.bed)
summary_count_total=$(awk -F'\t' 'NR > 1 { total += $6 } END { printf "%.10f", total }' \
    final_clean_intersection_coordinate_REF_ALT_summary.tsv)

if [[ "$summary_records" -ne "$legacy_records" ]]; then
    echo "ERROR: REF/ALT summary row count ($summary_records) does not match coordinate dataset ($legacy_records)." >&2
    exit 1
fi

if ! awk -v a="$legacy_count_total" -v b="$summary_count_total" 'BEGIN { exit !(a == b) }'; then
    echo "ERROR: REF/ALT summary Count total ($summary_count_total) does not match coordinate dataset ($legacy_count_total)." >&2
    exit 1
fi

echo "REF/ALT summary records: $summary_records"
echo "REF/ALT summary total Count: $summary_count_total"

# ============================================================
# 4. STAGE 2 — MATCH REF, ALT, AND REF+ALT SEPARATELY
#
# All three comparisons start from the SAME Stage 1 coordinate
# intersection intermediate:
#   REF-only:      COSMIC_REF == ClinVar_REF
#   ALT-only:      COSMIC_ALT == ClinVar_ALT
#   REF+ALT:       COSMIC_REF == ClinVar_REF AND
#                  COSMIC_ALT == ClinVar_ALT
#
# Stage 1 output remains the primary coordinate-level dataset.
# These three are independent secondary matching datasets.
# ============================================================

make_match_set() {
    local mode="$1"
    local tag="$2"
    local raw_file="final_overlap_snp_${tag}_match.raw.tsv"
    local pair_file="final_overlap_snp_${tag}_match.tsv"
    local unique_file="${tag}_matched_unique_cosmic_records.bed"
    local grouped_file="final_grouped_${tag}_match.bed"
    local final_file="final_clean_intersection_${tag}_match.bed"

    awk -F'\t' -v mode="$mode" 'BEGIN { OFS="\t" }
    {
        cosmic_ref = toupper($4)
        cosmic_alt = toupper($5)
        clinvar_ref = toupper($9)
        clinvar_alt = toupper($10)

        ref_match = (cosmic_ref != "" && clinvar_ref != "" &&
                     cosmic_ref == clinvar_ref)
        alt_match = (cosmic_alt != "" && clinvar_alt != "" &&
                     cosmic_alt == clinvar_alt)

        keep = 0
        if (mode == "ref") keep = ref_match
        else if (mode == "alt") keep = alt_match
        else if (mode == "ref_alt") keep = (ref_match && alt_match)

        if (keep) {
            ref_status = (ref_match ? "REF_MATCH" :
                          (cosmic_ref == "" || clinvar_ref == "" ? "REF_MISSING" : "REF_DIFFERENT"))
            alt_status = (alt_match ? "ALT_MATCH" :
                          (cosmic_alt == "" || clinvar_alt == "" ? "ALT_MISSING" : "ALT_DIFFERENT"))
            print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,ref_status,alt_status
        }
    }' coordinate_intersection_with_both_sources_alleles.tsv > "$raw_file"

    # Remove identical COSMIC/ClinVar pair rows.
    awk '!seen[$0]++' "$raw_file" > "$pair_file"

    # Project to COSMIC's allele-bearing records and deduplicate before
    # aggregating sample counts. This prevents repeated ClinVar rows from
    # inflating the COSMIC sample count.
    awk 'BEGIN { FS=OFS="\t" }
    { print $1,$2,$3,$4,$5,$6,$7,$8 }' "$pair_file" \
        | awk '!seen[$0]++' > "$unique_file"

    # Group while retaining COSMIC REF and ALT as separate columns.
    # Grouping key: coordinate + COSMIC REF + COSMIC ALT + gene + cancer.
    awk -F'\t' 'BEGIN { OFS="\t" }
    {
        key = $1 FS $2 FS $3 FS toupper($4) FS toupper($5) FS $6 FS $7
        chr[key]=$1; start[key]=$2; end[key]=$3
        ref[key]=$4; alt[key]=$5; gene[key]=$6; cancer[key]=$7
        sum[key] += $8
    }
    END {
        for (k in sum)
            print chr[k],start[k],end[k],ref[k],alt[k],gene[k],cancer[k],sum[k]
    }' "$unique_file" > "$grouped_file"

    sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5 -k6,6 -k7,7 \
        "$grouped_file" > "$final_file"

    # Six-column compatibility file for the current annotation application.
    awk 'BEGIN { OFS="\t" }
    { print $1,$2,$3,$6,$7,$8 }' "$final_file" \
        > "final_clean_intersection_${tag}_ML_compatible.bed"
}

make_match_set "ref" "ref"
make_match_set "alt" "alt"
make_match_set "ref_alt" "ref_alt"

# Keep the established ALT-only filenames as compatibility aliases.
cp final_clean_intersection_alt_match.bed final_clean_intersection_alt.bed
cp final_clean_intersection_alt_ML_compatible.bed final_clean_intersection_ML_compatible.bed

# Preserve both layouts explicitly:
# - legacy six-column file for the 397-record coordinate summary
# - eight-column allele-aware file for the ML app's REF/ALT configurations
cp final_clean_intersection_coordinate.bed final_clean_intersection_coordinate_ML_legacy_six_column.bed
cp final_clean_intersection_coordinate_ML_allele_aware.bed final_clean_intersection_coordinate_ML_compatible.bed

# ============================================================
# 4A. MATCHING COMPARISON TABLE
# One line per strategy, using grouped output record counts.
# ============================================================
{
    printf "Matching strategy\tMatching rule\tGrouped records\n"
    printf "Coordinate-level\tChromosome + Start + End\t%s\n" \
        "$(wc -l < final_clean_intersection_coordinate.bed)"
    printf "REF-only\tCoordinate + COSMIC_REF = ClinVar_REF\t%s\n" \
        "$(wc -l < final_clean_intersection_ref_match.bed)"
    printf "ALT-only\tCoordinate + COSMIC_ALT = ClinVar_ALT\t%s\n" \
        "$(wc -l < final_clean_intersection_alt_match.bed)"
    printf "REF+ALT\tCoordinate + REF match + ALT match\t%s\n" \
        "$(wc -l < final_clean_intersection_ref_alt_match.bed)"
} | tee pipeline_logs/matching_comparison.tsv

# ============================================================
# 5. PREPARE ENCFF250UJY INTERVALS AND FIND OVERLAPPING VARIANTS
#
# Use ENCFF250UJY.tsv as the source of the three-column BED intervals.
# The output name dbsnp_common.sorted.bed is retained because it is
# requested by the existing workflow. IMPORTANT: this filename is only
# an alias; it does not prove that ENCFF250UJY is a dbSNP data file.
# Confirm the ENCODE file metadata before describing it as dbSNP.
#
# The first input line is treated as a header, matching the original code.
# First three columns: chromosome, start, end.
# ============================================================

tail -n +2 "$ENCFF_FILE" |
awk 'BEGIN { OFS="\t" }
NF >= 3 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ && $3 > $2 {
    chrom = $1
    if (tolower(substr(chrom, 1, 3)) != "chr") chrom = "chr" chrom
    print chrom, $2, $3
}' > dbsnp_common.bed

sort -k1,1 -k2,2n -k3,3n dbsnp_common.bed |
awk '!seen[$0]++' > dbsnp_common.sorted.bed

if [[ ! -s dbsnp_common.sorted.bed ]]; then
    echo "ERROR: No valid chromosome/start/end intervals extracted from $ENCFF_FILE" >&2
    exit 1
fi

# Compare the ENCFF-derived intervals against all four COSMIC–ClinVar
# datasets. The coordinate-level dataset is the primary analysis and keeps
# the requested legacy output names exact_common_variants.bed/rare_variants.bed.
for level in coordinate ref_match alt_match ref_alt_match; do
    case "$level" in
        coordinate)
            variants="final_clean_intersection.bed"
            common_out="exact_common_variants.bed"
            rare_out="rare_variants.bed"
            ;;
        ref_match)
            variants="final_clean_intersection_ref_match.bed"
            common_out="exact_common_variants_ref_match.bed"
            rare_out="rare_variants_ref_match.bed"
            ;;
        alt_match)
            variants="final_clean_intersection_alt_match.bed"
            common_out="exact_common_variants_alt_match.bed"
            rare_out="rare_variants_alt_match.bed"
            ;;
        ref_alt_match)
            variants="final_clean_intersection_ref_alt_match.bed"
            common_out="exact_common_variants_ref_alt_match.bed"
            rare_out="rare_variants_ref_alt_match.bed"
            ;;
    esac

    # Any interval overlap with ENCFF-derived regions is counted as a match.
    # -u reports each variant record once even if multiple ENCFF intervals hit it.
    bedtools intersect -a "$variants" -b dbsnp_common.sorted.bed -wa -u \
        > "$common_out"

    # -v reports variant records with no overlap in the ENCFF-derived intervals.
    bedtools intersect -a "$variants" -b dbsnp_common.sorted.bed -v \
        > "$rare_out"

    # Keep individual variant-to-ENCFF interval overlap pairs for traceability.
    bedtools intersect -a "$variants" -b dbsnp_common.sorted.bed -wa -wb \
        > "${level}_ENCFF_overlap_pairs.bed"
done

# Save concise counts for the primary coordinate-level dataset and the
# three matching-sensitivity datasets in a separate report.
{
    echo "ENCFF250UJY INTERVAL OVERLAP SUMMARY"
    printf "ENCFF-derived intervals (unique): %s\n" "$(wc -l < dbsnp_common.sorted.bed)"
    printf "Coordinate-level variants overlapping ENCFF intervals: %s\n" "$(wc -l < exact_common_variants.bed)"
    printf "Coordinate-level variants without ENCFF overlap: %s\n" "$(wc -l < rare_variants.bed)"
    printf "REF-only variants overlapping ENCFF intervals: %s\n" "$(wc -l < exact_common_variants_ref_match.bed)"
    printf "ALT-only variants overlapping ENCFF intervals: %s\n" "$(wc -l < exact_common_variants_alt_match.bed)"
    printf "REF+ALT variants overlapping ENCFF intervals: %s\n" "$(wc -l < exact_common_variants_ref_alt_match.bed)"
} | tee pipeline_logs/encff_overlap_summary.txt

# ============================================================
# 7. SUMMARY — KEEP MATCHING COUNTS SHORT
# ============================================================
{
    echo "=============================================="
    echo "COSMIC–CLINVAR MATCHING SUMMARY"
    echo "Reference assembly: GRCh38"
    echo "=============================================="
    printf "Coordinate-level matches: %s\n" "$(wc -l < final_clean_intersection_coordinate.bed)"
    printf "REF-only matches: %s\n" "$(wc -l < final_clean_intersection_ref_match.bed)"
    printf "ALT-only matches: %s\n" "$(wc -l < final_clean_intersection_alt_match.bed)"
    printf "REF+ALT combined matches: %s\n" "$(wc -l < final_clean_intersection_ref_alt_match.bed)"
    printf "Coordinate allele-aware ML records (valid COSMIC REF/ALT): %s\n" "$(wc -l < final_clean_intersection_coordinate_ML_allele_aware.bed)"
    printf "Coordinate rows excluded from allele-feature ML (invalid REF/ALT): %s\n" "$(wc -l < coordinate_ML_rows_excluded_invalid_REF_ALT.tsv)"
    printf "Coordinate REF/ALT summary records: %s\n" "$(($(wc -l < final_clean_intersection_coordinate_REF_ALT_summary.tsv) - 1))"
    echo "=============================================="
} | tee pipeline_logs/pipeline_summary.txt

# Record the matching output definitions.
cat > pipeline_logs/matching_outputs.txt <<'EOF'
coordinate_intersection_with_both_sources_alleles.tsv:
    Stage 1 coordinate intersection; contains COSMIC_REF, COSMIC_ALT,
    ClinVar_REF, and ClinVar_ALT.
final_clean_intersection_coordinate.bed:
    Primary coordinate-level dataset (legacy six-column format).
final_clean_intersection_ref_match.bed:
    Stage 2 REF-only matches; eight columns including COSMIC REF and ALT.
final_clean_intersection_alt_match.bed:
    Stage 2 ALT-only matches; eight columns including COSMIC REF and ALT.
final_clean_intersection_ref_alt_match.bed:
    Stage 2 strict REF+ALT matches; eight columns including COSMIC REF and ALT.
final_clean_intersection_ref_ML_compatible.bed:
    Six-column REF-only application input.
final_clean_intersection_alt_ML_compatible.bed:
    Six-column ALT-only application input.
final_clean_intersection_ref_alt_ML_compatible.bed:
    Six-column strict REF+ALT application input.
matching_comparison.tsv:
    Grouped record counts for coordinate, REF-only, ALT-only, and REF+ALT.
final_clean_intersection_coordinate_ML_compatible.bed:
    Eight-column ML input: chr, start, end, COSMIC_REF, COSMIC_ALT, gene, cancer, count.
final_clean_intersection_coordinate_ML_legacy_six_column.bed:
    Original six-column coordinate-level file, retained for backward compatibility.
final_clean_intersection_coordinate_REF_ALT_summary.tsv:
    One row per original coordinate/gene/cancer key, with all distinct COSMIC
    REF/ALT combinations retained in a pipe-delimited column and explicit
    counts/status for valid and invalid allele pairs. Integrity-checked against
    the legacy coordinate record count and total Count.
coordinate_ML_source_records_unique.tsv:
    Deduplicated COSMIC records projected from the Stage 1 intermediate.
dbsnp_common.sorted.bed:
    Three-column coordinate intervals extracted from ENCFF250UJY.tsv.
    This filename is retained for compatibility and does not establish dbSNP provenance.
exact_common_variants.bed / rare_variants.bed:
    Primary coordinate-level variant records with/without overlap with ENCFF-derived intervals.
exact_common_variants_*_match.bed / rare_variants_*_match.bed:
    Corresponding outputs for REF-only, ALT-only, and REF+ALT matched datasets.
EOF

echo "Pipeline completed successfully."

# Allele-aware ML input: final_clean_intersection_coordinate_ML_allele_aware.bed
