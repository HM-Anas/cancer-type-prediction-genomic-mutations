REFERENCE FILES (GRCh38)
========================

Included in the repository
--------------------------
TSS_plus_minus_10kb_sorted.bed
    Transcript-level windows of +/-10 kb around GENCODE v49 transcription start sites.
hg38.chrom.sizes
    Chromosome sizes for GRCh38/hg38.
clinvar_snv.bed
    Pathogenic single-base ClinVar variants (GRCh38) made by scripts/cancer.sh; observed
    dataset of the Fisher test (Table 5.6).

Not included: download and place in this folder
-----------------------------------------------
clinvar_variant_summary.txt
    ClinVar variant_summary.txt.gz, 5 February 2026 release
    (https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/), unzipped.
gencode.v49.annotation.gtf.gz (and the unzipped .gtf)
    GENCODE Release 49 comprehensive annotation, GRCh38 (https://www.gencodegenes.org/human/release_49.html).
ENCFF250UJY.tsv
    RegulomeDB score file (dbSNP v153 positions), ENCODE accession ENCFF250UJY (https://www.encodeproject.org/).
merged_proteins/HepG2/, merged_proteins/K562/
    ENCODE eCLIP peak files (BED, GRCh38), one merged peak file per RBP and cell line.

Not included: COSMIC licence
----------------------------
cmc_export.tsv
    COSMIC Cancer Mutation Census v103 (GRCh38); requires registration and a licence.
Files derived from it are regenerated with the scripts in scripts/ and are not redistributed:
final_clean_intersection*.bed (397 shared records and the 271 allele-confirmed records),
the RegulomeDB and RBP site files, merged_unique_mutations.bed (background pool) and
genomic_mutation_annotations.csv (annotated export from the tool).
