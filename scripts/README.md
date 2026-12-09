# scripts

Data preparation, permutation tests, figures and statistical checks. Input files go in
`references/` (see `references/README.txt`). The shell scripts need bash, awk and bedtools
(Linux, macOS or WSL on Windows) and read and write files in the current folder, so run them
from `references/`, for example `cd references && bash ../scripts/cancer.sh`.

| File | What it does | Thesis |
|---|---|---|
| `cancer_coordinate_ref_alt_matching_with_ENCFF_and_ML_alleles_updated.sh` | Final pipeline. Stage 1 intersects pathogenic ClinVar SNVs and COSMIC CMC records by coordinate (397 records); Stage 2 keeps records whose REF and ALT agree in both sources (271 allele-confirmed records). Writes the files loaded by the tool. | Shared set; allele sensitivity set |
| `cancer.sh` | First pipeline. Writes `clinvar_snv.bed`, `cosmic_snv.bed` and the 397-record `final_clean_intersection.bed`. Steps 8–14 were exploratory and are not reported. | Fisher test inputs (Table 5.6) |
| `random_test.sh` | Steps 1–5 build the merged COSMIC–ClinVar background pool (`merged_unique_mutations.bed`). Steps 6–15 make one unseeded trial draw and were not used for reported results. | Background pool for the RegulomeDB test |
| `random_background_analysis_regulome.ipynb` | 1,000 random draws of 397 records from the background pool, intersected with RegulomeDB positions. | RegulomeDB permutation test |
| `random_background_analysis_rbp.ipynb` | Gene- and exon-part-matched background for the eCLIP overlap (1,000 sets, seed 42). | RBP permutation test |
| `genomic_context_exonic.ipynb` | Labels each record exonic, intronic or intergenic with GENCODE v49. | All 397 records exonic |
| `Fig3_2_class_distribution.ipynb` | Records, genes and annotation coverage per cancer type. | Fig. 3.2 |
| `plot_coordinate_grouped_heatmap_roc.ipynb` | Confusion matrices, per-class metrics and one-vs-rest ROC curves from the pooled out-of-fold predictions. | Figs 5.1–5.3 |
| `tss/` | eCLIP download, TSS windows and TSS RegulomeDB and RBP mapping notebooks. | TSS analysis |
| `statistical_checks/` | Model comparison and robustness checks; see its README. | Tables 5.13–5.15 |

## Order

1. `cancer_coordinate_ref_alt_matching_with_ENCFF_and_ML_alleles_updated.sh`, then `cancer.sh` and `random_test.sh`
2. Load the 397-record file in the tool (`app/`), run the analyses and export the results to `results/`;
   export the annotated CSV to `references/genomic_mutation_annotations.csv`
3. The notebooks, then `statistical_checks/`
