# Machine Learning Based Cancer Type Prediction Using Integrated Public Cancer Mutation Datasets

Code, reference files and results for the MS thesis of Hafiz Muhammad Anas (CT-071/2025),
MS Computer Science and Information Technology, NED University of Engineering and Technology,
Karachi (Fall 2026). Supervisor: Dr. Muhammed Umer Farooq. Co-supervisor: Dr. Nisar Ahmed Shar.

Release **v1.0.0** is the version associated with the results reported in the thesis.

## Summary

Pathogenic GRCh38 single-nucleotide variants from ClinVar were intersected with the COSMIC Cancer
Mutation Census, giving 397 shared records at 371 coordinates (271 records with matching REF and ALT
alleles). The records were annotated with GENCODE, RegulomeDB and ENCODE eCLIP RNA-binding-protein
peaks, and gradient boosting predicted cancer type for the 215 records in 11 cancer types with at
least 10 coordinates, evaluated with 10-fold coordinate-grouped cross-validation.

## Repository layout

| Folder | Contents |
|---|---|
| `app/` | Genomic Mutation Annotation Tool (Python, tkinter): annotation, enrichment tests and cancer-type classification |
| `references/` | Public reference files and download instructions (`references/README.txt`) |
| `scripts/` | Data preparation scripts, permutation-test and figure notebooks, TSS notebooks and `statistical_checks/`; see `scripts/README.md` |
| `results/` | Exported results reported in Chapter 5; see `results/README.md` |

## Data availability

ClinVar, GENCODE, RegulomeDB and ENCODE data are public; sources and versions are in
`references/README.txt` and Table 3.1 of the thesis. COSMIC data are licensed and are **not**
redistributed: no file containing COSMIC records is included. With a COSMIC licence, rebuild them
with the scripts in `scripts/`.

## Requirements

Python 3.11 (`pip install -r requirements.txt`); bash, awk and bedtools for the shell scripts.
Start the tool with `python app/Genomic_Mutation_Annotation_Tool_COORDINATE_GROUPED_PRIMARY.py`.
