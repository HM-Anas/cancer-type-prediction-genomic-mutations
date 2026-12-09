# results

Exported results reported in Chapter 5 of the thesis.

| Folder | Contents | Thesis |
|---|---|---|
| `cancer_type_prediction/` | Primary run (coordinate-grouped 10-fold CV): model metrics, per-fold and per-class results, confusion matrix, pooled out-of-fold probabilities | Tables 5.8, 5.9; Figs 5.1–5.3 |
| `allele_sensitivity/` | Same outputs for the 271 allele-confirmed records | Table 5.12 |
| `mutation_coverage/` | Annotation coverage summary for the 397 records | |
| `statistical_analysis/` | Fisher exact tests and the matched leave-out test | Table 5.6 |
| `figures/` | Thesis figures and the tables behind them (made by the notebooks in `scripts/`) | Figs 3.2, 5.1–5.3 |
| `genomic_context/` | Exonic / intronic / intergenic counts (`scripts/genomic_context_exonic.ipynb`) | "All 397 records are exonic" |
