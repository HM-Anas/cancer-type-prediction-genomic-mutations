# Statistical checks and model comparison (thesis Chapter 5, Sections 5.7.4–5.7.6)

These scripts produce Tables 5.13, 5.14 and 5.15 of the thesis. Put this folder in the
repository as `scripts/statistical_checks/`.

## Input

`genomic_mutation_annotations.csv`: the CSV exported from the annotation tool
("Export annotated CSV") after loading the 397-record shared mutation file. Put it in
`references/` (or in this folder), or set the environment variable `ANNOTATED_CSV` to its path. The file contains COSMIC
fields, so it is not included in the repository (COSMIC licence); regenerate it with the tool.

`prep.py` repeats the tool's filtering (cancer types with at least 10 coordinates: 215 records,
11 types), features, fold designs and gradient boosting settings, so all scripts use exactly
the same data and folds as the tool.

## Which script produces which result

| Thesis result | Script | Output |
|---|---|---|
| Table 5.13: six algorithms, configurations A/C/E, three fold designs; "Fixed settings" column of Table 5.15 | `run_models.py` | `res_models.pkl` |
| Table 5.13: training times | `timing.py` | `timing.json` |
| Table 5.14, row 1: single run, seed 42 (same as Table 5.8) | `run_models.py` (or the tool) | `res_models.pkl` |
| Table 5.14, row 2: repeated CV, 10 seeds, with the gene-lookup rule | `extra.py` (part 1) | `res_extra.pkl` |
| Table 5.14, row 3: nested CV (configuration chosen in inner folds) | `extra.py` (part 3) | `res_extra.pkl` |
| Table 5.14, row 4: label permutation, 1,000 runs | `perm.py` | `perm.json` (thesis values: `perm_1000.json`) |
| Table 5.14, row 5: corrected resampled t-test (Nadeau and Bengio), 100 folds | `repcv.py`, then `corrected_ttest.py` | `repcv.pkl`, printed results |
| Table 5.14, row 6: 1 Mb region-grouped CV | `extra.py` (part 2) | `res_extra.pkl` |
| Table 5.15: nested-CV tuning of the six algorithms (12 candidate settings each) and the class-weighting check | `tune.py` | `tune.pkl` |
| Section 5.7.6: permutation feature importance | `featimp.py` | printed results |

`models.py` defines the six algorithms (gradient boosting, logistic regression, random forest,
XGBoost, SVM with RBF kernel, k-nearest neighbours) and the majority-class and gene-lookup rules.

## Run order

```
python run_models.py
python timing.py
python extra.py
python perm.py            # about 1,000 x 8 s; can be stopped and restarted
python repcv.py
python corrected_ttest.py
python tune.py            # the longest step; can be stopped and restarted
python featimp.py
```

Seeds: 42 for the fold assignment, all models and the tuning search; 0 to 9 for the repeated
runs; 1000 + i for permutation i.

Requirements: Python 3, pandas, numpy, scikit-learn (1.9.1 in the thesis), xgboost, scipy, joblib.
