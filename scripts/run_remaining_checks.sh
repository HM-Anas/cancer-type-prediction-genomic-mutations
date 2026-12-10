#!/usr/bin/env bash
# =============================================================
# Run the remaining statistical checks (thesis Tables 5.14-5.15)
#   repcv -> corrected_ttest -> tune -> featimp
#
# Put this file in:  Anas_Thesis_Final/Scripts/statistical_checks/
# Run from Ubuntu (WSL):
#   bash run_remaining_checks.sh          # remaining checks only
#   bash run_remaining_checks.sh all      # every check from the start
#
# Safe to re-run after a power cut:
#   - repcv is skipped if repcv.pkl already holds all 10 seeds
#   - tune skips algorithms that are already finished (tune.pkl)
#   - perm.json (1,000 permutations) is reused when "all" is given
# All output is added to all_results.log in this folder.
# =============================================================

set -uo pipefail

# --- folder of this script (statistical_checks) ---
cd "$(dirname "$(readlink -f "$0")")" || exit 1

# --- annotated mutation file (397 records exported from the tool) ---
DATA_DIR="/mnt/c/Users/Home/Desktop/Anas_Thesis_Final/Primary_Run/Genomic_Annotation"
if [[ -z "${ANNOTATED_CSV:-}" ]]; then
    if [[ -f "$DATA_DIR/genomic_mutation_annotations.csv" ]]; then
        ANNOTATED_CSV="$DATA_DIR/genomic_mutation_annotations.csv"
    else
        # fall back to any matching CSV in that folder
        ANNOTATED_CSV="$(ls "$DATA_DIR"/genomic_mutation_annotations*.csv 2>/dev/null | head -1)"
    fi
fi
if [[ -z "$ANNOTATED_CSV" || ! -f "$ANNOTATED_CSV" ]]; then
    echo "ERROR: genomic_mutation_annotations.csv not found in:"
    echo "       $DATA_DIR"
    echo "Set it yourself, e.g.:  ANNOTATED_CSV=/path/to/file.csv bash $0"
    exit 1
fi
export ANNOTATED_CSV
echo "Data file: $ANNOTATED_CSV"

# --- checks before starting ---
python -c "import pandas, numpy, sklearn, xgboost, scipy, joblib" 2>/dev/null || {
    echo "ERROR: a Python package is missing. Install with:"
    echo "       python -m pip install xgboost scikit-learn scipy joblib pandas"
    exit 1
}
n=$(python -c "from prep import *; print(len(load()))") || { echo "ERROR: could not load the data file."; exit 1; }
echo "Records loaded: $n (expected 215)"

# --- which steps to run ---
if [[ "${1:-}" == "all" ]]; then
    [[ -f timing.json && ! -f timing_thesis.json ]] && cp timing.json timing_thesis.json
    STEPS=(run_models timing extra perm repcv corrected_ttest tune featimp)
else
    STEPS=(repcv corrected_ttest tune featimp)
fi

repcv_done() {
    [[ -f repcv.pkl ]] && python -c "import pickle,sys; r=pickle.load(open('repcv.pkl','rb')); sys.exit(0 if len(r['ntr'])>=100 else 1)" 2>/dev/null
}

{
    echo ""
    echo "############ run started $(date '+%Y-%m-%d %H:%M') ############"
    for s in "${STEPS[@]}"; do
        if [[ "$s" == "repcv" ]] && repcv_done; then
            echo "===== repcv: already complete (10 seeds in repcv.pkl), skipped"
            continue
        fi
        echo "===== $s  ($(date '+%H:%M'))"
        if ! python "$s.py"; then
            echo "!!!!! $s stopped with an error; later steps that need it may fail"
        fi
    done
    echo "############ run finished $(date '+%Y-%m-%d %H:%M') ############"
} 2>&1 | tee -a all_results.log

echo ""
echo "Key lines (compare with thesis Tables 5.14-5.15):"
grep -E "vs .*corrected p|RESULT|mean fold acc|observed " all_results.log | tail -20
