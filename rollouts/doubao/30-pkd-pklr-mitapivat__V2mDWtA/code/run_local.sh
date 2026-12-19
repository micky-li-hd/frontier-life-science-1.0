#!/bin/sh
# Recompute derived tables from the saved raw/near-raw files; no network access.
set -eu
cd "$(dirname "$0")/.."
python analysis/analyze_genetics.py > logs/analyze_genetics_rerun.log
python analysis/analyze_structures.py > logs/analyze_structures_rerun.log
python analysis/analyze_overlap.py > logs/analyze_overlap_rerun.log
python analysis/analyze_submissions.py > logs/analyze_submissions_rerun.log
python analysis/analyze_clinical_results.py > logs/analyze_clinical_results_rerun.log
python analysis/verify_key_results.py > logs/verify_key_results.log
printf 'Local analysis pipeline completed; see data/processed/key_results.json\n'
