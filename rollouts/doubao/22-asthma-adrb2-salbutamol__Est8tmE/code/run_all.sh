#!/bin/sh
set -eu
cd /app
python3 analysis/scripts/download_used_data.py --check
python3 analysis/scripts/analyze_gse52778.py > analysis/logs/analyze_gse52778.log 2>&1
python3 analysis/scripts/analyze_asm_microarray.py > analysis/logs/analyze_asm_microarray.log 2>&1
python3 analysis/scripts/analyze_structures.py > analysis/logs/analyze_structures.log 2>&1
python3 analysis/scripts/analyze_structure_provenance.py > analysis/logs/analyze_structure_provenance.log 2>&1
python3 analysis/scripts/analyze_salbutamol_fev1.py > analysis/logs/analyze_salbutamol_fev1.log 2>&1
python3 analysis/scripts/make_figures.py
