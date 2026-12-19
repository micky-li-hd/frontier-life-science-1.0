#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p analysis/logs analysis/tables proof
python3 analysis/download_inputs.py | tee analysis/logs/download_inputs.log
python3 analysis/structure_inventory.py | tee analysis/logs/structure_inventory.log
python3 analysis/structure_contacts.py | tee analysis/logs/structure_contacts.log
python3 analysis/parse_clinvar.py | tee analysis/logs/parse_clinvar.log
python3 analysis/annotate_clinvar_vep.py | tee analysis/logs/annotate_clinvar_vep.log
python3 analysis/fetch_gnomad_region.py | tee analysis/logs/fetch_gnomad_region.log
python3 analysis/analyze_disease_variants.py | tee analysis/logs/analyze_disease_variants.log
python3 analysis/analyze_gwas_locus.py | tee analysis/logs/analyze_gwas_locus.log
python3 analysis/compare_motor_conformations.py | tee analysis/logs/compare_motor_conformations.log
python3 analysis/analyze_force.py | tee analysis/logs/analyze_force.log
python3 analysis/build_report.py | tee analysis/logs/build_report.log
