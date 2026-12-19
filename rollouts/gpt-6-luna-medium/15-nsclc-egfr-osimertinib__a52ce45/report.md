# EGFR and osimertinib in lung adenocarcinoma

## Evidence and scope

I analyzed public Cell Model Passports mutation and model annotations, Project Score combined Sanger/Broad CRISPR fitness measurements, GDSC2 fitted drug-response measurements, and RCSB deposited coordinates. Code is in `/app/analysis/` and command outputs are in `analysis/logs/`. The analysis uses existing observations only.

## Disease to target

**Strength — controlled gene perturbation with a small, non-isogenic genotype comparison.** I selected models annotated Lung Adenocarcinoma, joined by SIDM model ID, and averaged QC-passing screen measurements per model and gene across available sources. I classified the exact recorded p.E746_A750delELREA and p.L858R calls as the activating group. The reference had a coding mutation recorded somewhere in the mutation summary and no EGFR call. Models with another EGFR call alone or without such evidence of profiling were excluded. This reference is an imperfect proxy for wild type, since absence of a call does not establish complete sequence coverage. Additional EGFR calls in the activating group were retained.

The Project Score fold-change fitness values were lower for the three activating models than for the 34 reference models in median, −2.5045 versus 0.1925. The median difference was −2.6969 (bootstrap 95% interval −2.9572 to 0.1872), with two-sided Mann–Whitney p = 0.1323. Lower fitness values indicate depletion following knockout. PC-14 (deletion) scored −2.5045, NCI-H1975 (L858R plus T790M) −2.7216, and HCC-827 (deletion) 0.3088. Thus the deletion evidence is heterogeneous in this screen. The KRAS knockout control had medians 0.0310 and −0.9531, while the broadly essential RPL5 control had medians −2.9522 and −2.8961. These controls show that the EGFR pattern is not simply a universal depletion shift. They do not remove differences in genetic background or screen performance.

The data support preferential EGFR dependence in some mutant models, with limited precision and no demonstration that every mutant model depends on EGFR or that all wild-type models do not. Gene knockout is a perturbation, but mutation status was observed across different cell lines. Establishing that the activating allele creates the dependency would require matched isogenic allele introduction and correction, multiple independent guides, and rescue with guide-resistant EGFR, with comparable screening quality and measured growth. The observed calls cover the canonical deletion, not every exon 19 deletion.

## Target to drug

**Direct engagement — structural measurement.** PubChem identity record CID 71496458 and RCSB ligand YY3 share InChIKey DUYJMQONPNNFPI-UHFFFAOYSA-N. In the X-ray structure 6JWL, the EGFR construct is annotated L858R. Using deposited atom coordinates, I measured 1.8014 Å between ligand C9 and Cys797 SG in chain A. The deposit also records a covalent connection. This supports direct engagement through a covalent adduct in this construct. In 4ZAU, the inspected residues are Thr790, Cys797 and Leu858. Its chain A C9–SG distance is 3.3502 Å and it has no recorded covalent connection. The ligand is present in that structure too. A snapshot and absence of a modeled bond cannot establish relative affinity or reaction rate. The structures differ in experimental context and may differ in construct and crystal conditions. No corresponding canonical exon 19 deletion structure was analyzed.

**Functional selectivity — controlled drug perturbation across models, with independent structural convergence for L858R engagement.** In GDSC2 lung adenocarcinoma, the four activating models had median osimertinib LN_IC50 −3.2882 versus 2.1213 in 48 reference models. The median difference bootstrap interval was −5.9016 to −4.6447 and two-sided Mann–Whitney p = 0.00000739. Median AUC was 0.5196 versus 0.9554. The deletion models PC-14 and HCC-827 had LN_IC50 −3.3044 and −3.5907, and the L858R models H3255 and NCI-H1975 had −2.5234 and −3.2721. The camptothecin control showed medians −1.0152 and −1.8414 in the same group sizes, p = 0.5617. Gefitinib and erlotinib also showed lower medians in the activating group. The comparison supports preferential cellular response, with small mutant sample size and possible background confounding. Fitted IC50 values can extend outside the tested concentration range and should be interpreted cautiously. Cellular viability reflects uptake, growth and other targets as well as EGFR inhibition.

These observations do not directly measure mutant versus wild-type biochemical selectivity. The crystal structures show engagement and the cell data show differential response. Matched purified wild-type, L858R and exon 19 deletion EGFR measurements of binding and time-dependent inhibition, with comparable conditions and replication, would be needed to quantify molecular selectivity. Cellular target occupancy and signaling measurements in isogenic models would further connect engagement to growth inhibition.

## Processing and reproducibility

Public download index https://cellmodelpassports.sanger.ac.uk/downloads supplied the following files under https://cog.sanger.ac.uk/cmp/download/

- `model_list_20261013.csv`
- `mutations_summary_20260724.zip`
- `Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip`

GDSC2 fitted response file https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx was joined by SANGER_MODEL_ID. I averaged duplicate model rows per drug. I used the published screen fitness and fitted response values as provided, without re-estimating guide effects or dose curves. The CRISPR and drug cohorts differ. The script `analyze.py` computes two-sided Mann–Whitney tests and percentile intervals from 5,000 independent within-group bootstrap resamples with a fixed random seed. These are exploratory unadjusted comparisons. The mutation summary does not certify complete wild-type coverage. The bootstrap does not account for shared cell-line ancestry or measurement error.

Coordinates came from https://files.rcsb.org/download/4ZAU.cif and https://files.rcsb.org/download/6JWL.cif. Other YY3-containing entries were located by RCSB ligand-component search and inspected in `structures.py`. `verify.py` checks ligand identity and calculates chain A distances. `controls.py` compares other drugs and prints the mutant calls. Tables in `analysis/tables/` retain model-level values. Run `python analysis/analyze.py`, `python analysis/controls.py`, and `python analysis/verify.py` from /app with the downloaded data in `data/raw/`.

## Overall conclusion

The chain has convergent support from genetic perturbation, cellular drug response and direct structural engagement. The strongest direct observation is the L858R construct adduct. The disease dependency comparison remains small and non-isogenic, and molecular mutant-over-wild-type selectivity is supported indirectly by cellular response here. A quantitative biochemical selectivity claim and allele-specific causation remain unresolved by these analyses.
