# EGFR activating mutations and osimertinib: evidence reconstruction

Analysis date: 2026-12-18. All measurements below were recomputed from the downloaded files in `/app/data`; code, logs, and machine-readable results are in `/app/analysis`.

## Bottom line

| Link | Strongest evidence reached | Assessment |
|---|---|---|
| EGFR exon-19 deletion/L858R → EGFR dependency in lung adenocarcinoma | Gene-specific RNAi and CRISPR perturbation across large cell-line panels, with WT controls, copy-number sensitivity analysis, and leave-one-out analysis | **Moderate evidence for enrichment, not proof of an allele-created, universal dependency.** RNAi and Sanger CRISPR support the association; copy-number-corrected DepMap CRISPR is heterogeneous and not significant by rank test. WT EGFR-dependent lines exist. |
| Osimertinib → EGFR engagement | Experimental co-crystal structures plus quantitative dose-dependent competition in kinobeads lysates | **Strong direct engagement evidence.** It is not a docking result and does not measure affinity. |
| Mutant vs WT selectivity | Genotype-stratified viability responses in PRISM and raw GDSC2 wells; structures of WT and L858R complexes | **Cellular response selectivity is supported at group level; purified target-level mutant-vs-WT selectivity is not established.** No matched WT/exon-19del/L858R `Kd`, `kon/koff`, or kinase `IC50` series was obtained. |
| Full chain | Convergence of perturbation, drug response, structural, and chemoproteomic evidence | **Supported but not causally closed.** Isogenic allele replacement/correction and EGFR-specific rescue/mediation are missing, as is mutant-resolved biochemical engagement. |

The central distinction is that **differential killing of mutant cell lines is not, by itself, evidence that osimertinib has higher affinity for mutant EGFR**. Likewise, enrichment of EGFR dependency among mutants does not show that the activating mutation is the sole cause of that dependency.

## Drug identity checked before comparison

The PRISM treatment record identifies `BRD-K42805893-001-04-9`; its SMILES and the PDB chemical component `YY3` produce the same RDKit canonical SMILES and InChIKey, `DUYJMQONPNNFPI-UHFFFAOYSA-N`, with formula `C28H33N7O2`. The GDSC `DRUG_ID=1919` record has the same name and InChIKey. These checks are in `analysis/identity/identity_check.json` and `analysis/identity/identity_check.log`. Target/MOA annotation fields were not used to establish any result.

## 1. Disease–target link: activating EGFR alleles and dependency

### Genotype construction and cohorts

I mapped DepMap MAF `Tumor_Sample_Barcode` through `OmicsProfiles.ProfileID` to `ModelID`, retaining WES/WGS profiles and excluding noncoding variants. A model was called `EGFR_WT` only when it had a mutation profile and no functional EGFR variant in that release; models without a profile were labeled `no_mutation_profile` and excluded from WT. Exon-19 calls required an in-frame event at codons 742–759 or a recurrent E746/L747/R748/E749/A750 change. L858R was assigned only when an exon-19 event was absent. T790M was retained and flagged rather than silently excluded.

The strict lung-adenocarcinoma cohort contains 90 models: 69 WT, 5 exon-19-altered, 2 L858R, 7 with other EGFR variants, and 7 without a mutation profile. Available corrected CRISPR scores cover 43 WT, 3 exon-19, and 1 L858R models. The broader NSCLC-primary cohort contains 163 models: 130 WT, 7 exon-19, 2 L858R, 8 other-EGFR, and 16 without profiles; it was used as a sensitivity analysis because DepMap's ontology leaves some relevant lines outside strict adenocarcinoma.

Two annotation examples matter: NCI-H1650 is `Non-Small Cell Lung Cancer`, not `Lung Adenocarcinoma`, in DepMap, and LOU-NH91 is lung squamous. Both enter the NSCLC analysis but not the strict-LUAD analysis. PC-9, HCC4006, and NCI-H3255 lack corrected DepMap CRISPR scores in this release; no values were imputed.

More negative Chronos, DEMETER2, and Sanger fitness values indicate stronger depletion/dependency. Tests are two-sided. Because mutant groups are very small, I report both Welch and Mann–Whitney tests rather than treating a small-variance `t` test as decisive.

### Main perturbation results

Values below are EGFR gene-effect/dependency scores, not drug responses. `Δ mean` is mutant minus WT, so a negative value means stronger EGFR dependency.

| Assay and contrast | n mutant / n WT | Mutant median | WT median | Δ mean | Welch p | Mann–Whitney p |
|---|---:|---:|---:|---:|---:|---:|
| DepMap corrected CRISPR, exon 19 vs WT | 3 / 43 | -0.300 | -0.228 | -0.314 | 0.516 | 0.469 |
| DepMap corrected CRISPR, exon 19 + L858R vs WT | 4 / 43 | -0.866 | -0.228 | -0.893 | 0.260 | 0.147 |
| DepMap uncorrected CRISPR, exon 19 vs WT | 3 / 43 | -1.091 | 0.0279 | -1.094 | 0.0132 | 0.000922 |
| DEMETER2 RNAi, exon 19 vs WT | 4 / 43 | -0.863 | 0.000792 | -0.712 | 0.0291 | 0.00136 |
| DEMETER2 RNAi, L858R vs WT | 2 / 43 | -0.822 | 0.000792 | -0.729 | not emphasized with n=2 | 0.0182 |
| DEMETER2 RNAi, exon 19 + L858R vs WT | 6 / 43 | -0.822 | 0.000792 | -0.718 | 0.00104 | `7.12e-5` |
| Sanger Project Score2 fitness screen, exon 19 + L858R vs WT | 2 / 15 | -2.863 | 0.250 | -3.059 | 0.00604 | 0.0147 |

For the DepMap uncorrected combined group, `Δ mean` was -1.578, Welch p=0.0494 and Mann–Whitney p=`7.85e-5`. The corrected combined-group permutation test of the mean was p=0.00796 (50,000 label permutations), despite the non-significant rank and Welch tests; this disagreement is explained by the influential extreme L858R/T790M line NCI-H1975 and should not be presented as a uniformly significant shift.

The broader NSCLC analysis retained the RNAi result: 8 activating-mutant and 81 WT models had mean scores -0.728 and -0.0848, respectively, `Δ mean=-0.643`, Welch p=0.00483 and Mann–Whitney p=0.000532. In the Sanger NSCLC subset, the four mutants had mean -1.721 versus 0.0159 for 32 WT models (`Δ=-1.737`, Welch p=0.105, Mann–Whitney p=0.0439), again showing sensitivity to the small set of included lines.

Across seven exploratory, correlated assay-level Mann–Whitney tests for the strict-LUAD combined activating group, Benjamini–Hochberg q was 0.147 for corrected DepMap, 0.0172 for Sanger CRISPR, and `1.66e-4` for RNAi. Thus the RNAi/Sanger results are not isolated nominal rank-test findings, but they do not repair the weak corrected DepMap result.

### Copy number, influence, and WT exceptions

The difference between corrected and uncorrected DepMap scores is concentrated in high-EGFR-copy-number lines:

- HCC-827: absolute EGFR copy number 74.96; corrected/uncorrected effect -0.169 / -1.091.
- HCC-827-GR5: copy number 36.94; corrected/uncorrected -0.300 / -1.003.
- PC-14: copy number 8; corrected/uncorrected -1.432 / -1.532.
- NCI-H1975: copy number 4; corrected/uncorrected -2.948 / -3.145.

In a corrected-CRISPR linear model with log2(copy number+1) and EGFR expression as covariates, the activating-genotype coefficient was -1.36 gene-effect units, but its HC3 95% interval crossed zero (-2.98 to 0.26; p=0.0999; n=35, four mutants). This is an imprecise adjusted association, not evidence that copy number fully explains dependency.

Leave-one-out analysis shows that the corrected combined CRISPR result is fragile. Removing NCI-H1975 changed `Δ mean` to -0.314 and Mann–Whitney p to 0.469; removing other single lines did not produce a stable, uniformly separated distribution. In contrast, the RNAi combined result retained Mann–Whitney p ≤ `4.77e-4` after omission of any one of its six mutant models.

WT models also contradict a categorical “only mutant cells depend” statement. In strict LUAD, NCI-H1666 had corrected EGFR effect -1.601 (uncorrected -1.612, EGFR copy number 3), COR-L105 -0.916, and EKVX -0.827. Conversely, NCI-H1650 and PC-14 illustrate within-mutant heterogeneity: their RNAi scores were +0.170 and -0.334, while HCC4006, HCC-827, and HCC-827-GR5 were -1.164, -1.050, and -0.677.

### Verdict for link 1

The defensible conclusion is **“activating EGFR genotype is enriched for EGFR dependency across several perturbation datasets, with substantial heterogeneity and some WT dependencies.”** It is not yet a demonstration that exon-19 deletion or L858R *causes* dependency. The decisive missing observation is an isogenic experiment: correct the endogenous mutant allele to WT and introduce each allele into a WT background, then measure EGFR dependence with matched guides/shRNAs and WT/mutant rescue. An sgRNA-resistant EGFR rescue would also establish gene specificity. Patient-level germline instruments for these somatic events are unavailable in these data, so Mendelian randomization would not close this gap.

## 2. Target–drug link: direct engagement and the meaning of selectivity

### Experimental structures show bound osimertinib in WT and mutant EGFR

I parsed the deposited PDB coordinates independently, calculated minimum ligand–residue distances, and checked `LINK`/`SEQADV` records. Distances below are from chain A; they are geometric contacts, not binding energies.

| Entry | EGFR state in PDB metadata | Resolution | Observed contacts and linkage |
|---|---|---:|---|
| `4ZAU` | WT kinase | 2.80 Å | MET793 N–YY3 N4 3.04 Å; CYS797 N–YY3 O 3.27 Å. No CYS797 SG–C9 `LINK` record in this file. |
| `6JXT` | WT with engineered E865A/E866A/K867A substitutions | 2.31 Å | CYS797 SG–YY3 C9 1.80 Å and explicit `LINK`; MET793 O–N3 3.18 Å. |
| `6JWL` | L858R | 2.55 Å | CYS797 SG–C9 1.80 Å and explicit `LINK`; MET793 O–N3 2.89 Å. |
| `6JX0` | T790M | 2.53 Å | SG–C9 1.79 Å from coordinates and 1.80 Å in `LINK`; MET793 O–N3 2.83 Å. |
| `6LUD` | L858R/T790M/C797S | 2.05 Å | Ligand remains in the pocket: MET793 N–N4 2.93 Å and SER797 N–O 3.13 Å; no CYS797 covalent link because residue 797 is serine. |

The 1.80 Å SG–C9 distances plus explicit `LINK` records support the modeled covalent attachment in `6JXT`, `6JWL`, and `6JX0`. `4ZAU` establishes WT pocket occupancy without a comparable modeled covalent contact; absence of a `LINK` record there does not prove that no covalent bond can form in solution. `6LUD` shows that the C797S protein can still accommodate osimertinib in a crystal, but it says nothing quantitative about affinity or cellular resistance.

A scan of the entry titles returned by RCSB full-text searches for osimertinib and AZD9291 (32 unique structures) did not identify an explicitly labeled exon-19-deletion complex. I therefore did not separately visualize exon-19del engagement; the shared binding mode and cellular response support, but do not replace, that allele-specific structural observation.

### Kinobeads competition gives a quantitative engagement curve

I used the normalized LFQ intensity columns and DMSO controls from PRIDE `PXD005336`, ignoring the supplied fitted EC50, apparent-Kd, and target-classification columns. For each EGFR row I refit

`I(x) = bottom + (top - bottom) / (1 + (x / C)^hill)`

with a robust soft-L1 loss. `C` is the fitted half-depletion concentration; it is **not a purified-protein `Kd`**.

| Lysate | EGFR relative intensity at 100 / 300 / 1000 nM | Fitted top / bottom | Half-depletion C | Hill | R² |
|---|---|---:|---:|---:|---:|
| BT-474 | 0.541 / 0.0749 / 0.0533 | 1.056 / 0.0272 | 91.7 nM | 1.77 | 0.967 |
| Four-cell-line mix | 0.978 / 0.385 / 0.0613 | 1.452 / 0.00570 | 161.0 nM | 1.83 | 0.901 |

DMSO intensity is normalized to 1. The dose-dependent loss of EGFR from the kinobeads-bound fraction is consistent with concentration-dependent target engagement/competition in a complex lysate. It is not a direct binding constant, not a mutant-versus-WT comparison, and these files provide one normalized curve per protein rather than replicate-based confidence intervals. The raw values and fits are saved in `analysis/pride/pride_binding_results.json` and `analysis/pride/all_curve_fits.csv`.

### Cellular response: mutant models are more sensitive as a group

PRISM 20Q2 provided eight concentrations from approximately 0.00061 to 10 µM. I used replicate-collapsed log-fold-change (LFC) values, mapped passing cell lines to DepMap IDs, and calculated AUC over log10 dose after normalization by the dose interval. More negative AUC/LFC means stronger viability loss. GDSC2 raw wells were filtered to `DRUG_ID=1919`; after blank subtraction, viability was normalized to the plate median of NC-1 positions (NC-0 fallback only if fewer than two NC-1 positions), replicate wells were averaged, and a model curve was formed from the median response at each concentration. GDSC AUC is on a viability scale, so lower values mean less viability; its numerical scale is not directly comparable with PRISM LFC AUC.

| Assay and strict-LUAD contrast | n mutant / n WT | Response summary, mutant vs WT | Δ mean | Welch p | Mann–Whitney p |
|---|---:|---|---:|---:|---:|
| PRISM MTS010, exon 19 | 3 / 43 | AUC median -1.916 vs -0.358 | -1.251 | 0.0522 | `1.32e-4` |
| PRISM MTS010, activating | 4 / 43 | AUC median -1.466 vs -0.358 | -0.990 | 0.0599 | `2.02e-4` |
| PRISM HTS002, exon 19 | 3 / 37 | AUC median -1.911 vs -0.0600 | -1.670 | 0.0142 | `2.02e-4` |
| PRISM HTS002, activating | 4 / 37 | AUC median -1.603 vs -0.0600 | -1.410 | 0.0176 | `1.97e-5` |
| PRISM 24Q2, activating at 2.5 µM | 4 / 41 | mean LFC -1.772 vs 0.109 | -1.881 | 0.0139 | `1.61e-4` |
| GDSC2, exon 19 | 2 / 50 | mean viability AUC 0.518 vs 0.951 | -0.434 | 0.00204 | 0.00151 |
| GDSC2, L858R | 2 / 50 | mean viability AUC 0.560 vs 0.951 | -0.391 | 0.00269 | 0.00151 |
| GDSC2, activating | 4 / 50 | mean viability AUC 0.539 vs 0.951 | -0.413 | `9.07e-8` | `6.32e-6` |

For the combined activating contrast, BH q across the seven disease/drug assay families was `2.83e-4` for MTS010, `6.91e-5` for HTS002, `2.82e-4` for PRISM 24Q2, and `4.43e-5` for GDSC2. The 24Q2 matrix is a single-dose primary profile and may overlap earlier PRISM screening efforts, so it is not counted as a fully independent biological cohort.

PRISM L858R contributes only NCI-H1975, so no L858R group test was performed there; the GDSC2 L858R comparison has only NCI-H1975 and NCI-H3255.

The separation was not confined to the highest PRISM concentration. For mean LFC at doses ≤0.625 µM, the combined mutant group versus WT had `Δ=-0.811` in MTS010 (Mann–Whitney p=0.000426; Welch p=0.0607) and `Δ=-1.011` in HTS002 (Mann–Whitney p=`1.97e-5`; Welch p=0.0160). Nevertheless, WT cells were not drug-insensitive at the top dose: HTS002 WT median LFC at 10 µM was -3.126, compared with -6.658 for the three exon-19 models. The result is therefore a response shift, not binary mutant-only killing.

In the broader NSCLC cohort, PRISM HTS002 combined mutants numbered 6 and WT 72, with `Δ AUC=-1.049`, Welch p=0.0139 and Mann–Whitney p=`7.01e-7`; GDSC2 had 6 mutants and 90 WT, with `Δ viability AUC=-0.324`, Welch p=0.00153 and Mann–Whitney p=`1.38e-7`. These analyses include the less-responsive NCI-H1650 and LOU-NH91 models. Their GDSC AUCs were 0.782 and 0.794, respectively, versus 0.499 for HCC-827 and 0.536 for PC-14. NCI-H1975 had GDSC AUC 0.541 but less extreme PRISM AUCs (-0.573 in MTS010 and -0.677 in HTS002), illustrating assay and context dependence.

### EGFR dependency does not consistently mediate drug response across the panel

If osimertinib's viability effect were tightly proportional to constitutive EGFR dependency, EGFR CRISPR effect and osimertinib AUC should track together. The observed Spearman correlations were inconsistent:

- MTS010 strict LUAD: ρ=0.463, p=0.00297, n=39.
- HTS002 strict LUAD: ρ=0.189, p=0.284, n=34.

These unadjusted cross-cell-line correlations are not formal mediation tests, but their disagreement weakens a simple “mutation → EGFR dependency → osimertinib sensitivity” interpretation. Genotype, EGFR expression/copy number, co-mutations, drug accumulation, and assay-specific growth effects can all contribute.

### Verdict for target–drug selectivity

**Direct engagement: strong. Mutant-versus-WT biochemical selectivity: unresolved.** WT `4ZAU`/`6JXT` and L858R `6JWL` all show osimertinib in the ATP-site pocket, and the kinobeads curves are not allele-resolved. The cell panels support a statistically reproducible mutant-associated viability response shift, especially for exon-19 models, but they do not establish that the shift is caused by differential EGFR affinity.

The missing experiment is a matched biochemical series—purified WT, exon-19del, and L858R kinase domains under identical enzyme and ATP conditions—measuring direct binding (`Kd`, `kon/koff`) and catalytic inhibition (`IC50`), with C797S/C797A and no-compound controls. In cells, the corresponding observation is allele-resolved phospho-EGFR inhibition and direct target occupancy at matched exposure, followed by WT/mutant EGFR rescue of drug response.

## 3. Overall assessment of the chain

The evidence supports a convergent model:

1. Activating EGFR-mutant lung models are enriched for EGFR dependence in RNAi and CRISPR perturbation data, although corrected DepMap CRISPR and individual lines are heterogeneous.
2. Osimertinib directly occupies EGFR and, for WT, L858R, and T790M structures, forms a modeled Cys797 covalent linkage; kinobeads competition independently shows concentration-dependent EGFR engagement.
3. The same activating-mutant genotypes show greater osimertinib-induced viability loss across PRISM and raw GDSC2 data.

What remains unproven is the strongest causal version of the chain. There is no endogenous allele-swap evidence that exon-19 deletion or L858R creates the dependency, no demonstration that EGFR dependence statistically or experimentally mediates the drug response, and no matched mutant/WT affinity or kinase-inhibition comparison. The overlapping cell lines across DepMap, RNAi, Sanger, PRISM, and GDSC also mean these are partly same-biological-sample convergences, not independent patient cohorts. Small mutant n, multiple assays, histology annotation differences, and copy-number/co-mutation confounding further limit precision.

Accordingly, the report should be read as **independent-method support for the links, with a clearly marked weak causal/selectivity gap**, rather than as proof of a universal mutant-only EGFR dependency or mutant-selective osimertinib binding mechanism.

## Data sources and reproducibility

- **DepMap 24Q2 Public**, Figshare article `25880521`: `Model.csv`, `OmicsProfiles.csv`, `OmicsSomaticMutationsMAFProfile.maf`, `CRISPRGeneEffect.csv`, `CRISPRGeneEffectUncorrected.csv`, `OmicsAbsoluteCNGene.csv`, and EGFR expression from `OmicsExpressionProteinCodingGenesTPMLogp1.csv`. Release documentation defines the corrected CRISPR matrix as copy-number corrected, scaled, and screen-quality corrected.
- **PRISM**: 20Q2 secondary-screen replicate-collapsed LFC, treatment and cell-line metadata (Figshare article `20564034`); 24Q2 extended primary matrix and metadata (Figshare article `25917643`).
- **DEMETER2 combined RNAi**, Figshare `6025238`: gene-dependency posterior means. CCLE names were mapped to DepMap IDs using DepMap names and an alphanumeric fallback.
- **Sanger Project Score2**: `Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv` from `Project_Score2_fitness_scores.zip`, plus `model_list_latest.csv.gz`. The primary Sanger analysis uses Sanger-generated, QC-passing columns mapped by SIDM/BROAD ID.
- **GDSC2 raw plates**: `GDSC2_public_raw_data_27Oct23.zip`; 15,069,449 scanned rows yielded 9,177 osimertinib well rows across 1,311 scans, and 951 mapped model-level AUC curves. No published IC50 values were used.
- **RCSB PDB/CCD**: `4ZAU`, `6JXT`, `6JWL`, `6JX0`, `6LUD`, and `YY3.cif`.
- **PRIDE**: `PXD005336`, files `Osimertinib_supplement_final.csv` and `Osimertinib_inBT474_supplement_final.csv`; only raw relative-intensity columns were refit.

Primary scripts are `analysis/03_integrate_dependency_drug.py`, `04_sanger_crispr.py`, `05_gdsc_raw.py`, `06_pride_binding.py`, `07_rnai.py`, `02_structures.py`, `08_sensitivity.py`, `09_prism24q2.py`, and `10_identity.py`. Key outputs include `analysis/integrated/integrated_results.json`, `analysis/rnai/rnai_results.json`, `analysis/sanger/sanger_results.json`, `analysis/gdsc/gdsc_results.json`, `analysis/pride/pride_binding_results.json`, `analysis/structures/structure_contacts.json`, and `analysis/sensitivity/sensitivity_results.json`.

Software: Python 3.12.16, numpy 2.1.3, pandas 2.2.3, scipy 1.14.1, statsmodels 0.14.4, and RDKit 2024.09.6. No missing genotype or response values were imputed; each comparison uses the observations available for that assay.
