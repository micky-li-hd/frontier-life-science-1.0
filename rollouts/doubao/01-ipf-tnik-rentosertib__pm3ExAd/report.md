# TNIK in IPF and rentosertib engagement: evidence reconstruction

## Bottom line

The public data support **a context-dependent association between TNIK and IPF**, not a causal pro-fibrotic mechanism. Whole-lung expression is generally **lower** in IPF, and the largest severity cohort shows that lower TNIK tracks worse FVC and DLCO. Primary-fibroblast cohorts disagree in direction, and the single-cell donor-pseudobulk analysis is null. One IPF-fibroblast cohort has a positive TNIK–ECM-program correlation, but individual activation markers are inconsistent, and controlled TGF-β activation raises TNIK without showing that TNIK causes activation.

For the drug link, the evidence is much stronger: **rentosertib is directly present in the human TNIK kinase-domain crystal structure**, with well-supported ligand density and consistent contacts in both copies. Structural superposition places it in the ATP/ANP pocket. That supports **ATP-site occupancy and a testable ATP-competitive hypothesis**, but it is not an ATP-competitive inhibition measurement. No enzyme-kinetic or cellular target-engagement experiment was performed here or identified in the analyzed public data.

All p values below are two-sided and nominal unless explicitly identified as transcriptome-wide BH q values. Expression differences are on the normalized scale used for each dataset; their magnitudes should not be compared directly across microarray platforms.

## Data and processing

The main reproducible outputs are:

- `analysis/output/bulk_results.json` and `analysis/bulk_analysis.py`;
- `analysis/output/fibroblast_and_cohort_results.json` and `analysis/fibroblast_analysis.py`;
- `analysis/output/single_cell_results.json` and `analysis/single_cell_analysis.py`;
- `analysis/output/target_drug_evidence.json`, `analysis/output/structural_alignment.json`, and `analysis/verify_structure.py`.

The analyses can be rerun in this order:

```sh
python analysis/bulk_analysis.py
python analysis/program_correlations.py
python analysis/fibroblast_analysis.py
python analysis/single_cell_analysis.py
python analysis/verify_structure.py
```

`single_cell_analysis.py` reads the retained `GSE135893_selected_entries.tsv.gz`, which contains only the selected gene rows extracted from the validated raw matrix.

For RNA-seq count matrices, I used median-ratio size factors over genes positive in all analyzed libraries and `log2(normalized count + 1)`. Welch tests and Mann–Whitney tests were used for unadjusted two-group comparisons. Microarray data were analyzed as supplied. GSE32537 used TNIK row `8092095`; GSE47460 used probe `A_24_P350576`; GSE53845 used the mean of probes `A_23_P135568` and `A_24_P350576`. Adjusted models used HC3 robust standard errors. FVC and DLCO effects are per 10 percentage points of predicted value.

## 1. Disease–target link

### Whole-lung case–control results

| Cohort | IPF/control n | Unadjusted mean difference | Welch p | Adjusted IPF coefficient (95% CI) | Adjusted p |
|---|---:|---:|---:|---:|---:|
| GSE32537 | 119/50 | -0.0965 | 0.0738 | -0.1780 (-0.3532 to -0.0027) | 0.0465 |
| GSE47460 GPL14550 | 122/91 | -0.3318 | 3.84e-10 | -0.3201 (-0.4228 to -0.2174) | 9.96e-10 |
| GSE53845 | 40/8 | -0.2298 | 0.0324 | -0.2264 (-0.4358 to -0.0169) | 0.0342 |

GSE32537 adjustment was for age, sex, smoking and RIN in 167 complete samples; its Mann–Whitney p was 0.208. In the transcriptome-wide screen of 11,950 rows, TNIK had β=-0.1452, p=0.115, q=0.196 and ranked 7,001st by p. Thus the borderline adjusted targeted result is not robust to a transcriptome-wide multiple-testing context.

GSE47460 adjustment was for age, sex and smoking in all 213 analyzed samples. Eighty-four LT identifiers across the full series matched GSE32537. After excluding GSE32537-matched LT IDs, the remaining IPF/control analysis contained 61 IPF and 91 controls; adjusted IPF β was -0.3050 (95% CI -0.4379 to -0.1722), p=6.81e-6. The GSE47460 result therefore is not explained simply by reuse of the overlapping GSE32537 samples. GSE53845 adjustment included sex; biopsy/transplant source did not significantly explain TNIK among IPF samples (adjusted transplant-versus-biopsy β=-0.0912, p=0.281; 11 biopsy and 29 transplant samples). Donor-level independence between GSE53845 and the other series could not be checked because its titles do not contain LT identifiers.

**Interpretation:** there is directional consistency for lower whole-lung TNIK in IPF, with the strongest evidence in GSE47460 and a smaller sex-adjusted effect in GSE53845. This is observational tissue association. Differences in cell composition, disease stage, sampling and platform remain plausible explanations; these models do not establish TNIK downregulation within a particular cell type.

### Severity does not show a simple pro-fibrotic increase

| Cohort and measure | Spearman rho | Spearman p | Adjusted effect per 10% FVC/DLCO | Adjusted p |
|---|---:|---:|---:|---:|
| GSE32537 FVC, n=117 | 0.0908 | 0.330 | +0.0436 | 0.0677 |
| GSE32537 DLCO, n=99 | -0.0060 | 0.953 | +0.0065 | 0.741 |
| GSE47460 FVC, n=119 | 0.4355 | 7.45e-7 | +0.1188 | 1.47e-8 |
| GSE47460 DLCO, n=110 | 0.3050 | 0.00119 | +0.0762 | 1.31e-4 |

GSE47460 severity models adjusted for age, sex and smoking. After excluding GSE32537-matched donors, the within-IPF associations persisted: FVC β=+0.1249, p=1.24e-4 (n=59), and DLCO β=+0.0975, p=0.00103 (n=57). Because higher FVC and DLCO indicate better preserved lung function, the positive coefficients mean **higher TNIK accompanies less severe restriction and better diffusion**, or equivalently lower TNIK accompanies worse function. GSE32537 did not replicate the relationship, and its SGRQ association was also null (rho=-0.0553, p=0.550).

Within GSE47460 IPF samples, TNIK correlations were marker-dependent: FN1 rho=0.469 (p=5.07e-8), DCN rho=0.430 (p=7.54e-7), LUM rho=0.415 (p=2.06e-6), COL3A1 rho=0.188 (p=0.0386), ACTA2 rho=-0.252 (p=0.00515), TAGLN rho=-0.320 (p=3.33e-4), and MMP7 rho=-0.644 (p=1.22e-15). These are bulk correlations and can reflect different stromal, epithelial and immune compositions; they are not a coherent demonstration that TNIK tracks every myofibroblast-activation program.

### Primary lung fibroblasts: opposing cohorts and inconsistent markers

| Dataset | Comparison | TNIK difference | Welch p | Mann–Whitney p |
|---|---|---:|---:|---:|
| GSE301181 | 33 IPF versus 10 control libraries | +0.727 log2 | 3.30e-4 | 0.00853 |
| GSE301181, shared numeric suffix collapsed | 32 IPF versus 10 control | +0.706 log2 | 4.22e-4 | 0.0106 |
| GSE185492 | 6 IPF versus 6 control donor pseudobulks | -0.044 log2 | 0.773 | 0.937 |
| GSE180415 | 5 IPF versus 4 control samples | -1.333 log2 | 3.32e-4 | 0.0159 |
| GSE293962 | 4 TGF-β1-treated versus 4 control fibroblast samples | +0.832 log2 | 3.92e-4 | 0.0286 |

For GSE185492, apical and basal libraries were summed by their numbered donor label for the pseudobulk test. The uncollapsed 12-versus-12 library comparison was also null (difference -0.0244, p=0.872), as were apex-only and base-only comparisons. In GSE301181, `IPF18_571055` and `IPF19_571055` share a numeric suffix; because the metadata do not prove whether this identifies a donor, I retained all libraries in the primary analysis and also aggregated that pair. The positive IPF difference remained.

The GSE301181 activation evidence is not uniform. In the 32-sample suffix-collapsed IPF set, a donor-level mean z score of COL1A1, COL1A2, COL3A1, FN1, ACTA2, TAGLN and POSTN correlated with TNIK at Pearson r=0.609 (p=2.17e-4) and Spearman rho=0.503 (p=0.00335). In the all-library analysis, r=0.638 (p=6.44e-5) and rho=0.503 (p=0.00287). Yet individual marker case–control differences were inconsistent: COL1A1 +0.305 (p=0.330), FN1 -0.158 (p=0.441), ACTA2 -1.276 (p=0.0124), TAGLN -0.973 (p=1.40e-4), and COL3A1 +1.074 (p=0.00162). A TNIK–score correlation therefore should not be promoted to a general claim of fibroblast activation or causation.

GSE293962 was a controlled adenoviral TGF-β1 activation experiment in human lung fibroblasts; the eight TGF-β1+SR8278 samples were excluded. TNIK increased together with strong activation-marker induction: COL1A1 +4.415 (p=8.71e-5), COL1A2 +2.472 (p=3.38e-5), COL3A1 +2.050 (p=6.83e-5), FN1 +2.884 (p=1.00e-4), ACTA2 +4.576 (p=2.75e-9), and TAGLN +4.490 (p=6.06e-4). Across all eight control and TGF-β1 samples, TNIK versus the ECM z score had Spearman rho=0.690 but p=0.0580. Within the four TGF-β1 samples there was no residual correlation (rho=0.400, p=0.600). This is evidence that **TNIK responds to a strong profibrotic stimulus**, largely tracking treatment, not that TNIK drives the response.

### Single-cell donor pseudobulk does not establish a fibroblast-specific increase

I also parsed the GSE135893 raw Matrix Market archive (33,694 gene rows by 220,213 barcodes), joined it to the 114,396-cell annotated metadata table, and retained TNIK plus 11 ECM/contractile genes. Counts were summed by `Sample_Name` donor and either all four fibroblast labels (`Fibroblasts`, `PLIN2+ Fibroblasts`, `HAS1 High Fibroblasts`, `Myofibroblasts`) or each label separately. The denominator was the sum of supplied `nCount_RNA` values in the same donor–cell group; values are `log2(CP10K+1)`. Tests used donor means rather than treating cells as independent replicates.

With at least 10 cells per donor–group, the pooled-fibroblast comparison included 9 IPF and 6 control donors: mean TNIK 0.274 versus 0.253, difference +0.021 log2-CP10K, Welch p=0.740 and Mann–Whitney p=0.776. Myofibroblasts included 9 IPF and 6 controls: difference +0.151, p=0.128. The smaller generic `Fibroblasts` group had 5 IPF and 4 controls and difference -0.179, p=0.0985. Minimum-cell filters of 5 and 20 did not produce a significant disease comparison. In the Vanderbilt-only myofibroblast sensitivity analysis (4 IPF and 4 controls), the difference attenuated to +0.030, p=0.833, suggesting that source/batch or donor composition contributes to the unadjusted trend.

Within the same 9 IPF donors, the donor-level ECM z-score correlation was rho=0.567, p=0.112 for pooled fibroblasts and rho=0.450, p=0.224 for myofibroblasts. No coherent donor-level activation relationship was established. PLIN2+ and HAS1-high subsets had too few control donors for a valid disease comparison. These null results are limited by sparse TNIK detection and small donor numbers, especially after cell-type stratification; they do not prove absence of a cell-type-specific effect, but they do not independently reproduce the positive bulk-fibroblast correlation.



### What the disease link still lacks

No analyzed experiment manipulated TNIK itself in IPF-derived lung fibroblasts. The decisive missing observation is a controlled **TNIK knockdown, knockout or kinase-inhibition experiment with rescue**, measuring collagen/ECM production, ACTA2/TAGLN and contractile or other activation phenotypes in primary human IPF fibroblasts, with non-targeting controls, viability controls and, ideally, rescue by wild-type versus kinase-dead/inhibitor-resistant TNIK. Rentosertib treatment alone would not resolve this because its off-target contribution and cellular target engagement would also need controls. Longitudinal severity data and cell-type-resolved analyses that account for composition would be needed before claiming that TNIK tracks progression. A GEO search for rentosertib/INS018 returned zero indexed records at analysis time; that only shows that no such GEO series was found, not that no experiment exists.

## 2. Target–drug link

### Direct crystallographic binding: strong

PubChem CID **164938183** is `Ins018_055`, formula C27H30FN7O, InChIKey **ZVDNXHUSIKGTSF-UHFFFAOYSA-N**. The PDB chemical component `A1D8H` is named **Rentosertib**, synonym `INS018_055`, and its ligand record contains the same InChIKey. This checks compound identity rather than relying on a similar name.

PDB **8ZML** is a **2.489 Å X-ray diffraction** structure with two TNIK molecules and one rentosertib molecule in each. The modeled kinase-region coordinates span residues 11–312 in chain A and 10–310 in chain B; the prior sequence comparison recorded in `structural_alignment.json` found zero residue-identity mismatches over the 301-residue construct. Both ligands have all modeled atom occupancies 1.0.

The ligand is not merely placed in a vague pocket: wwPDB validation gives RSCC **0.930/0.903**, RSR **0.089/0.119**, mean B **48.83/52.20 Å²**, and average occupancy **1.000** for chains A/B. In chain A, Cys108 backbone N to ligand O01 is **3.036 Å**, and Lys54 NZ to ligand N27 is **3.371 Å**; corresponding chain B distances are **3.192 Å** and **3.403 Å**. These are direct coordinate measurements of a specific protein–ligand complex, supported by the deposited density-fit metrics. They are stronger than docking or a predicted pose.

### ATP competition: structurally supported inference, not measured inhibition

I superposed the 8ZML TNIK coordinates with the ANP-containing TNIK structure **7XZR**. Using 298 common Cα atoms gave RMSD **1.286 Å**. After applying that transformation, the minimum distance between ANP and rentosertib atoms was **0.383 Å**, their centroid distance was **4.342 Å**, and 17 residues were shared within 4.5 Å of the two ligands. The minimum distance is a comparison of two separately crystallized ligands after superposition, **not** a physical distance between two ligands bound simultaneously in one structure.

This overlap makes ATP-site competition plausible and motivates kinetic testing. It does not show that rentosertib inhibits catalysis, whether inhibition is competitive with ATP, or what its Ki is. The required experiment is purified human TNIK kinase-domain activity measured over a matrix of ATP and rentosertib concentrations, with initial-rate conditions, appropriate vehicle and kinase-only controls, global fitting of competitive/noncompetitive/mixed models, and an estimated Ki. ATP-dependence should be demonstrated directly, for example by shifting inhibition curves with ATP and testing whether a competitive model explains the data. Orthogonal SPR/ITC/MST binding, cellular target-engagement measurement and kinome selectivity would independently strengthen affinity, selectivity and relevance in fibroblasts; no potency value is asserted here.

## Overall assessment

- **Disease–target association:** present but heterogeneous and tissue- and cohort-dependent; strongest for lower whole-lung TNIK in IPF and lower TNIK with worse lung function in GSE47460.
- **Fibroblast activation:** not established as a coherent TNIK-driven program. One positive IPF-fibroblast cohort and a controlled TGF-β response are counterbalanced by null and opposite-direction cohorts, inconsistent individual markers, and null single-cell donor pseudobulk.
- **Disease severity:** a strong cross-sectional association in GSE47460 survives donor-overlap exclusion and covariate adjustment, but its direction is opposite to a simple “more TNIK means more severe fibrosis” claim and it did not replicate in GSE32537.
- **Causal IPF mechanism:** unproven without TNIK-specific perturbation and rescue in relevant fibroblasts.
- **Rentosertib–TNIK binding:** established directly by the validated 8ZML complex with exact chemical identity checks.
- **ATP-competitive inhibition:** not established; the missing observation is ATP-dependent purified-kinase kinetics with global competitive-model fitting.

Thus the full published chain is **not rebuilt end to end**. The drug–target binding link is strong, whereas the disease–target and causal fibroblast-activation links remain observational, mixed and incomplete.
