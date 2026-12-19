# Evidence audit: ER+/RB-deficient breast cancer, PRMT5, and pemrametostat

**Date:** 2026-12-17  
**Scope:** public sample-level dependency, drug-response, RNA-seq, protein, structural, and chemical-identity data. No conclusion was taken from a target portal, mechanism database, or backing publication. PubChem potency records whose provenance was ChEMBL or BindingDB were excluded after checking their deposit source; no potency value from those records is used below.

## Bottom line

- **Disease-target link: selective ER+/RB-deficient dependency is not established.** PRMT5 has strong, broadly distributed CRISPR dependency-like effects, but the DepMap panel contains no ER-high model with near-complete RB1 loss or a damaging RB1 mutation. Expression- or segment-loss proxies for “RB-low” give no significant ER-specific interaction. This is a negative cross-sectional result with very small ER-high subgroups, not proof that an isogenic RB1-loss interaction cannot exist.
- **Target-drug link: direct pocket occupancy is experimentally established, with downstream splicing activity.** The 2.25 Å co-crystal structure `9MGL` contains human PRMT5/MEP50 and pemrametostat (ligand `A1BLM`) with MTA. Its ligand InChI exactly matches PubChem CID `90241742`. This is direct structural observation of the bound ligand, not docking and not an affinity measurement. Pemrametostat also produces extensive splicing/intron-retention changes in MCF7 RBKO cells; without SDMA measurement, rescue, or a refitted dose-response, that is pathway-consistent functional evidence rather than a newly measured catalytic IC50.
- **Full chain: not established from these public data.** The missing link is a controlled demonstration that RB1 loss in ER+ breast cells selectively increases PRMT5 dependence and pemrametostat sensitivity, ideally across isogenic pairs and natural RB-null models with target-engagement and rescue controls.

## Data processing and definitions

### DepMap dependency and genomic status

I used DepMap 24Q2 Public (Figshare article `25880521`) as the primary analysis and DepMap 24Q4 Public (`27993248`) as a release-level check. For 24Q2 I processed the model metadata, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, damaging-mutation matrix, WGS/WES `OmicsCNSegmentsProfile.csv` joined to `OmicsProfiles.csv`, and integrated Chronos `CRISPRGeneEffect.csv`. PRMT5 effects were also extracted across all 1,150 screened models and compared with the supplied 1,243 common-essential and 730 nonessential control genes.

The main ER-high definition was `ESR1 >= 3.0` in log2(TPM+1), with thresholds 2.5, 3.5, and 4.0 as sensitivity analyses and the legacy luminal annotation as a separate check. RB1 status was represented at three distinct levels:

1. **Near-complete genetic loss:** any damaging RB1 call or an RB1-overlapping segment with minimum `SegmentMean <= 0.20`. The release documentation defines `SegmentMean` as a relative copy ratio; ordinary diploid segments center near 1, so this cutoff identifies near-zero segments rather than all single-copy loss.
2. **Any relative segment loss:** the supplied segment `Status` contains `-`. This is explicitly a broader, partial-loss proxy.
3. **Continuous/median-low RB1 mRNA:** used because true RB1-null ER-high models were absent. These analyses cannot be interpreted as comparisons of confirmed RB-deficient tumors.

Statistical comparisons used Welch tests and two-sided Mann–Whitney tests. Models with continuous terms used HC3 robust standard errors. Genome-wide testing used Welch contrasts and Benjamini–Hochberg correction across tested genes. The main audit is in `analysis/results/final_audit.json`; detailed model output is in `analysis/results/` and logs are in `analysis/logs/04_depmap_rb_status.log`, `05_depmap_stats.log`, and `12_depmap24q4_sensitivity.log`.

### PRISM response

I matched pemrametostat/GSK3326595 to PRISM 24Q2 compound row `BRD:BRD-K00003421-001-01-9`. The release annotation is one 2.5 µM, five-day treatment profile. The distributed matrix contains QC-filtered, replicate-median log2-fold changes relative to plate negative controls after batch correction; it is not a dose-response series. I joined these values to the DepMap breast table and tested the same ER/RB definitions. See `analysis/scripts/06_prism_pemrametostat.py` and `analysis/results/prism_summary.json`.

### GEO RNA and splicing

From GEO `GSE236498` and `GSE236499`, I downloaded all 24 sample count archives, mapped transcript accessions to gene symbols with the GRCh38 RefSeq GFF, aggregated counts, calculated log2-CPM, and ran three-replicate Welch contrasts with BH correction over genes passing a minimal-expression filter. The first STAR count column was used; inspection showed the expected unstranded total and two approximately half-sized strand columns in these libraries.

From `GSE236497`, I processed the supplied `GSE236497_diffSplice_PSI_tpm_Pem500nM-PSI_tpm_Pem0nM.csv.gz` and `GSE236497_diff_ir_Pem500nM-Pem0nM.tsv.gz` event tables. These are event-level outputs, not raw FASTQs. The PSI file contains only 2,448 rows and every row has p < 0.05, so it appears prefiltered; BH calculations for that file apply only to the supplied rows and cannot be interpreted as transcriptome-wide FDR. The IR table is larger and contains 253,125 events, of which 101,204 had nonmissing adjusted p-values.

### Structure and chemical identity

I parsed `9MGL.cif`, its RCSB metadata and PDBe SIFTS mapping, and the ligand-validation XML. Contacts were calculated from heavy-atom distances. `4GQB` PRMT5–MEP50–H4 peptide was aligned to `9MGL` using shared chain-A Cα atoms, and the transformed H4 peptide was compared with pemrametostat. RDKit was used to compare the PubChem SDF with the PDB `A1BLM` InChI. Scripts and coordinates are under `analysis/scripts/02_structure_contacts.py`, `07_structure_identity_mechanism.py`, and `analysis/data/`.

## Link 1: ER+/RB-deficient breast cancer to PRMT5 dependency

### Evidence for a general PRMT5 dependency

PRMT5 was broadly essential-like in 24Q2. The median Chronos effect was **-1.104** across 1,150 models and **-1.096** across 51 breast models. Scores below -0.5 occurred in **95.8%** of all models and **98.0%** of breast models. On the supplied nonessential-to-common-essential scale, median PRMT5 values were **1.095** overall and **1.091** in breast, where the common-essential median is scaled near -1 and nonessential near 0. Thus the screen supports strong PRMT5 perturbation effects across many contexts, not a breast-restricted or ER/RB-selective vulnerability.

### The proposed genetic subgroup is absent from DepMap

Among 66 breast models with ESR1 expression, **20** met the ER-high threshold, and **11** of those had PRMT5 effect scores. None of the 20 ER-high models had near-complete RB1 loss or a damaging RB1 mutation. In the full breast metadata table, **7/91** met the strict loss definition; **4** of the 47 expression-plus-PRMT5-effect models did, and all four were ER-low by the ESR1 threshold. The only observed damaging RB1-mutant call in the 24Q2 table, CAL-85-1, was also ER-low and lacked a PRMT5 effect score.

Six of the 11 screened ER-high lines had a broader relative RB1 segment-loss flag, but their minimum overlapping ratios were approximately 0.55–0.81, not near-zero. These are partial-loss models, not validated RB1-null models. Consequently, a strict ER-high × RB1-null interaction is not estimable in this panel.

### RB-low expression and partial-loss proxies do not show selective dependency

Using the median RB1 expression split within the 11 screened ER-high lines, the five RB1-low and six RB1-high lines had mean PRMT5 effects of **-1.141** and **-1.048**, respectively: difference **-0.093**, 95% Welch CI **[-0.712, 0.527]**, Welch p **0.741**, Mann–Whitney p **0.792**. Continuous RB1 expression within those ER-high lines gave p **0.939**.

Other definitions gave the same qualitative result:

| Analysis | Contrast | PRMT5 effect difference | p value |
|---|---:|---:|---:|
| ER-high, full 20-line RB1 median cutoff | 6 low vs 5 high | -0.147 | 0.602 Welch; 0.537 MW |
| ER-high, any relative segment loss | 6 loss vs 5 no-loss | -0.205 | 0.473 Welch; 0.329 MW |
| All analyzed breast, strict RB1 loss | 4 loss vs 43 intact | +0.186 | 0.375 Welch |
| Legacy luminal subtype | 5 lower-RB1 vs 5 higher-RB1 | +0.130 | 0.728 Welch |

The continuous `ESR1 × RB1` interaction across 47 breast models was not significant (interaction p **0.775**). A binary ER-high × RB1-low interaction using the full ER-high median also was not significant (coefficient **-0.402**, p **0.219**, 95% CI **[-1.043, 0.239]**). ESR1 thresholds from 2.5 to 4.0 produced no significant ER-high RB1 split; Welch p values ranged from **0.391 to 0.752**.

The genome-wide contrast between the five RB1-low and six RB1-high screened ER-high lines tested **17,787** genes and found **zero** genes at BH FDR < 0.05. PRMT5 had q **0.9996** and p-rank **12,968**. This argues against a hidden strong genome-wide signal in that particular expression-defined contrast, but it is still a small observational comparison.

A protein-level sensitivity analysis using CCLE RPPA covered 32 breast models with PRMT5 effect and 10 ER-high models. Within ER-high lines, total RB protein versus PRMT5 effect had Spearman rho **-0.152**, p **0.676**; RB pS807/S811 had rho **-0.430**, p **0.214**. The total-RB antibody is flagged “Caution” in the supplied antibody table, and the sample size is only 10. Across all 32 breast models, higher total RB was nominally associated with more negative PRMT5 effects (rho **-0.374**, p **0.035**), opposite to a simple “RB loss sensitizes” direction; this unadjusted result should be treated as exploratory.

MTAP-low expression was a competing explanatory covariate. In the 47-model all-breast model adjusted for ESR1, RB1, PRMT5 expression, and MKI67, MTAP-low (`MTAP < 1.0`) had coefficient **-0.320**, p **0.016**, while the RB1 terms were not significant. This nominal association is not a validated causal biomarker here, but it illustrates a potential confounder that an isogenic RB1 experiment must control.

### Precision and 24Q4 replication

The 11-line ER-high comparison is substantially underpowered for moderate effects. The pooled SD was **0.446**; at two-sided alpha 0.05 and 80% power, equal groups of approximately **13.5** lines would be needed to detect a 0.5-unit effect and **6.7** lines for 0.75 units. With the actual 5/6 allocation, the approximate 80%-power minimum detectable difference was **0.85** Chronos units. Thus the data do not exclude moderate subgroup effects; they fail to demonstrate one.

DepMap 24Q4 added only two breast PRMT5-effect models overall and reproduced the subgroup structure: **11** ER-high screened lines, **0** strict RB1 losses among all 20 ER-high expression models, continuous `ESR1 × RB1` p **0.810**, and full-cohort-median ER-high difference **-0.099**, Welch p **0.730**. For the 51 overlapping 24Q2/24Q4 models, PRMT5 effects had Spearman correlation **0.981** and median absolute change **0.098**.

### Isogenic RNA-seq validates RB1 loss, but supplies no viability test

`GSE236498` contains triplicate MCF7 and T47D WT versus RB1-KO RNA-seq. RB1 RNA was reduced in both:

- MCF7: log2 fold-change **-3.31**, p **0.0060**, BH q **0.111** (nominal decrease, not FDR < 0.05 in this simple three-replicate test).
- T47D: log2 fold-change **-4.176**, p **4.7 × 10^-5**, q **0.0075**.

ESR1 remained detectable in both backgrounds. These data support the existence of ER+ isogenic RB1-loss models and the intended RNA-level perturbation. They do **not** measure viability, competitive growth, or PRMT5 dependency.

`GSE236499` was intended to compare siNG and siPRMT5 in the RBKO cells. However, all 24 supplied `GSE236498`/`GSE236499` count files had zero counts in every field for the canonical PRMT5 transcript rows checked: 48 rows across `NM_006109` and `NM_001039619`, with no nonzero row. This conflicts with readily detectable PRMT5 expression in DepMap MCF7 and prevents validation of knockdown. I therefore did **not** use the siPRMT5 expression contrasts as clean target-perturbation evidence.

Targeted GEO searches for PRMT5/RB1/viability combinations returned these RNA-seq, ChIP, and splicing series, but no sample-level isogenic viability or CRISPR growth screen suitable for estimating an RB1-dependent PRMT5 interaction. That search result does not prove no such dataset exists elsewhere.

### Link 1 verdict

**General PRMT5 perturbation: strong screen-level evidence. ER+/RB-deficient selectivity: unsupported.** The decisive observation missing is not another correlation in RB1-intact ER+ lines; it is a viable panel of confirmed RB1-deficient ER+ models—or matched WT/RB1-loss isogenic pairs—with quantitative PRMT5 dependency and growth measurements.

## Link 2: pemrametostat engagement of human PRMT5

### Chemical identity and direct structure

PubChem identifies CID `90241742` as pemrametostat/GSK3326595/EPZ015938, formula `C24H32N6O3`, InChIKey `JLCCNYVTIWRPIZ-NRFANRHFSA-N`. The PDB `A1BLM` component has the same full InChI string and InChIKey.

`9MGL` is an X-ray structure at **2.25 Å**; chain A maps to human PRMT5 (`O14744`) and chain B to MEP50 (`Q9BQA1`). The deposited complex includes `A1BLM` and MTA. Ligand validation reports RSCC **0.895**, RSR **0.111**, and average occupancy **1.000**. I found **22 PRMT5 residues within 5 Å** of pemrametostat, including Tyr324, Phe327, Lys333, Glu435, Ser439, Glu444, Phe577, and Phe580. These contacts and the ligand-density metrics support a well-defined bound pose in the catalytic/substrate region.

After aligning `4GQB` to `9MGL` over **625 Cα atoms** (RMSD **0.495 Å**), pemrametostat extensively overlapped the modeled H4 peptide: the closest ligand–H4 distance was **0.59 Å**, with **60** ligand–peptide atom pairs within 2 Å and **123** within 3 Å. The overlap involved H4 residues 1–3. In the native `4GQB` peptide, H4 Arg3 was **2.93 Å** from Glu435 and **2.81 Å** from Glu444. This is consistent with occupancy of the H4/substrate-binding region and provides a structural interpretation of inhibition. It is not itself a measured inhibition constant, and the aligned peptides are not a ternary pemrametostat–H4 co-structure.

### Cellular growth and splicing response

In PRISM, pemrametostat had values for **33** breast models at 2.5 µM for five days; median LFC was **-1.054**. ER-high models (n=10) did not differ significantly from the other 23 breast models (difference **-0.287**, p **0.271**), and strict RB1-loss models (n=5, all ER-low) did not differ from the other 28 (difference **-0.196**, p **0.444**). The continuous ESR1 × RB1 interaction was p **0.786**.

Using the full ER-high RB1 median cutoff, four RB1-low and six RB1-high drug-profiled ER-high lines had mean LFC **-1.365** and **-1.078**, respectively; difference **-0.287**, p **0.459** (MW p **0.476**). A post hoc comparison of five ER-high/RB-low lines defined using the median recomputed within only the 10 drug-profiled ER-high lines against all 28 other models gave Welch p **0.040**, but Mann–Whitney p **0.157**. Given the small groups, the nonrobust rank test, multiple definitions, and the nonsignificant within-ER and interaction tests, that isolated Welch result is not convincing evidence of selectivity.

CRISPR–drug convergence was weak. Across 28 breast models with both measurements, Spearman rho was **0.103**, p **0.602**. Across **712** models of all lineages it was **0.158**, p **2.37 × 10^-5**. The large-panel correlation is statistically detectable but small and potentially driven by shared growth-rate or lineage effects; it does not establish that the drug response is PRMT5-dependent in the ER/RB subgroups.

In `GSE236497`, MCF7 RBKO cells treated with 500 nM pemrametostat versus vehicle showed extensive differential splicing. Among the 2,448 supplied PSI rows, **1,735** had q < 0.05 and absolute dPSI ≥ 0.1 and **935** had absolute dPSI ≥ 0.2; the median absolute dPSI across supplied rows was **0.157**. In the IR table, **2,777** of 101,204 tested events had padj < 0.05; among significant events, **2,448** had log2FC ≥ 1 and **17** had log2FC ≤ -1. The median log2FC among significant IR events was **1.626**, indicating a strong bias toward increased intron retention. This is a plausible downstream consequence of disrupting PRMT5-dependent RNA processing, but the experiment lacks an SDMA pharmacodynamic measurement, a PRMT5 rescue, and a concentration series; off-target or secondary splicing effects therefore cannot be excluded from this dataset alone.

### Link 2 verdict

**Direct structural binding pose: supported by experimental crystallography. Functional pathway perturbation: supported by splicing and growth data. Quantitative affinity and purified-enzyme/cellular potency: not independently measured here.** A complete target-drug chain would require, at minimum, a refitted PRMT5/MEP50 methyltransferase concentration-response with appropriate SAM/H4 controls, direct affinity or binding kinetics if “binding affinity” is claimed, and cellular SDMA target-engagement measurements followed by rescue or a resistant-PRMT5 control.

## Decisive experiment for the full published chain

The strongest feasible validation would use at least three independent ER+ RB1-WT/RB1-isogenic-KO pairs and several natural RB1-null ER+ models, with RB protein and phospho-RB status documented. In parallel, it should:

1. Measure competitive growth and viability across time and pemrametostat concentrations, with vehicle, positive-growth-control, and replicate-plate normalization.
2. Measure PRMT5 dependency by validated CRISPRi/CRISPR knockout and rescue with wild-type versus catalytically inactive PRMT5.
3. Confirm drug engagement by SDMA reduction and, ideally, an orthogonal target-engagement assay; show that rescue or drug-resistant PRMT5 restores the phenotype.
4. Test the ER × RB-loss interaction statistically within the same genetic background and account for MTAP status, proliferation rate, and other confounders.
5. Include RB-pathway functional markers beyond RB1 mutation/mRNA, because RB loss, RB phosphorylation, p16/cyclin alterations, and transcriptional E2F activation are not interchangeable.

Until those observations exist, the defensible conclusion is **strong general PRMT5 essentiality and direct pemrametostat–PRMT5 structural engagement, but no demonstrated ER+/RB-deficient selective dependency or selective drug response**.

## Reproducibility map

- Cohort and primary statistics: `analysis/results/final_audit.json`, `analysis/results/depmap_genomewide_ERplus_RB1low_vs_high.csv`, `analysis/results/depmap_ER_threshold_sensitivity.json`.
- Binary interactions and ER definitions: `analysis/results/depmap24q2_binary_interactions.json`, `analysis/results/depmap_er_definition_sensitivity.json`.
- 24Q4 replication: `analysis/results/depmap24q4_sensitivity.json`, `analysis/logs/12_depmap24q4_sensitivity.log`.
- PRISM: `analysis/results/prism_summary.json`, `analysis/results/prism_all_lineages_concordance.json`.
- RNA QC and contrasts: `analysis/tables/geo_count_mapping_qc.csv`, `analysis/results/geo_MCF7_RBKO_vs_WT.csv`, `analysis/results/geo_T47D_RBKO_vs_WT.csv`.
- Splicing: `analysis/results/pemrametostat_splicing_summary.json`, `analysis/results/pemrametostat_MCF7_RBKO_suppa2_events.csv`.
- Structure: `analysis/results/structure_identity_and_H4_overlap.json`, `analysis/tables/9mgl_pemrametostat_contacts.json`.
- Final audit script: `analysis/scripts/11_final_audit.py`; all earlier processing scripts and logs are in `analysis/scripts/` and `analysis/logs/`.
