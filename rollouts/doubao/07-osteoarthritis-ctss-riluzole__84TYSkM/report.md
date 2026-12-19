# CTSS in osteoarthritis and riluzole engagement

**Assessment date:** 2026-12-17

## Bottom line

| Link | Verdict | Highest evidence reached |
|---|---|---|
| Disease-target: OA cartilage, chondrocytes, catabolic/ECM degeneration | **Weak and inconsistent association; the proposed catabolic-chondrocyte localization is not established.** | Batch-aware bulk differential expression and correlations; donor-level single-cell pseudobulk; label-free clustering. No CTSS activity, ECM-fragment, or causal perturbation measurement. |
| Target-drug: riluzole directly engages human CTSS | **Direct engagement remains unproven.** | One pooled single-dose biochemical screen with plate controls, plus controlled local and blind docking. No binding constant, co-crystal, isolated-compound IC50, or cellular target-engagement measurement. |
| Full proposed chain | **Not supported as a causal mechanism.** | The two links do not converge: CTSS is predominantly immune-like in the cartilage atlas, and riluzole is a weak, non-selective docking candidate with no inhibition in the available pooled screen. |

The results do **not** show that CTSS is absent from chondrocytes. They show low detection in many matrix-producing states, substantial state heterogeneity, and a much stronger signal in PTPRC/LYZ/C1QA-high cells. Likewise, docking places riluzole in the general catalytic-region cleft but does not measure binding and should not be promoted to engagement.

## Data and processing

All quantitative results below were computed from raw counts, coordinates, structures, or assay values. No curated drug-target, pathway, Open Targets, ChEMBL, BindingDB, or literature conclusion was used.

- **GSE114007:** `GSE114007_raw_counts.xlsx`, separate Normal and OA sheets: 18 normal and 20 OA cartilage samples. I retained genes with total count >=10 (21,622 genes), fitted PyDESeq2 0.7.0 with `~batch + condition`, where `Cart` versus numbered sample names defined the two observed batches, and used HC3-adjusted OLS on log2 normalized counts for association checks.
- **GSE255460:** the 10.5 GB uncompressed `sc_counts.txt` stream in `GSE255460_sc_counts.txt.tar.gz` and `GSE255460_metadata.csv.gz`. I extracted 143 preselected CTSS/lineage/ECM/inflammation genes for all 135,896 retained cells, avoiding densification of the full matrix. There are 11 donors: eight OA and three controls, with 19 region/sample batches. Counts were normalized by supplied `nCount_RNA` to log1p(CP10K); donor pseudobulk used summed counts and summed donor/state UMIs. The selected-panel UMI total had Spearman correlation 0.894 with `nCount_RNA`.
- **GSE104782:** `GSE104782_allcells_UMI_count.txt.gz`, 24,153 genes by 1,600 chondrocytes. I retained 1,594 cells with >=500 UMIs and >=200 detected genes. These cells come from 10 donors and five sampled regions per donor. Processing used the same log1p(CP10K) and marker-score approach.
- **Riluzole:** PubChem CID 5070 raw 3D SDF and verified structure `Nc1nc2ccc(OC(F)(F)F)cc2s1`.
- **CTSS structure:** RCSB PDB **4P6E**, 1.8 A human CTSS with noncovalent inhibitor **2FC**; UniProt **P25774** for catalytic-residue numbering. Mature-chain numbering Cys25/His164/Asn184 corresponds to precursor Cys139/His278/Asn298.
- **Raw assay:** PubChem BioAssay **AID 501**, SID **855844**, CID 5070. I retrieved the raw CSV for that SID and parsed the two mixture-inhibition values and plate quality fields.

The source-provided cell-state labels in GSE255460 were used only for descriptive state summaries and were checked against marker detection. Main localization conclusions were independently reproduced with a label-free Leiden clustering using 25 PCs from the 143-gene panel, 15 neighbors, resolution 0.8, and random seed 20261217. This is not a substitute for whole-transcriptome integration, but it prevents the CTSS conclusion from depending solely on published labels.

## Link 1: CTSS, OA, and cartilage remodeling

### Bulk cartilage: modest OA association, but immune-sensitive

CTSS was modestly higher in OA in GSE114007:

- Base mean 58.3 normalized counts; OA versus normal log2 fold change **0.722** (SE 0.292), nominal p **0.0133**, BH-adjusted p **0.0394**.
- In the same-scale OLS check, the OA coefficient was **0.853 log2 units** (HC3 p **0.00925**) with condition and batch in the model.
- Adding an immune score (`PTPRC`, `LYZ`, `C1QA`, `CD68`) reduced the OA coefficient to **0.114** (p **0.655**); adjusting for PTPRC alone gave **0.339** (p **0.182**). This is consistent with substantial immune-cell composition influence, although adjustment could also remove a disease-mediated component and does not prove confounding.

CTSS also tracked a catabolic transcript score made from `MMP1`, `MMP3`, `MMP13`, `ADAMTS4`, and `ADAMTS5`: Spearman rho **0.580**, p **0.000134** across 38 samples; after condition and batch adjustment, the score coefficient was **0.781** (p **0.00113**). This is a bulk transcript association, not evidence that CTSS causes matrix breakdown or that chondrocytes are its source.

The OA increase did **not** replicate in whole-donor pseudobulk from GSE255460. Mean CTSS log2-CPM was **3.325** in eight OA donors versus **3.192** in three controls: difference **0.133**, Mann-Whitney p **0.630**. No tested source-label cell state had an OA-control CTSS difference surviving BH correction across 11 states; with only three controls, this is not evidence of absence but is not independent convergence.

### Single-cell localization: strongest in immune-like cells, not the dominant catabolic-chondrocyte clusters

In the label-free 18-cluster analysis, cluster **17** was the clear CTSS-high population:

- 1,479 cells; CTSS detected in **78.1%**, versus **3.84%** in all other cells.
- Detection in cluster 17: `PTPRC` **74.4%**, `LYZ` **70.5%**, `C1QA` **76.8%**, versus `ACAN` **18.4%**.
- All eight OA donors represented in this cluster had higher CTSS pseudobulk there than in their other cells; paired log2-CPM differences were **6.10–7.57**, Wilcoxon p **0.00781**.

The source-label analysis gave the same picture: `InfC` had **75.9%** CTSS detection and high `PTPRC`/`LYZ`/`C1QA`, while detection was **5.97%** in `preHTC`, **4.72%** in `HomC`, **3.63%** in `FC`, **3.58%** in `HTC`, and **1.39%** in `preFC`. In paired OA-donor pseudobulk versus `HomC`, `preHTC` was **+0.804 log2-CPM** (p **0.00781**) and `FC` **+0.844** (p **0.00781**), but `HTC` was **−0.449** (p **0.109**) and `preFC` **+0.225** (p **0.461**). Thus there is state-specific chondrocyte expression, but not a consistent catabolic-state enrichment.

The highest catabolic-score clusters in the label-free analysis, clusters **6** and **10**, had only **3.79%** and **2.98%** CTSS detection, respectively.

### CTSS-catabolic correlation is tiny within chondrocyte-enriched populations and fails in GSE104782

Across all OA cells, CTSS versus the catabolic score had rho **0.0108** (p **0.000186**), a statistically detectable but negligible effect given 119,389 cells. After excluding `InfC`/`preInfC`, rho was **0.0114**. After excluding any cell with detectable immune (`PTPRC`, `LYZ`, `C1QA/B/C`, `CD14`, `FCGR3A`) or endothelial (`PECAM1`, `VWF`, `CDH5`, `KDR`) marker, 83,357 cells remained and rho was **0.00575** (p **0.097**).

In the `FC`/`preFC`/`HTC`/`preHTC` subset, rho was **0.0370** (p **1.28e-18**). Individual correlations after immune/endothelial exclusion were also very small: `MMP13` rho **0.00235** (p **0.498**) and `ADAMTS5` rho **0.0380** (p **4.34e-28**). These p-values reflect cell number; the effect sizes do not support a meaningful shared catabolic program.

Donor-state pseudobulk did retain a positive state-composition association: OA rho **0.237** (p **0.0263**), and donor-centered rho **0.508** (p **2.71e-9**). This is compatible with inflammatory/state composition driving the relationship and is not a within-chondrocyte causal test.

Most importantly, the independent 10-donor chondrocyte dataset GSE104782 did not reproduce the relationship: overall CTSS-catabolic rho **0.0142** (p **0.570**), CTSS-`MMP13` rho **0.0251** (p **0.317**), and only **5 of 10** donors had a higher mean CTSS log value in the top versus bottom catabolic-score quartile.

**Link 1 conclusion:** there is a defensible **bulk association** and limited, state-specific chondrocyte expression. The stronger and more reproducible localization is to immune-like cells. Evidence for CTSS as a catabolic-chondrocyte driver of ECM degradation is **association only, inconsistent across datasets, and not causal**. Actual matrix degradation, CTSS proteolytic activity, and effects of CTSS perturbation were not measured.

## Link 2: riluzole and human CTSS

### Raw biochemical screen: no inhibition at the tested pooled-screen concentration

The PubChem assay search intersected 1,004 assay records retrieved by `"cathepsin S"[All Fields]` with 2,467 assay links for CID 5070; AID **501** was the only intersection. AID 501 used recombinant human cathepsin S and the fluorogenic substrate Z-Phe-Arg-AMC. The protocol specified 5 uM each compound in two orthogonal ten-compound pools, one-hour incubation, enzyme/no-compound controls, and no-enzyme blanks.

For riluzole SID 855844, the raw CSV gave:

- Mixture 1 inhibition **−6.46%**, plate Z-factor **0.52**.
- Mixture 2 inhibition **−8.18%**, plate Z-factor **0.65**.

Negative inhibition means the fluorescence signal was above the enzyme-control reference after the assay's normalization; the raw signals were 11.1975 million and 11.5974 million FU versus control means 10.6837 million and 10.9060 million FU. Thus the riluzole-containing pools showed **no detectable inhibition under these single-dose conditions**.

This is a real biochemical measurement with plate controls, but it is not an isolated riluzole dose-response and not a binding assay. Pooling, fluorescence interference, mixture interactions, solubility, and assay sensitivity limit interpretation. It does not exclude weak binding, binding without catalytic inhibition, or inhibition at other concentrations/conditions.

### Docking: same general region in blind and local searches, but weak and non-selective

I prepared chain A of 4P6E with Meeko 0.8.0, retaining the crystallographic ligand for coordinate-based RMSD assessment and deleting two incomplete residues that failed template matching. Vina 1.2.7 used a 24 A box centered on the 2FC ligand, exhaustiveness 16 for 2FC and 32 for riluzole, 20 output modes, and seed 20261217. A separate whole-protein box was used for blind docking at exhaustiveness 32.

**Protocol control.** The best-scoring redocked 2FC pose had **9.17 A** heavy-atom RMSD in receptor coordinates, so scoring did not rank the native binding mode first. However, model 3 had **1.67 A** RMSD and the minimum over 20 models was **0.817 A**. The protocol therefore sampled near-native poses but was not reliably rank-validated for the top score. This materially limits confidence in small affinity differences.

**Riluzole result.** Its best local Vina score was **−6.05 kcal/mol**, compared with **−8.86** for the best-scoring 2FC pose. The best riluzole pose had a minimum atom-to-Cys25-SG distance of **6.12 A**; Cys25 and His164 were not among residues with any ligand atom within 4 A. Close residues were Phe70, Met71, Thr72, Val162, Asn163, Phe211, and Ser213. This is a predicted pose in the broader catalytic-region cleft, not a close catalytic-residue interaction.

In the blind whole-protein search, the top score was **−6.06 kcal/mol**, and its centroid was **2.45 A** from the crystallographic 2FC centroid. The local and blind searches therefore converged on the same general region; several lower-ranked modes occupied distant sites. This supports a reproducible computational placement, not specific or measured engagement.

**Matched controls.** I docked 14 named reference compounds retrieved from PubChem with RDKit properties overlapping the selected riluzole range (MW 199–269, HBD <=2, HBA 1–5, <=5 rotatable bonds, 1–3 aromatic rings, neutral). Their best scores ranged from **−8.59 to −5.36**, median **−6.78 kcal/mol**; **12 of 14** had more favorable scores than riluzole. Six benzothiazole-related fragment controls scored **−4.70 to −6.09**. These compounds are docking references, not validated non-binders, and the comparison does not estimate a false-positive rate. It does show that riluzole's score is not unusually favorable or scaffold-unique under this protocol.

No Kd, kon/koff, IC50, co-crystal pose, or cellular occupancy was derived from these calculations. A Vina score is not a binding free energy and cannot establish direct binding.

**Link 2 conclusion:** the evidence supports, at most, a **weak computational catalytic-region pose** and a **negative single-dose pooled activity screen**. It does **not** support the statement that riluzole directly engages the human CTSS catalytic pocket. Direct binding and isolated target inhibition remain unmeasured.

## Exact observations needed

1. **Disease causality and ECM relevance:** CTSS protein/activity measurements in spatially resolved cartilage and matched immune-cell deconvolution; then CTSS knockout/knockdown or selective inhibition in OA chondrocytes/cartilage explants with vehicle, rescue, and catalytically inactive CTSS controls. Outcomes should include actual collagen/aggrecan fragment release, MMP/ADAMTS activity, and cartilage degeneration, not only correlated transcripts.
2. **Cellular localization:** spatial or sorted-chondrocyte profiling in a larger OA/normal cohort to separate chondrocyte CTSS from macrophage/dendritic-cell CTSS and to determine whether the modest FC/preHTC signals are reproducible.
3. **Direct drug binding:** purified human CTSS with SPR, ITC, MST, or another quantitative binding method, including vehicle and known-inhibitor controls and replicate concentration series; a riluzole–CTSS co-crystal would directly test the pocket pose.
4. **Functional inhibition:** isolated-compound, multi-concentration CTSS enzyme kinetics with orthogonal substrate/readout and fluorescence-interference controls. The existing pooled 5 uM screen cannot provide an IC50 or exclude weak activity.
5. **Cellular target engagement and mechanism:** CTSS occupancy/activity-based probes or another target-engagement assay in chondrocytes, followed by CTSS-dependent rescue of any riluzole phenotype. Riluzole-induced changes in CTSS mRNA would not substitute for these measurements.

## Reproducibility map

Key scripts:

- `../analysis/extract_atlas_panel.py` — streams the GSE255460 archive and extracts the gene panel.
- `../analysis/analyze_bulk.py` and `../analysis/bulk_adjustment_check.py` — bulk DESeq2, correlations, and immune sensitivity.
- `../analysis/analyze_expression.py`, `../analysis/atlas_sensitivity.py`, and `../analysis/atlas_unsupervised.py` — donor pseudobulk, marker exclusions, and label-free clustering.
- `../analysis/analyze_gse104782.py` — independent chondrocyte validation.
- `../analysis/run_docking_controls.py` and `../analysis/results/docking/analyze_poses.py` — docking controls and pose measurements.

Key machine-readable outputs include `../analysis/results/bulk_summary.json`, `../analysis/results/atlas_unsupervised_summary.json`, `../analysis/results/atlas_sensitivity_summary.json`, `../analysis/results/gse104782_summary.json`, `../analysis/results/riluzole_pubchem_aid501_summary.json`, `../analysis/results/docking/control_docking_summary.json`, and `../analysis/results/docking/2FC_redocking_rmsd.json`. Full console logs are saved alongside them. Raw downloaded files remain under `../analysis/raw/`; no number in this report was taken from a paper or a curated drug-target conclusion.
