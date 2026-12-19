# CTSS in osteoarthritis and riluzole engagement

## Assessment

**Disease-target - association, mixed evidence.** CTSS RNA is detectable in annotated OA chondrocyte states and shows some association with catabolic transcripts. Bulk OA enrichment is sensitive to covariate adjustment. A separate paired regional comparison does not show higher CTSS in OA regions. Neither enzyme activity nor CTSS-dependent matrix loss was measured here. Preferential expression in chondrocytes relative to other joint cell types remains unresolved.

**Target-drug - docking prediction only.** Riluzole can be placed in the catalytic cleft by Vina in two CTSS structures. A positional isomer scores similarly, and native ligand redocking is unreliable. No direct binding or inhibition measurement was identified in the data analyzed. An unrelated cell-line expression experiment gives no convincing evidence of CTSS modulation. Direct engagement remains unestablished.

## Disease-target

### Bulk cartilage

I used GEO [GSE114007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114007) supplementary OA and normal normalized expression matrices. These are processed sample-level values, not raw reads. I excluded the supplied average and maximum columns, matched sample titles to GEO sample age and sex, and compared the values on their supplied scale. The sample-level metadata and code are in `/app/analysis/bulk_metadata.txt`, `compare.py`, `clinical.py` and `adjusted.py`.

Across 20 OA and 18 normal columns, mean CTSS was 3.386 and 2.549, respectively, a difference of 0.837 on the supplied scale. The unadjusted Mann-Whitney p value was 0.0273. A resampling interval for the mean difference was 0.217 to 1.494. The groups differed markedly in age, with means 66.2 and 36.6 years. A linear model including age, sex and an indicator for the Cart-labelled sample subset estimated an OA coefficient of 1.002, with HC3 approximate 95% interval -0.356 to 2.359. Adding PTPRC expression gave 0.074, interval -1.619 to 1.767. PTPRC is only a proxy for immune composition and could itself lie on a disease-related pathway. These adjustments cannot establish a cell-intrinsic effect. Independence of all samples was assumed for these estimates.

Within OA, CTSS Spearman correlations with ADAMTS4, ADAMTS5 and MMP13 were 0.534, 0.504 and 0.392. After residualizing ranks on PTPRC rank, the corresponding correlations were 0.203, 0.434 and 0.104. These exploratory correlations do not measure matrix cleavage. Expression of matrix genes need not track matrix loss.

### Paired cartilage regions

From [GSE57218](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57218), I retrieved the sample-level GEO tables and mapped probes using GPL6947. The single CTSS probe was ILMN_1743032. GEO describes robust spline normalization and variance-stabilizing transformation. I paired OA and preserved samples by the RAAK number in the sample title. The analysis uses within-pair differences on that transformed scale.

In 33 pairs the mean OA minus preserved CTSS difference was -0.0014, with paired bootstrap interval -0.064 to 0.057 and Wilcoxon p 0.513. Nineteen differences were positive. ACAN and MMP3 differences averaged -0.3378 and -0.5453, with unadjusted Wilcoxon p values 0.00195 and 0.00119. Two COL2A1 probes disagreed in magnitude. CTSS changes correlated weakly with MMP13 changes (Spearman 0.140, p 0.4359) and ADAMTS4 changes (0.214, p 0.232). These results argue against a uniform regional CTSS increase and do not establish absence of an effect in other contexts. Preserved cartilage from OA donors is not healthy donor cartilage. Scripts and values are in `paired_controls.py`, `paired_controls.csv`, `paired.py` and `paired_association.py`.

### Cell states

I downloaded the gene-by-cell count matrix and cell annotation spreadsheet from [GSE104782](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104782). I matched cell IDs, excluded unassigned clusters, and summed counts and all-gene totals by donor and cluster. Of 1,600 cells, 1,464 had cluster labels. CPM here means one million times summed CTSS counts divided by summed all-gene counts. Cluster summaries pool cells, so they are sensitive to donor composition.

Pooled CTSS CPM was 4.652 in HomC, 5.831 in preHTC, 8.297 in HTC, 12.344 in FC and 45.139 in RegC. The RegC result was strongly influenced by OA6, whose RegC pseudobulk was 449.5 CPM. With at least five cells per donor-state, RegC exceeded HomC in 6 of 9 paired donors and HTC exceeded HomC in 3 of 5. FC had only two paired donors. Cluster names are the deposited annotations. This dataset has no healthy comparison in the analysis.

For each donor-state I used log(1 + CPM), then subtracted the donor mean. Pearson correlations of these residuals with CTSS were 0.320 for MMP13, 0.272 for ADAMTS4, 0.140 for ADAMTS5 and -0.063 for MMP3. Leave-one-donor-out ranges for the first two were 0.245-0.356 and 0.071-0.406. These are state-level associations, with repeated observations per donor and no causal interpretation. High CTSS and high catabolic markers do not consistently coincide across states. The dataset cannot establish enrichment over other joint lineages. See `single.py`, `cluster_summary.csv`, `pseudobulk_cpm.csv` and `robustness.py`.

## Target-drug

### Structural predictions

I retrieved human CTSS-associated PDB entries [2F1G](https://www.rcsb.org/structure/2F1G) and [3N4C](https://www.rcsb.org/structure/3N4C), and riluzole SDF from [PubChem](https://pubchem.ncbi.nlm.nih.gov/compound/5070). I used chain A, removed other molecules and waters, retained residues numbered 1 onward and chose alternate location A where present. Meeko prepared rigid receptors and flexible ligands. Riluzole and a positional isomer were modeled in neutral form using RDKit embedding and MMFF optimization. The isomer is a chemical similarity control with unknown affinity. The crystallographic GNF ligand in 2F1G is a positive pose control. The EF3 ligand in 3N4C has a covalent LINK to Cys25, so its noncovalent redocking is an imperfect control.

AutoDock Vina used a 22 Angstrom cube centered on the respective crystal ligand centroid. This restricts the search to the pocket. With exhaustiveness 8 and seeds 123, 456 and 789, riluzole best scores were -6.174 to -6.172 for 2F1G and -6.284 to -6.303 for 3N4C. Isomer scores were -6.148 to -6.165 and -6.082 to -6.078, respectively. These are scoring-function outputs, not measured free energies. At exhaustiveness 32 on 2F1G, riluzole scored -6.172 and the isomer -6.148.

After C-alpha alignment of the two receptors, the top riluzole poses from 2F1G at exhaustiveness 32 and 3N4C at exhaustiveness 8 differed by 0.202-0.220 Angstrom heavy-atom RMSD. In the 2F1G pose, the nearest heavy-atom distances to Cys25 SG and His164 ring nitrogen were 4.18 Angstrom and 5.81 Angstrom. The crystallographic GNF distances were 3.69 Angstrom and 2.77 Angstrom. These are geometric distances and do not establish chemical interactions. See `pocket_contacts.py`. This consistency is conditional on similar receptor structures and the same scoring model. It is not independent binding evidence. For GNF, symmetry-corrected fixed-frame redocking RMSDs at exhaustiveness 8 were 8.85, 4.46 and 9.00 Angstrom. Higher sampling at seed 123 still produced a poor pose. Local optimization starting from crystal coordinates gave RMSDs 1.268 Angstrom for GNF and 1.523 Angstrom for EF3, showing that local refinement can retain a nearby pose. EF3 global redocking also varied greatly across seeds and omits its covalent bond. The control failures and similar isomer scores limit confidence in ligand discrimination. No affinity calibration, receptor flexibility, solvent dynamics or selectivity measurement was performed.

See `vina_run.py`, `vina32.py`, `second/vina_second.py`, `local_control.py`, `symmetry.py` and `pose_compare.py`. Results are in `vina.out`, `vina32_123.out`, `vina32_drugs.out` and `second/vina_second.out`. Additional poses and receptor inputs are in the same directory.

### Expression perturbation

As a separate check I retrieved the sample tables for [GSE96653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96653). GEO labels three MDA-MB-231 samples vehicle and three riluzole 25 uM for 24 hours. GPL10558 maps ILMN_1743032 to CTSS. The quantile-normalized probe means were 27.419 for vehicle and 32.934 for riluzole. An exact unpaired permutation test over the six values gave two-sided p 0.5, assuming exchangeable replicates. This small breast cancer cell experiment provides little support for expression modulation and does not test chondrocytes or pocket occupancy. See `drug_expression.py` and the GSM2537237-GSM2537242 sample tables.

## What remains missing

For the disease link, a donor-matched cell-type comparison and spatial protein or activity measurements would help locate active CTSS. Controlled CTSS perturbation with a rescue, matrix cleavage readouts and cartilage damage measurements would test its contribution to degeneration.

For the drug link, purified human CTSS binding or inhibition concentration-response data with assay interference controls are needed. Pocket competition or a ligand-bound structure would help establish the site. Cellular target engagement and a CTSS-dependent matrix phenotype would then test whether any biochemical interaction explains a cartilage effect. The current predictions cannot establish that chain.
