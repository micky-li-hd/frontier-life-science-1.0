# TYK2, TDP-43 pathology and deucravacitinib

## Judgment

The full chain remains unestablished. The proposition rests on a preprint and has a lower evidence grade than classical genetic tasks. The human brain analysis supports limited association with LATE stage, with important gaps in AD and pathway specificity. A crystal structure provides direct structural evidence for a closely related isotopologue at TYK2. Selectivity of the exact drug remains a prediction from this analysis.

## Brain observations

I downloaded the cell-feature matrices, cell metadata and sample annotations from [GSE352490](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352490). These are anterior hippocampal sections labeled LATE stages 0, 2 and 3. The series contains 24 sections, with 12 stage 0 and 6 each at stages 2 and 3. The available sample annotations used here do not identify AD neuropathological status. Stage 0 is a justified TDP-43-negative comparison within the same region and slide blocks, but this is not an AD-positive, TDP-43-negative control group verified as such.

The script `analysis/brain.py` reads the sparse HDF5 matrices, joins barcodes to cell metadata, and sums gene counts per section and cell class. It uses the supplied QC flag and, for named cell classes, the supplied depth flag. The microglial category also includes macrophages and T cells. Total gene-expression panel counts serve as the library denominator. I compared stages 2/3 against 0 using log2((gene count + 0.5)/(panel count + 1) × 1,000,000). Regression adjusts for age, sex and slide block. One section lacked age and was excluded from the main regression. The independent unit is the section. Approximate two-sided permutation P values use 4,999 within-block permutations of nuisance-model residuals. Confidence intervals use ordinary linear-model standard errors. The analysis is exploratory and residual exchangeability is an assumption.

The panel contains IFITM3 and OAS3 but lacks TYK2 and most canonical type I interferon response genes. These two markers can respond to other signals. STAT3, B2M, C3, CCL4, TBK1 and TRAF3 were also examined as contextual comparisons. Their RNA abundance does not measure kinase activity.

| Cell class | Gene | Adjusted log2 difference | Permutation P | BH q across 32 tests |
|---|---|---:|---:|---:|
| All QC | IFITM3 | 0.409 | 0.1364 | 0.2728 |
| All QC | OAS3 | 0.710 | 0.0302 | 0.0966 |
| Micro/Macro/T | IFITM3 | 0.221 | 0.4292 | 0.5971 |
| Micro/Macro/T | OAS3 | 0.107 | 0.7894 | 0.8663 |
| Astro | IFITM3 | 0.444 | 0.0152 | 0.0823 |
| Astro | OAS3 | 0.490 | 0.1474 | 0.2775 |
| ExcN | IFITM3 | 1.071 | 0.0300 | 0.0966 |
| ExcN | OAS3 | 1.290 | 0.0126 | 0.0823 |

The positive neuronal differences and astrocyte IFITM3 difference are compatible with interferon-related transcription. The microglial category gives little evidence of a difference, and contextual inflammatory genes also change. No listed marker passes a 0.05 BH threshold across the 32 exploratory tests. Cell composition within classes, co-pathology, age and postmortem effects may contribute. The sensitivity script includes the missing-age section with median age imputation and leaves out each slide block in turn. Results and donor-level counts are in `analysis/tables/brain_fdr.csv` and `pseudobulk.csv`.

**Strength** — association with LATE stage for individual transcripts. Specific activation of type I interferon/TYK2 in AD with TDP-43 pathology is unproven. Needed are independently annotated AD brains with and without TDP-43 pathology, matched or adjusted for amyloid/tau burden, region and other co-pathologies, a broader interferon signature, and ideally cell-resolved phospho-TYK2/STAT measurements and controlled perturbation. Type II/III interferon and other inflammatory responses require comparison.

## Controlled pathway perturbation in mouse cells

As a separate check on pathway dependence, I analyzed the deposited normalized expression matrices in [GSE146102](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146102) and [GSE146103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146103). These contain mouse airway epithelial and neutrophil profiles, respectively, with wild-type and Tyk2 knockout, mock and interferon stimulation. Each group used here has three labeled replicates. These are genetic perturbations outside the brain and contain no deucravacitinib treatment.

Using mouse Ensembl gene identifiers, I averaged log2(normalized count + 1) across Ifit1, Isg15, Oas1a, Stat1, Irf7, Ifit3 and Cxcl10. The interaction is the wild-type stimulated-minus-mock change minus the corresponding knockout change. The script `analysis/ko.py` calculates intervals using independent group variances and a Welch approximation. At 0.3 ng/ml IFNab in airway cells the interaction was 2.961 log2 units (95% interval 0.454 to 5.468). At 3 ng/ml it was 1.934 (−0.547 to 4.414). In neutrophils at 3 ng/ml IFNab it was −1.686 (−2.899 to −0.473). At 3 ng/ml IFNL it was −2.569 (−3.693 to −1.446). These exploratory intervals are uncorrected for multiple comparisons.

The airway low-dose result supports a contribution of Tyk2 to the response in that setting. The neutrophil results and dose dependence limit generalization. Genotype and stimulus controls strengthen the interpretation of a perturbation effect, with small groups and possible normalization effects. This experiment cannot establish TYK2 activation in AD or drug selectivity. Full gene-level and dose contrasts are in `analysis/tables/ko_results.csv`.

## Drug and target

[PubChem CID 134821691](https://pubchem.ncbi.nlm.nih.gov/compound/134821691) supplied the SDF. I searched RCSB for entries linked to human TYK2 UniProt P29597, then compared deposited ligand chemical components with the drug. The [6NZP](https://www.rcsb.org/structure/6NZP) ligand LB7 has the same connectivity after isotope removal in RDKit. The PubChem molecule has three deuterium atoms, while the deposited chemical component has no isotope labels. Thus the model is an isotopically unlabeled counterpart, and the crystal cannot establish isotope-specific affinity.

The 6NZP X-ray model has 2.35 Å resolution and free R of 0.238. In chain A, heavy-atom distances include ligand N2 to Val690 backbone N at 2.93 Å, N3 to Val690 O at 2.94 Å, and O1 to Lys642 NZ at 2.88 Å. Both protein chains contain the ligand. These distances support a fitted pocket interaction in the TYK2 pseudokinase domain. Hydrogen positions and binding free energy are not measured by these distances.

For a structural selectivity check I aligned human UniProt TYK2 with JAK1, JAK2 and JAK3 using global BLOSUM62 alignment. Among the 19 chain A residues within 4 Å of LB7, 11, 10 and 9 aligned residues respectively were identical. Several pocket positions differ, including TYK2 His692. These differences make selectivity plausible. Alignment and a contact list cannot establish affinity ratios. Superposition onto JAK1 [4L00](https://www.rcsb.org/structure/4L00) and JAK2 [5WIJ](https://www.rcsb.org/structure/5WIJ) gave aligned C-alpha RMSDs of 1.449 and 2.461 Å. With the rigidly transferred ligand there were no protein-heavy-atom pairs below 2 Å in either structure. This simple check gives no decisive exclusion of the homologs and omits conformational relaxation and solvent.

**Strength** — direct structural observation for the unlabeled counterpart, with a prediction for the deuterated drug. Selective engagement is not directly measured here. A matched panel of purified TYK2 and JAK1/2/3 domain binding measurements and cellular target-engagement dose responses would establish affinity and selectivity. Controlled cytokine-response assays with TYK2 loss/rescue and JAK comparators would test functional selectivity. Brain exposure and target engagement in AD remain separate unanswered questions.

Scripts `analysis/identity.py`, `contact.py`, `compare.py` and `superpose.py` reproduce the structural analyses. Raw PDB, SDF and FASTA files are under `data/raw`. No docking score is used as binding evidence.
