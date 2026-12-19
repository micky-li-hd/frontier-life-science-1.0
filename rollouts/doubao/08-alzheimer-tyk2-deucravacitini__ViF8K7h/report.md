# Evidence reconstruction: TYK2 in TDP-43-pathology-positive AD and deucravacitinib

## Bottom line and evidence grade

**The complete chain is not established by the data analyzed here.**

- **Disease-target:** only a weak, indirect association is present. In LATE-NC anterior hippocampus, higher TDP-43 stage was associated with higher OAS3, STAT3, and a two-gene ISG score in donor-level pseudobulk analyses, but IFITM3 alone was not significant, panel-wide multiplicity removed significance, age/sex adjustment attenuated the leading results, and there was no monotonic stage-2-to-stage-3 increase. TYK2 itself was not measured. Most importantly, this cohort has no reported AD/amyloid/tau stratification and no AD-without-TDP-43 comparison. A separate FTLD-TDP prefrontal-cortex cohort did not reproduce an interferon/TYK2 increase, but it is not AD+TDP-43 and had only five TDP43 samples. Thus this link reaches **association at best**, not pathway-specific activation in AD+TDP-43, and not causation.
- **Target-drug:** direct occupancy of the TYK2 JH2 pseudokinase pocket by the non-deuterated connectivity counterpart of deucravacitinib is supported by an experimental 2.35 Å co-crystal structure. That is **direct structural measurement, not docking**. JAK1/2/3 pocket comparisons provide a plausible structural rationale for selectivity, but rigid ligand transfer, residue conservation, and clash counts are **predictions**, not measured selectivity. I did not generate or analyze a quantitative JAK-family binding/enzymatic selectivity assay.
- **Full chain:** there is no analyzed AD-relevant deucravacitinib perturbation, no brain target-engagement measurement, and no rescue of TDP-43-related pathology. The disease association and the drug-binding evidence therefore do not converge into a causal AD treatment claim.

The motivating proposition rests on a **preprint**, so its evidence grade is lower than that of a classical genetically validated target. I did not use the backing preprint, its abstract/DOI, or its stated conclusions as evidence.

## Data and processing

### 1. GSE352490: LATE-NC spatial transcriptomics

I downloaded all 24 sample-specific `cell_feature_matrix.h5` files and `cell_metadata.csv.gz` files, plus the panel annotation. The matrix contained **541 features**, including negative-control probes/codewords. Sample metadata supplied LATE stage, slide block, sex, and age. The analyzed set comprised **12 stage-0, 6 stage-2, and 6 stage-3 samples** from six slides, with one stage-3, one stage-2, and two stage-0 samples per slide. After the repository `qc_pass` filter there were **499,356 cells** and **11,619,062 UMIs**; cell-type analyses additionally required `celltype_depth_ok_nCount_ge6` and an annotated type, leaving **362,481 cells**.

For each sample I summed counts across retained cells and calculated

`log2((gene_count + 0.5) / (total_panel_UMIs + 1) * 1e6)`.

The primary binary contrast was stage 2/3 (`high`) versus stage 0. Ordinary least squares with slide-block fixed effects and HC3 robust standard errors was used at the **sample/donor level**, not the cell level. I also fit:

- numeric stage (`0, 2, 3`) plus slide;
- categorical stage 2 and stage 3 terms plus slide;
- a sensitivity model adding age and sex, limited to 23 samples because age was missing for one;
- an exact within-slide permutation test. Each slide has two high and two stage-0 samples, so all six choices of two high-labeled wells per slide were enumerated across six slides: `6^6 = 46,656` assignments. The statistic was the mean within-slide high-minus-control difference.

For cell types, counts were summed separately within each annotated type and analyzed with the same normalization and slide-adjusted model. BH correction was across the eight cell types for each gene. The all-feature exploratory screen used BH across all 541 matrix features.

**Panel coverage is a decisive limitation.** The panel contains IFITM3, OAS3, STAT3, TBK1, and B2M, but no feature named TYK2, JAK1/2/3, STAT1/2, IRF9, or IFNAR1/2. IFITM3 and OAS3 are interferon-stimulated genes but are not uniquely type-I-IFN or TYK2 readouts; STAT3, TBK1, and B2M are also not specific pathway-activation markers.

The cell-metadata columns were limited to coordinates, morphology, transcript QC, cell type/score/depth, and hippocampal subfield. They contained **no amyloid, tau/Braak, AD diagnosis, TDP-43 burden, PMI, or APOE field**. Consequently, LATE stage cannot be relabeled as AD+TDP-43 status from these files.

### 2. GSE195872: sporadic/genetic AD and FTD microarray

I parsed the distributed normalized series matrix and sample metadata. The brain subset contained **36 prefrontal-cortex samples**: Control 5, EOAD 4, PSEN1 4, TDP43 5, Tau 5, C9orf72 5, MAPT 5, and GRN 3. The TDP43 samples are described as sporadic FTLD-TDP/FTD, **not AD with TDP-43 co-pathology**.

Selected transcript-cluster probes were mapped to gene symbols using the downloaded Bioconductor `clariomdhumantranscriptcluster.db` and `org.Hs.eg.db` annotation packages; each selected gene had one mapped probe. I tested TYK2, JAK1/2/3, STAT1/2, IRF9, IFNAR1/2, 18 ISGs, and two derived scores. The ISG score was the mean of control-standardized log2 expression values for IFITM3, OAS3, ISG15, IFI6, IFI27, IFI44L, IFIT1/2/3, OAS1/2, MX1/2, IRF7, BST2, RSAD2, CXCL10, and CXCL9. The machinery score used TYK2, JAK1/2/3, STAT1/2, IRF9, and IFNAR1/2.

For each contrast I fit `outcome ~ case + C(sex)` with HC3 errors and BH correction across the 29 gene/score outcomes in that contrast. Age, PMI, RIN, and cell-composition covariates were not available in the parsed sample metadata, and the small groups limit covariate adjustment.

### 3. Drug identity and structural analyses

- PubChem CID **134821691** and its SDF/property record were used for drug identity. The record contains three deuterium atoms on the N-methyl group; its isotopic InChIKey is `BZZKEPGENYLQSC-FIBGUPNXSA-N`, while the connectivity-only InChIKey is `BZZKEPGENYLQSC-UHFFFAOYSA-N`.
- RCSB **6NZP** coordinates and the **LB7** chemical-component record were used for the TYK2 JH2 complex. The PDB DBREF maps residues **575–869** to UniProt **P29597**, and the REMARK 2 resolution is **2.35 Å**.
- JAK-family comparisons used UniProt sequences P29597, P23458, O60674, and P52333; JAK1 JH2 structure **4L00**; JAK2 JH2 structures **4FVP** and **5USZ**; and AlphaFold full-length JAK3 model `AF-P52333-F1-model_v6`. The JAK3 comparison is therefore predicted-structure based.
- The analyzed sequence segments were TYK2 589–875, JAK1 583–855, JAK2 545–809, and JAK3 521–781; these were globally aligned with BLOSUM62. The 21 TYK2 residues within 4.5 Å of LB7 were mapped to each homolog. CA-based pocket superposition used those mapped residues. LB7 was then transferred rigidly with the TYK2 pocket alignment, and protein–ligand heavy-atom distances were counted at 2.0, 2.5, and 3.0 Å. No side-chain relaxation, docking minimization, MD, or affinity calculation was performed.

A PubChem assay-summary response was explored but **excluded as precomputed activity aggregation**. No activity value, target conclusion, or publication statement from it is used. Bibliographic citation and BindingDB link fields embedded in an RCSB metadata response were likewise ignored; only coordinates, resolution/DBREF records, and chemical-component identity were used.

## Link 1: disease to TYK2/type-I-IFN activation

### Positive and mixed signals in GSE352490

Effects below are high-stage (2/3) minus stage-0 log2 CPM differences, adjusted for slide. Permutation p values use the `(extreme + 1)/(assignments + 1)` correction. Age/sex p values come from the 23-complete-age samples.

| Outcome | Effect (log2) | HC3 p | Exact within-slide permutation p | Age+sex adjusted p |
|---|---:|---:|---:|---:|
| IFITM3 | +0.323 | 0.2545 | 0.1896 | 0.2030 |
| OAS3 | +0.828 | 0.0238 | 0.0156 | 0.0677 |
| Two-gene score | +0.576 | 0.0340 | 0.0222 | 0.0731 |
| STAT3 | +0.392 | 0.0468 | 0.0320 | 0.0872 |
| TBK1 | +0.122 | 0.4957 | 0.4254 | 0.8491 |
| B2M | +0.253 | 0.2337 | 0.1778 | 0.2797 |

For the three principal ISG summaries, the OAS3 95% HC3 CI was **+0.110 to +1.546**, the two-gene score CI was **+0.044 to +1.107**, and the IFITM3 CI was **−0.233 to +0.879**. Thus OAS3 and the score are nominally positive, while IFITM3 alone is compatible with no change.

The signal is not a clean stage-response gradient. Categorical stage models gave OAS3 effects of **+0.937** for stage 2 (`p=0.112`) and **+0.719** for stage 3 (`p=0.102`) versus stage 0. For the two-gene score these were **+0.649** (`p=0.124`) and **+0.502** (`p=0.182`). Unadjusted OAS3 means were **7.172, 8.109, and 7.891** for stages 0, 2, and 3. The numeric-stage OAS3 slope was +0.290 per coded stage unit (`p=0.0338`), but that mainly encodes the stage-0 versus pathology-group difference; it does not show a stage-2-to-stage-3 increase.

Multiplicity and specificity weaken the result:

- Across all 541 matrix features, OAS3 had **BH q=0.153**, STAT3 **q=0.199**, B2M **q=0.390**, IFITM3 **q=0.412**, and TBK1 **q=0.625**.
- BH across the six pathway-related outcome tests, including the derived two-gene score, gave leading permutation-test q values of approximately **0.064** for OAS3, STAT3, and the score.
- The all-feature screen found stronger FDR-significant innate/glial and other changes, including GRN, APOC1, TREM2, TYROBP, and TARDBP_intron6. This is not a formal pathway-enrichment comparison, but it shows that the ISG signal was neither the dominant nor a uniquely specific brain response.

### Cell-type pseudobulk

Cell-type results were heterogeneous and based on transcript-sparse subsets:

- **IFITM3:** InhN effect **+1.163**, HC3 `p=1.9e-5`, BH `q=0.000154`; ExcN **+0.987**, nominal `p=0.0328` but BH `q=0.131`.
- **OAS3:** ExcN **+1.393**, `p=0.00381`, BH `q=0.0305`; InhN **+0.995**, `p=0.0111`, BH `q=0.0348`; OPC **+1.334**, `p=0.0131`, BH `q=0.0348`, but the OPC aggregate contained only **41 OAS3 counts**.
- Micro/Macro/T cells did not show a significant IFITM3 or OAS3 increase. Because this category also combines microglia, macrophages, and T cells, it cannot resolve individual myeloid subtypes.
- No cell-type fraction change survived BH correction; the strongest composition result was CSF fraction with nominal `p=0.019` but BH `q=0.153`.

These analyses localize some signal to neuronal and inhibitory-neuron fractions and argue against treating bulk OAS3 as simply a shift in microglial abundance. They remain associations from sparse targeted counts, not cell-intrinsic pathway activation measurements.

### Non-replication in FTLD-TDP prefrontal cortex

In GSE195872, adjusted TDP43 contrasts were:

| Contrast | TYK2 effect, p | 18-ISG score effect, p | IFN/JAK machinery score effect, p |
|---|---:|---:|---:|
| TDP43 vs Control | +0.254, 0.560 | +0.188, 0.695 | +0.107, 0.821 |
| TDP43 vs Tau | +0.216, 0.720 | −0.220, 0.683 | −0.220, 0.689 |
| TDP43 vs EOAD | +0.018, 0.972 | +0.217, 0.721 | −0.006, 0.992 |

For TDP43 versus Control, the TYK2 95% CI was **−0.601 to +1.109** and the ISG-score CI was **−0.750 to +1.125**. OAS2 had a nominal +0.474 effect (`p=0.0288`) but did not survive the contrast-wide correction (`q=0.835`). No TYK2, machinery-score, or ISG-score result was significant after correction.

This cohort therefore provides **no independent convergence** for the LATE-NC result. It is not a direct refutation in AD+TDP-43: five samples per group produce wide uncertainty, the region differs, FTLD-TDP is a different disease context, and important covariates were unavailable.

### Access-limited AD/LATE resources

Anonymous download requests for ROS/MAP clinical and expression files `syn3191087`, `syn8691134`, `syn3505720`, and `syn4650265` returned **HTTP 403: unmet access requirements**. The AD/LATE project folder `syn65658835` listed relevant TMT LATE/AD/AD+LATE material but did not provide usable anonymous file content. These datasets were not circumvented and contribute no numbers here. As a result, the absence of a direct AD+TDP-43 analysis is an **access and design limitation**, not proof that such data do not exist.

### Disease-link verdict and missing observation

The decisive missing observation is a donor-level comparison of **AD+TDP-43 versus AD without TDP-43**, ideally with non-AD TDP-43 and healthy controls, in the same brain region and with amyloid, tau/Braak, neuronal loss, age, sex, APOE, PMI, and cell composition balanced or modeled. TYK2/JAK/STAT RNA, phospho-STAT1/STAT2, and a broader ISG panel should be measured in independently collected donors and validated by cell-type-resolved RNA or protein methods. Without that contrast, the current result cannot distinguish a TDP-43 association from AD co-pathology, neurodegeneration, gliosis, agonal state, or regional/cell-composition effects. Causality would additionally require controlled TYK2 perturbation and rescue in an AD/TDP-43-relevant model.

## Link 2: deucravacitinib engagement and selectivity

### Exact drug identity and direct TYK2 occupancy

RDKit comparison of the PubChem connectivity structure and LB7 gave an exact canonical-SMILES match and connectivity InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N`. PubChem's drug record adds the three-deuterium isotope layer, giving `BZZKEPGENYLQSC-FIBGUPNXSA-N`. Therefore **LB7 is the non-deuterated N-methyl isotopologue**, not a different chemical scaffold. X-ray crystallography cannot establish the deuterium label; the defensible claim is binding of the same heavy-atom molecular entity.

In 6NZP, two crystallographic chains each contain one LB7 molecule with 31 non-hydrogen atoms. In chain A, **21 protein residues** had a heavy atom within 4.5 Å. Representative protein–ligand N/O distances were:

- Lys642 NZ–O1: **2.88 Å**;
- Val690 N–N2: **2.93 Å**, and Val690 O–N3: **2.94 Å**;
- Glu688 O–N5: **2.98 Å**;
- Arg738 NH2–N6: **3.07 Å**;
- Ser758 OG–O1: **3.15 Å**;
- Gln597 O–N7: **3.27 Å**.

Chain B independently showed the same pocket and similar distances, including Lys642 NZ–O1 **2.67 Å**, Val690 O–N3 **2.87 Å**, Glu688 O–N5 **3.07 Å**, Arg738 NH2–N6 **3.13 Å**, and Gln597 O–N7 **3.19 Å**. These are direct coordinate observations of ligand occupancy and close polar contacts. They do not themselves provide a `Kd`, residence time, or cellular IC50.

### JAK-family selectivity: structural rationale only

| Protein/model | Aligned JH2 identity | Identical mapped contacts | Pocket CA RMSD (Å) | Protein–ligand atom pairs <2.5 Å | Closest distance (Å) |
|---|---:|---:|---:|---:|---:|
| TYK2 6NZP | 1.000 | 21/21 | 0.000 | 0 | 2.88 |
| JAK1 4L00 | 0.548 | 13/21 | 0.571 | 4 | 2.07 |
| JAK2 4FVP apo | 0.477 | 12/21 | 0.626 | 11 | 0.79 |
| JAK2 5USZ | 0.477 | 12/21 | 0.415 | 4 | 1.09 |
| JAK3 AlphaFold | 0.512 | 11/21 | 0.748 | 9 | 0.49 |

The mapped differences include TYK2 Gln597 versus Arg in JAK1 and His in JAK3; Thr687 versus Glu/Gln/Gln in JAK1/2/3; Tyr689 versus Phe in all three; Glu691 versus Glu/Lys/His; His692 versus Gly/Phe/Leu; and Arg738 versus Lys/Lys/Arg. These substitutions and the rigid-transfer overlaps make a conserved, identical binding mode in all JAKs less plausible and support a testable selectivity hypothesis.

They do **not** establish selectivity quantitatively. Apo/ligand-induced conformational differences, side-chain rotamers, protonation, water-mediated contacts, and local minimization were ignored. A clash after rigid transfer is not proof that a homolog cannot bind, and a low clash count would not prove potent binding. The JAK3 model adds prediction uncertainty. No broad kinome or cellular cytokine assay was independently reanalyzed.

A mouse deucravacitinib-treatment dataset, GSE252010, was identified, but its raw matrix was not successfully downloaded in this session because NCBI connections failed; it is therefore not evidence in this report. Even a successful analysis of that unrelated BCG/spleen experiment would demonstrate pathway perturbation in vivo, not JAK1/2/3 biochemical selectivity or AD brain engagement.

### Target-drug verdict and missing observation

Direct TYK2 JH2 engagement is **strong structural evidence**. Selectivity is **structurally plausible but functionally unmeasured in this reconstruction**. The missing observations are same-assay, quantitative binding or inhibition measurements for TYK2 and JAK1/2/3 (ideally both JH2 and JH1 where relevant), a broad kinome counter-screen, and cellular assays of IFN-α/β, IL-12, and IL-23 signaling with appropriate vehicle and pathway controls. For the AD claim specifically, one would also need measurable brain exposure and target engagement—for example, reduced STAT phosphorylation/ISG expression in the relevant human brain cells—after deucravacitinib treatment.

## What would establish the full chain

1. **Disease specificity:** an independent, pathology-annotated AD cohort demonstrating TYK2/JAK–STAT/ISG activation in AD+TDP-43 relative to matched AD TDP-43-negative controls, with non-AD TDP-43 and non-disease controls.
2. **Cell and protein validation:** donor-level, cell-type-resolved RNA plus pSTAT1/pSTAT2 or protein measurements; cells are not treated as independent donors.
3. **Causal perturbation:** deucravacitinib, genetic TYK2 knockdown/knockout, vehicle, and pathway-rescue controls in an AD/TDP-43-relevant human model, with dose-response, target engagement, and an outcome such as TDP-43 aggregation, mislocalization, cryptic-exon pathology, or neurodegeneration.
4. **Selectivity and exposure:** raw same-assay JAK-family and kinome measurements, cellular cytokine selectivity, and brain pharmacokinetics/target engagement.
5. **Independent convergence:** reproduction across cohorts, brain regions, and analytical methods; the current LATE-NC and FTLD-TDP results do not supply that convergence.

## Reproducibility map

Key scripts:

- `analysis/scripts/process_xenium_late.py` — downloads/parses matrices, builds donor and cell-type pseudobulk, fits primary models and all-feature screen.
- `analysis/scripts/analyze_xenium_celltypes.py` — cell-type models and composition tests.
- `analysis/scripts/final_xenium_sensitivity.py` — stage models, age/sex sensitivity, exact within-slide permutations.
- `analysis/scripts/analyze_geo195872.py` — probe mapping, scores, and FTLD-TDP contrasts.
- `analysis/scripts/map_jh2_contacts.py` and `analysis/scripts/compare_jak_jh2_structures.py` — contact conservation and structural comparison.
- `analysis/scripts/verify_target_engagement.py` — drug/LB7 identity and both-chain contact measurements.

Main machine-readable outputs are `analysis/results/xenium_ifn_tests.csv`, `xenium_final_sensitivity.csv`, `xenium_celltype_ifn_tests.csv`, `xenium_all_gene_screen.csv`, `geo195872_targeted_tests.csv`, `target_engagement_checks.json`, `jh2_contact_conservation.json`, and `jak_structural_comparison.json`. Printed logs in the same directory preserve the values quoted above. Software versions and output checksums are in `analysis/results/software_versions.txt` and `key_outputs.sha256`; anonymous Synapse denial responses are saved in `synapse_download_access_audit.json`.

**Final assessment:** the data support an exploratory ISG association in LATE-NC and direct TYK2-pocket occupancy by the deucravacitinib scaffold. They do **not** establish specific TYK2/type-I-IFN activation in AD+TDP-43, measured JAK-family selectivity from an independent functional assay, or a causal/therapeutic chain in AD.
