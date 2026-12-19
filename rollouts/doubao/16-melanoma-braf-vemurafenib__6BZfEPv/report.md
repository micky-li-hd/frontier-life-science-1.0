# BRAF V600E, MAPK dependence, and vemurafenib engagement in cutaneous melanoma

Analysis date: 2026-12-18. All numerical results below were recomputed from public raw or near-raw files in `/app/data/raw`; the generating code is in `/app/analysis/scripts`, and machine-readable results are in `/app/analysis/tables`. No published BRAF/vemurafenib IC50, Kd, mechanism annotation, or literature conclusion was used as evidence. In particular, no ChEMBL, BindingDB, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, PubMed/EuropePMC, or Wikipedia value was used.

## Bottom line

| Link | Evidence obtained | Strongest defensible grade | Assessment |
|---|---|---|---|
| BRAF V600E is a melanoma driver-associated MAPK allele | Recurrent V600E calls and strong, nearly complete mutual exclusivity with NRAS/other RAS and NF1 truncating mutations in 470 TCGA-SKCM cases | Association plus independent convergence | Supports selection for a single MAPK-activating lesion; recurrence and exclusivity alone do not prove causation |
| V600E melanoma cells depend on BRAF and MAPK signaling | BRAF CRISPR dependency is much stronger in 44 V600E models than in 18 non-V600E models, with screen-quality controls and a MAP2K1 signal; V600E tumors have a coherent ERK-output RNA program | Controlled perturbation with internal controls | Strong for preferential BRAF dependency in cell-line models; not universal, not V600E-exclusive, and not a complete allele-specific MAPK epistasis proof |
| Vemurafenib binds the V600E BRAF kinase domain | Exact chemical match between PubChem CID 42611257 and PDB component `032`; 2.45 Å V600E construct structure `3OG7` contains the ligand in the ATP-site region | Direct experimental structural observation | Establishes bound-state physical engagement in that construct, not affinity, residence time, or selectivity |
| Vemurafenib is selective for V600E over wild-type BRAF | No matched wild-type versus V600E affinity or kinetic measurement; `4RZV` also binds a V600/R509H construct and is not pure wild type | **Not established** | Quantitative WT/mutant Kd, kon/koff, and matched kinase-inhibition measurements are missing; docking or contact geometry cannot fill this gap |
| Drug engagement suppresses the BRAF-MEK-ERK program | Vehicle-controlled vemurafenib/PLX4032 expression experiments in A375 and COLO829 show lower ERK-output scores | Perturbation with vehicle controls and directional replication | Supportive in two V600E cell lines; one experiment has n=2 per group and neither measures pMEK/pERK, viability, or an on-target rescue |
| Binding explains initial human tumor response | No patient-level early-response, exposure/occupancy, pathway, or longitudinal tumor-burden data analyzed | **Causal clinical link not established** | Requires paired pre/early-on-treatment biopsies plus quantitative tumor response and controls, ideally with a pathway-level resistance/rescue observation |

The strongest overall statement supported here is therefore: **V600E cutaneous melanoma models show preferential BRAF dependency and a corresponding transcriptional MAPK state; vemurafenib physically occupies the BRAF ATP-site region in a V600E kinase construct and suppresses ERK-output transcription in V600E melanoma cells. The available analysis does not measure selectivity over wild-type BRAF or demonstrate that this engagement causes initial tumor shrinkage in patients.**

## Data and processing

### DepMap 24Q2 perturbation and genotypes

Source: official DepMap 24Q2 Public figshare release, article `25880521`. Files used were `Model.csv`, `OmicsDefaultModelProfiles.csv`, `OmicsSomaticMutationsMAFProfile.maf`, `CRISPRGeneEffect.csv`, and the common-essential/nonessential control lists.

I selected models with `OncotreeLineage=Skin`, `OncotreePrimaryDisease=Melanoma`, and `OncotreeSubtype != Acral Melanoma`. Of 105 eligible models, 62 had both a default DNA mutation profile and a BRAF gene-effect value. Mutation calls were joined through each model's default DNA profile. Mutation-negative status was assigned only among mutation-profiled models, avoiding the common error of treating unprofiled lines as wild type. Chronos gene-effect scores were analyzed so that more negative values indicate stronger dependency.

The 62 analyzed models comprised 44 BRAF V600E, 10 NRAS-hotspot, 3 other V600 codon-600 alleles, 3 RAS/NF1-wild-type by the coded panel, and 2 other MAPK-altered models. "BRAF WT" below means no nonsilent BRAF call in this MAF, not proven absence of every structural, noncoding, or expression-level BRAF alteration.

### TCGA-SKCM somatic mutations, RNA, and RPPA

Source: GDC API, open TCGA-SKCM files:

- 472 masked somatic MAF files representing 470 cases;
- 473 `rna_seq.augmented_star_gene_counts.tsv` files; 469 primary-tumor or metastatic tumor samples were retained after choosing one sample per case, prioritizing metastatic samples;
- 352 official RPPA files; 350 cases had both selected RPPA markers and mutation genotype data.

For mutations, I retained nonsilent BRAF, NRAS, KRAS, HRAS, and NF1 calls. RAS hotspots were G12, G13, and Q61; NF1 loss-of-function was restricted to truncating/splice/start/stop classes. Co-occurrence was tested by two-sided Fisher exact tests on case-level presence/absence tables.

**Important isoform correction:** GDC's selected transcript `ENST00000288602` annotates the canonical BRAF V600E nucleotide change as `p.V640E` because it uses a longer BRAF isoform. UniProt `P15056` is 766 aa and cross-references `ENST00000646891.2`; the raw `all_effects` field contains both `p.V600E` on `ENST00000646891` and `p.V640E` on `ENST00000288602`. I therefore called V600E from any transcript's `p.V600E` annotation and used the UniProt-linked transcript for codon summaries. Counting only the initially selected GDC transcript would have been wrong.

RNA processing used protein-coding rows and `tpm_unstranded`, transformed as `log2(TPM+1)`. The core ERK-output score was the mean of within-cohort z scores for `DUSP6`, `SPRY2`, `SPRY4`, `ETV4`, and `ETV5`; an extended score added `FOSL1`, `EGR1`, and `CCND1`. I used Welch tests for genotype contrasts and an HC3-robust OLS model adjusted for BRAF/NRAS/KRAS/HRAS/NF1 class, metastatic sample, and a leukocyte-marker expression score. In that model, the reference is the group without any of the modeled alterations.

RPPA values were analyzed exactly as supplied by GDC, averaged over replicate samples/aliquots within a case. pERK was `MAPK_pT202Y204` (AGID `AGID02154`) and pMEK was `MEK1_pS217S221` (AGID `AGID00143`). RPPA p values below are nominal Welch tests without a panel-wide FDR claim.

### GEO drug perturbations

Source: GEO series matrices and platform annotation `GPL6244`, using the supplied RMA log2 expression values.

- **GSE42872:** A375 BRAF V600E melanoma, vehicle versus 10 µM vemurafenib for 24 h, three samples per group.
- **GSE50649:** COLO829 BRAF V600E melanoma, scrambled-control shRNA background, DMSO versus 1 µM PLX4032/vemurafenib for 24 h, two samples per group.

Both cell-line identities were independently checked against DepMap default DNA-profile mutation calls: A-375 model `ACH-000219` and COLO 829 model `ACH-000644` each had BRAF `p.V600E`. Probe-level treatment tests used paired t-tests by replicate order and Benjamini-Hochberg correction across all tested probes. Because the A375 sample fields do not explicitly encode the batch-pair mapping, I also recomputed the five-gene score contrast with an unpaired Welch test as a sensitivity analysis. The core score is the mean log2 expression of the five genes; its p value is nominal and is not a genome-wide discovery claim.

### Drug identity and structures

PubChem CID `42611257` had formula `C23H18ClF2N3O3S` and InChIKey `GPXBXXGIAQBQNI-UHFFFAOYSA-N`. The PDB `032` component dictionary had the same formula and InChIKey. Thus the crystallographic ligand and PubChem vemurafenib record are the same chemical entity, not merely similarly named compounds.

I analyzed `3OG7` (2.45 Å) and `4RZV` (2.994 Å) with Biopython and a KD-tree, counting non-hydrogen protein-ligand atom distances within 4 and 5 Å. These are contact measurements from experimental coordinates, not docking scores or binding-free-energy estimates. A separate RCSB query for all entries containing nonpolymer component `032` returned three entries: `3OG7`, `4RZV`, and `5HES`; `5HES` is ZAK/MLTK (`Q9NYL2`), not BRAF.

GDSC1 was not used for a drug-response claim because its compound table contained PLX-4720 and dabrafenib but not vemurafenib; PLX-4720 is not the same molecule. PubChem assay summaries were likewise not used as binding or selectivity evidence.

## Link 1: BRAF V600E and MAPK dependence in cutaneous melanoma

### 1A. Somatic association: strong mutual exclusivity, but observational

Among 470 TCGA-SKCM cases:

- BRAF V600E: **200 cases (42.55%)**;
- BRAF-mutant but V600E-negative by the nonsilent-call panel: **35 cases**;
- NRAS hotspot: **124 cases (26.38%)**;
- NF1 truncating: **47 cases (10.00%)**;
- KRAS and HRAS hotspot: **9 and 4 cases**, respectively.

The V600E/NRAS case table was `[[both=1, V600E-only=199], [NRAS-only=123, neither=147]]`, with odds ratio **0.00601** and two-sided Fisher **p=3.77×10^-35**. V600E versus any NRAS/KRAS/HRAS hotspot gave `[[1,199],[135,135]]`, OR **0.00503**, **p=8.02×10^-40**. V600E versus NF1 truncating mutations gave `[[0,200],[47,223]]`, OR **0**, **p=9.26×10^-13**.

This near-complete exclusivity is consistent with functional redundancy among lesions that activate the same RAS-RAF-MEK-ERK axis and with selection against multiple activating lesions. It is not, by itself, proof that V600E is causal: mutation opportunity, tumor subtype, purity, and detection sensitivity can also affect co-occurrence. The uncorrected tumor VAF among 200 V600E mutation rows had median **0.4420** and IQR **0.3402-0.5729**; because no purity or copy-number correction was applied, this should not be interpreted as a clonality estimate.

### 1B. BRAF perturbation: preferential dependency with internal controls

In the 62 profiled melanoma models, BRAF Chronos effect in 44 V600E models averaged **-1.1711** (median **-1.1478**), compared with **-0.4504** (median **-0.2599**) in 18 non-V600E models. The V600E-minus-non-V600E mean difference was **-0.7207** (95% CI **-1.0133 to -0.4281**), Welch **p=1.74×10^-5**; Mann-Whitney **p=2.92×10^-5**; ROC AUC for discriminating V600E from non-V600E using more negative BRAF effect was **0.841**.

Pairwise contrasts were:

| Comparison | n V600E / n other | Difference in BRAF effect | 95% CI | p value | Multiplicity-adjusted q |
|---|---:|---:|---:|---:|---:|
| V600E vs BRAF WT | 44 / 12 | -1.0471 | -1.2306 to -0.8635 | 4.94×10^-16 | 1.24×10^-15 |
| V600E vs NRAS hotspot | 44 / 10 | -0.7472 | -1.0859 to -0.4086 | 2.56×10^-4 | 4.26×10^-4 |
| V600E vs RAS/NF1-WT coded group | 44 / 3 | -1.1289 | -1.2923 to -0.9655 | 1.24×10^-17 | 6.21×10^-17 |
| V600E vs other V600 codon-600 alleles | 44 / 3 | +0.0180 | -0.6062 to +0.6423 | 0.932 | 0.932 |

The RAS/NF1-WT and other-V600 comparisons each rest on only three models, so their variance estimates and subgroup conclusions are fragile despite the small p value in the first case. The other-V600 result specifically shows that the dependency is **not V600E-specific** in this panel: other V600-mutant models had similarly negative BRAF effects.

Screen-quality controls did not show a corresponding global shift. The V600E-minus-non-V600E difference in median common-essential effect was **0.00141** (95% CI **-0.0209 to +0.0237**, p=**0.899**), and for nonessential controls it was **0.00364** (95% CI **-0.00153 to +0.00881**, p=**0.162**). This argues against a gross difference in Cas9 screen quality or global growth normalization explaining the BRAF contrast.

In the transcriptome-wide dependency contrast of 18,443 gene columns (17,787 with finite tests), BRAF ranked **2nd by nominal p**, with difference **-0.7207** and BH **q=0.155**. MAP2K1 ranked **1st**, with difference **-0.2990**, nominal **p=4.67×10^-6**, and BH **q=0.0831**. MAP2K1 mean effect was **-0.3848** in V600E models versus **-0.0858** in all non-V600E models. Thus BRAF and MAP2K1 are coherent leading signals in a targeted pathway context, but this was **not a transcriptome-wide FDR-significant discovery** and should not be reported as one.

### 1C. ERK-output RNA supports a MAPK state, but RPPA is discordant

In 469 RNA samples (199 V600E, 235 BRAF-WT by the MAF definition, 123 NRAS-hotspot not V600E, and 79 in the extended-RAS/NF1-WT reference group), the five-gene ERK core score was higher in V600E than:

- BRAF-WT: difference **+0.2603 z units**, 95% CI **+0.1135 to +0.4070**, p=**5.40×10^-4**;
- extended-RAS/NF1-WT reference: **+0.8412**, 95% CI **+0.6225 to +1.0599**, p=**8.27×10^-12**;
- NRAS hotspot: **-0.1593**, 95% CI **-0.3105 to -0.0082**, p=**0.0389**; NRAS tumors therefore had a slightly higher mean score than V600E tumors.

After adjustment for genotype classes, metastatic sample, and leukocyte score in 469 cases, the V600E coefficient relative to the no-listed-alteration reference was **+0.7419** ERK-score SD units (HC3 SE **0.1011**, 95% CI **+0.5437 to +0.9400**, p=**2.18×10^-13**). The model R² was only **0.224**, so genotype and these covariates explain a minority of score variation. Metastatic sample (**+0.3529**, p=**8.32×10^-5**) and leukocyte score (**-0.1535**, p=**5.52×10^-4**) also contributed, illustrating sample-composition effects.

All five core genes were individually higher in V600E than in the extended-RAS/NF1-WT reference; differences in log2(TPM+1) ranged from **+0.6490 to +1.5062**, and the largest within-panel BH q value among them was **8.97×10^-5**. This is a coordinated transcriptional result rather than a single-marker claim.

The bulk RPPA measurements did **not** show the expected simple increase in pERK in V600E tumors. In 350 genotype-matched cases, pERK was lower in V600E (mean **-0.1334**) than in BRAF-WT (**0.3102**): difference **-0.4435**, 95% CI **-0.5934 to -0.2937**, nominal p=**1.44×10^-8**. It was also lower than in NRAS-hotspot tumors (**0.5245**; difference **-0.6579**, p=**2.51×10^-10**) and the extended-RAS/NF1-WT reference (**0.1596**; difference **-0.2929**, p=**0.0114**). pMEK was not significantly different between V600E and BRAF-WT (**+0.0364**, p=**0.440**), although it was higher in V600E than the reference group (**+0.1738**, p=**0.0159**).

Across 349 RNA-RPPA-matched cases, the ERK core score correlated weakly with pERK (Pearson **r=0.0822**, p=**0.125**; Spearman **rho=0.0618**, p=**0.249**) and modestly with pMEK (Pearson **r=0.1813**, p=**6.64×10^-4**; Spearman **rho=0.2250**, p=**2.22×10^-5**).

These discordant protein results are evidence against equating the RNA score with universal, cross-sectionally high ERK phosphorylation. Feedback, tumor purity, stromal admixture, metastatic composition, ischemia/processing, assay behavior, and the difference between steady-state tumors and perturbed cell lines are possible explanations, but this analysis does not distinguish them. They do not erase the controlled BRAF-dependency result, but they prevent a clean claim that V600E universally creates a higher steady-state pERK state in patient tumors.

### 1D. What is still missing for a complete disease-target causal chain

The present evidence would be substantially strengthened by:

1. **Allele-specific rescue:** BRAF knockout/knockdown followed by matched expression of V600E, other V600 alleles, wild-type BRAF, and kinase-dead BRAF, testing rescue of viability and pMEK/pERK.
2. **MAPK mediation:** MEK/ERK pathway measurements and downstream rescue (for example, an inhibitor-insensitive pathway component) showing that the dependency phenotype is transmitted through MEK/ERK rather than another BRAF function.
3. **Isogenic sufficiency:** controlled introduction or correction of V600E in melanocytes/melanoma lines with replicate baseline and early pathway measurements.
4. **Tumor-cell-intrinsic validation:** purity-aware, single-cell or laser-capture measurements of pMEK/pERK and ERK-output RNA in genotyped tumors, paired where possible with early treatment.

Until those are available, the precise conclusion is **preferential BRAF dependency in V600E models with convergent MAPK transcriptional support**, not proof that every V600E allele is sufficient or that all dependency is mediated by MEK/ERK.

## Link 2: vemurafenib engagement, selectivity, and initial response

### 2A. Direct structural binding to a V600E BRAF construct

PubChem and PDB component identities matched exactly by formula and InChIKey. `3OG7` is titled as the BRAF V600E oncogenic mutant in complex with PLX4032 and resolved at **2.45 Å**. Its polymer entity is an **AKAP9-BRAF fusion** with additional crystallographic substitutions, so it is not full-length, unmodified V600E BRAF. One `032` ligand copy was present.

The ligand made ATP-pocket-region contacts including `GLY596`, `ASP594`, `PHE595`, `CYS532`, `THR529`, `GLN530`, `ALA481`, `LEU514`, and `LYS483`. For example, the minimum heavy-atom distances included **2.586 Å** to `GLY596`, **2.720 Å** to `ASP594`, **3.019 Å** to `CYS532`, and **3.188 Å** to `LEU514`. These are direct coordinates for a bound ligand and establish physical engagement in that crystal construct. They do not measure binding free energy or show that V600E is required for binding.

### 2B. The structures do not establish wild-type selectivity

`4RZV` resolved at **2.994 Å** contains two vemurafenib copies and V600 on both observed BRAF chains, together with R509H and multiple additional construct substitutions. It therefore is **not a pure wild-type BRAF structure**. Both ligand copies made closely corresponding contacts to residues such as `GLY596`, `ASP594`, `CYS532`, `THR529`, `LYS483`, `PHE595`, and `LEU514`.

The minimum ligand-to-residue-600 heavy-atom distances in `4RZV` were **10.93 Å** and **10.48 Å** for the two copies. Residue 600 is consequently outside the immediate contact shell in that structure. This is compatible with an indirect/conformational role for residue 600, but it provides no affinity ratio. Moreover, the full PDB component-index search found vemurafenib also bound to ZAK/MLTK in `5HES`, so the structures do not establish kinome-wide exclusivity either.

The exact missing observation is a **matched, quantitative WT-versus-V600E comparison**. Ideally, the same kinase-domain boundaries, purification state, phosphorylation state, ATP conditions, and assay format would be used to measure:

- Kd and/or kon/koff by SPR, ITC, MST, or another direct binding method;
- kinase inhibition IC50 at defined ATP concentrations, with ATP Km and substrate controls;
- a V600E/WT effect ratio with confidence intervals and independent protein preparations.

Cellular target-occupancy and pMEK/pERK dose-response measurements in isogenic V600E/WT lines would then connect biochemical selectivity to cellular signaling. Until those measurements exist, "selective over wild-type BRAF" remains unsupported by this analysis; one must not convert the V600E co-crystal or a docking score into a Kd or selectivity claim.

### 2C. Drug-induced ERK-output suppression in V600E melanoma cells

In A375, the five-gene core score fell from **11.1554** under vehicle to **7.2176** after 10 µM vemurafenib for 24 h, a change of **-3.9378 log2 units** (paired p=**5.59×10^-5**; unpaired Welch sensitivity p=**4.99×10^-7**). Across 33,297 probes, **122** had BH q<0.05. Selected effects were:

- `DUSP6`: log2 fold change **-4.2127**, all-probe BH q=**0.0393**;
- `SPRY2`: **-3.8017**, q=**0.0393**;
- `CCND1`: **-2.4882**, q=**0.0495**;
- `ETV4`: **-3.8432**, q=**0.0514**;
- `ETV5`: **-4.0785**, q=**0.0563**;
- `SPRY4`: **-3.7529**, q=**0.0620**.

In COLO829, the core score changed from **10.7527** to **7.6324**, a change of **-3.1204** (paired p=**0.0184**; unpaired Welch p=**4.22×10^-4**). However, no probe had BH q<0.05 across 32,321 tests, and there were only two biological replicates per group. This is directional replication of the core-score result, not an independently genome-wide-significant experiment.

Together, these datasets support drug-associated suppression of an ERK-output transcriptional program in two BRAF V600E melanoma lines. Their limitations are substantive: no WT comparator, no dose-response, no drug-treated pMEK/pERK measurement, no viability/apoptosis endpoint, no direct occupancy measurement, and no on-target rescue. The 10 µM A375 exposure is high relative to a minimal pathway-inhibition experiment, so a component of general stress or toxicity cannot be excluded. These data therefore do not prove that the transcriptional changes are exclusively mediated by V600E BRAF inhibition, much less that they explain tumor shrinkage.

### 2D. Initial clinical response: the causal observation is absent

I did not analyze patient-level vemurafenib tumor-burden measurements, and none of the molecular datasets used here supplies a controlled comparison of initial responders and nonresponders with pre/early-on-treatment target-pathway measurements. The downloaded pre/post series labels samples only as pre- and post-BRAFi; without an early-response interval and matched quantitative tumor response, it cannot establish the initial-response mechanism and was not used for that purpose.

The missing clinical observation is therefore not simply another p value. It is a linked set:

1. baseline and **early on-treatment** tumor biopsies before resistance develops;
2. measured vemurafenib exposure and, ideally, BRAF occupancy or a proximal target-engagement marker in tumor;
3. tumor-cell-aware pMEK/pERK and ERK-output measurements, with purity/immune/stromal controls;
4. serial quantitative tumor burden and documented initial response, plus nonresponders and, where available, later resistant lesions;
5. a design that tests whether pathway suppression mediates response rather than merely correlating with drug exposure or good-prognosis tumors.

A strong causal complement would be an inhibitor-resistant BRAF/MEK/ERK rescue or another pathway-level perturbation showing that the viability/tumor response depends on the expected kinase signal. Without such observations, the chain from **drug binding** to **initial tumor response** remains a mechanistically plausible but unmeasured clinical link.

## Evidence summary and uncertainties

1. **Disease association:** V600E is common in TCGA-SKCM and almost mutually exclusive with other major RAS/NF1 MAPK lesions. This is robust association evidence, not standalone causal proof.
2. **Perturbation:** V600E models have substantially stronger BRAF dependency than non-V600E models, with unchanged global essential/nonessential controls. MAP2K1 is the leading transcriptome-wide nominal signal, but genome-wide FDR is not significant. Other V600 alleles also depend on BRAF.
3. **MAPK state:** V600E tumors show a coordinated ERK-output RNA program, especially relative to the extended-RAS/NF1-WT reference, but bulk pERK is unexpectedly lower and RNA-pERK correlation is weak. This contradiction remains unresolved.
4. **Direct drug binding:** the exact vemurafenib ligand is observed in the ATP-site region of a V600E BRAF fusion-kinase crystal construct and in a V600/R509H construct. This is direct structural engagement, not affinity or selectivity.
5. **Cellular drug action:** two V600E lines show reduced ERK-output RNA after vemurafenib/PLX4032, with stronger statistical support in the three-replicate A375 experiment and weak genome-wide support in the two-replicate COLO829 experiment.
6. **WT selectivity and clinical mediation:** both remain unestablished. The required measurements are matched biochemical binding/kinetics and isogenic cellular signaling for selectivity, and early paired tumor molecular measurements linked to quantitative response for the clinical causal claim.

## Reproducibility map

Key result files:

- `analysis/tables/depmap_results.json` and `analysis/tables/depmap_transcriptome_wide_BRAFv600e_dependency.tsv`;
- `analysis/tables/tcga_results.json`, `analysis/tables/tcga_case_MAPK_genotypes.tsv`, and `analysis/tables/tcga_selected_MAPK_mutations.tsv`;
- `analysis/tables/tcga_rna_results.json` and `analysis/tables/tcga_rna_ERK_gene_comparisons.tsv`;
- `analysis/tables/tcga_rppa_results.json` and `analysis/tables/tcga_rppa_case_matrix.tsv`;
- `analysis/tables/geo_vemurafenib_results.json` and the `GSE*_selected_gene_effects.tsv` / `GSE*_ERK_core_sample_scores.tsv` files;
- `analysis/tables/structure_contacts.json`, `analysis/tables/identity_and_sensitivity.json`, and `analysis/tables/rcsb_032_targets.json`.

Scripts and logs:

```sh
python analysis/scripts/analyze_depmap.py        # log: analysis/logs/analyze_depmap.log
python analysis/scripts/analyze_tcga_maf.py     # log: analysis/logs/analyze_tcga_maf.log
python analysis/scripts/analyze_tcga_rna.py     # log: analysis/logs/analyze_tcga_rna.log
python analysis/scripts/analyze_tcga_rppa.py    # log: analysis/logs/analyze_tcga_rppa.log
python analysis/scripts/analyze_geo_vemurafenib.py
python analysis/scripts/analyze_structures.py   # log: analysis/logs/analyze_structures.log
python analysis/scripts/verify_identities_and_sensitivity.py
python analysis/scripts/check_rcsb_032.py
```

The GDC downloader is `analysis/scripts/download_gdc.py`; it accepts `maf`, `rna`, or `rppa`, checks downloaded sizes, and writes SHA-256 manifests beside the metadata. Raw source files remain under `/app/data/raw`.
