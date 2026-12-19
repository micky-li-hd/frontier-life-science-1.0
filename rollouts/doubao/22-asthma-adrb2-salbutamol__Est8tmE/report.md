# ADRB2 in asthma-related bronchospasm and salbutamol engagement

## Executive conclusion

The full requested chain is **only partly supported**. Human airway smooth-muscle (ASM) datasets show low but detectable **ADRB2 transcript**, a paired albuterol perturbation produced a modest and analysis-sensitive transcriptional response, and deposited structures directly show salbutamol in the ligand pockets of both ADRB2 and ADRB1. A separate pediatric asthma dataset shows a reproducible within-person rise in FEV1 after salbutamol administration.

Those observations do **not** establish that ADRB2 is the dominant or trigger-independent brake on bronchoconstriction. They also do **not** establish ADRB2-over-ADRB1 functional selectivity, signaling bias, potency at a clinically relevant free exposure, or ADRB2-specific mediation of the FEV1 change. No receptor blockade, receptor knockout/knockdown, concentration-response assay, direct cAMP measurement, ASM force measurement, exposure measurement, or placebo control was available in the analyzed data.

| Link | Strongest evidence reached | Defensible verdict |
|---|---|---|
| ADRB2 in ASM | Transcript detection and asthma/control association; controlled drug perturbation with donor pairing and a strong dexamethasone response control | **Association/detection plus modest perturbation evidence.** Not causal proof of relaxation or dominance. |
| Salbutamol–ADRB2 | Direct coordinate-level ligand contacts in a human ADRB2–Gs structure | **Direct structural observation of engagement.** Not affinity, agonism, efficacy, or selectivity. |
| Salbutamol–ADRB1 | Direct ligand contacts in two engineered turkey ADRB1 structures | **Direct structural observation of engagement.** This rules out an assertion of ADRB2-only physical binding in these structures. |
| Salbutamol–bronchodilation | Recomputed paired pre/post FEV1 in 34 subjects, with repeat visits handled by subject averaging | **Uncontrolled before-and-after physiological association following administration.** Compatible with bronchodilation; not target-specific causal proof or proof in acute emergency bronchospasm. |
| Full chain | Partial convergence of expression, structure, and spirometry | **Independent triangulation of plausibility, not an independently demonstrated causal chain.** |

The negative or limiting findings do not refute ADRB2 biology. Low transcript abundance is not a measurement of receptor protein, and a small number of receptors can be functionally important. They do mean that expression abundance cannot be promoted into evidence of physiological dominance.

---

## Data and processing

Only raw/near-raw matrices, study-design metadata, coordinate files, a chemical-component record, and subject-level lung-function data were analyzed. Expression Atlas differential-expression and pathway results were not used. No drug label, review, pathway map, Open Targets record, ChEMBL/BindingDB mechanism or affinity query, or curated disease-target association was used as evidence.

### 1. Primary human ASM RNA-seq: E-GEOD-52778 (GSE52778)

**Input and design**

- Downloaded the Expression Atlas raw gene-count matrix and condensed sample design; exact URLs, byte counts, and SHA-256 hashes are in `analysis/data/source_manifest.json`.
- The design contains **16 runs from four donors**, with untreated, albuterol, dexamethasone, and albuterol+dexamethasone conditions for each donor.
- Study protocol metadata in `analysis/data/E-GEOD-52778.idf.txt` specify **1 µM albuterol for 18 h**. This is an in-vitro treatment concentration, not a measured clinical exposure.
- Atlas processing metadata describe iRAP 1.0.1, Ensembl release 95, HISAT2 2.1.0, and featureCounts 1.6.2. Those are the upstream read-mapping/counting steps; all statistical comparisons here were recomputed from the supplied raw counts rather than copied from Atlas results.

**Analysis**

- Receptors were checked by explicit Ensembl identifiers: ADRB2 `ENSG00000169252`, ADRB1 `ENSG00000043591`, and ADRB3 `ENSG00000188778`.
- DESeq2/PyDESeq2 used the design `~ donor + treatment`, with untreated as the reference for the albuterol and dexamethasone contrasts and dexamethasone as the reference for albuterol+dexamethasone versus dexamethasone.
- Genes were counted as significant at BH-adjusted `padj < 0.05`; a secondary effect filter of `|log2 fold change| >= 0.5` was reported separately.
- As a sensitivity analysis, log-CPM values were compared within donor using paired t tests for genes with mean count at least 5, followed by BH correction across **15,181** considered genes.
- Sample identity was checked by Spearman correlation of expression profiles and nearest-neighbor matching.

Script: `analysis/scripts/analyze_gse52778.py`  
Main output: `analysis/results/gse52778_analysis_summary.json`  
Per-gene tables: `analysis/results/gse52778_deseq2_*.csv` and `analysis/results/gse52778_paired_logcpm_*.csv`

### 2. Independent primary bronchial ASM microarray: E-MTAB-7346

**Input and design**

- The downloaded matrix is Expression Atlas RMA-normalized expression, not raw CEL data. It contains **21,058 rows** and **11 samples** annotated as bronchial smooth-muscle cells: **six asthma** and **five normal** donors.
- Probe-to-gene mapping and sample disease labels were taken from the expression matrix and condensed SDRF. No Atlas differential-expression output was used.

**Analysis**

- ADRB1 probe `208214_at`, ADRB2 probe `206170_at`, and ADRB3 probe `217303_s_at` were each present once.
- Group differences were tested with two-sided Welch t tests on log2-RMA values, with 95% Welch confidence intervals. BH correction was applied across the three prespecified adrenergic receptors.
- Percentile rank means the percentage of all matrix-row means below the indicated probe mean; it is a relative rank within this microarray matrix, not an absolute RNA concentration.
- Contractile and lineage-associated probes were summarized as tissue-state checks.

Script: `analysis/scripts/analyze_asm_microarray.py`  
Outputs: `analysis/results/asm_microarray_summary.json` and `analysis/results/asm_microarray_receptor_and_marker_expression.csv`  
Figure: `analysis/figures/asm_receptor_expression.png`

### 3. Salbutamol structures and chemical identity

**Input and processing**

- Deposited mmCIF coordinates for `2Y04`, `6H7M`, `7DHI`, and `7DHR` were parsed directly with Biopython/NumPy. No docking, scoring, homology model, or binding database was used.
- The salbutamol chemical component in the relevant structures is `68H`. RCSB chemical-component record `analysis/data/rcsb_chemcomp_68H.json` gives the name **SALBUTAMOL**, formula **C13 H21 N O3**, formula weight **239.311**, and **17 heavy atoms**.
- For model 1, hydrogen/deuterium and other non-heavy atoms were excluded. Protein heavy atoms within **4.0 Å** of any ligand heavy atom were tabulated by residue. The shortest ligand-to-residue distance and the distance from ligand atom `N1` to the nearest aspartate carboxylate oxygen were calculated directly from coordinates.
- `7DHR` contains isoprenaline rather than salbutamol and was archived as a structural comparison; no efficacy ranking was inferred from it.

Scripts: `analysis/scripts/analyze_structures.py` and `analysis/scripts/analyze_structure_provenance.py`  
Outputs: `analysis/results/salbutamol_structure_summary.json`, `analysis/results/salbutamol_structure_contacts.csv`, and `analysis/results/structure_provenance.json`

### 4. Human pre/post FEV1 spreadsheet

**Input and validation**

- Mendeley Data dataset `10.17632/rtv6mpf3kb`, version 4, file `DataS1.xlsx`, was downloaded from the repository API. Its SHA-256 is `17a261968547d5c5b760c3185f2776e49ca44c9275f02880c9ed140f1a41a84f`.
- Repository metadata in `analysis/data/mendeley_rtv6mpf3kb.json` describe a study of asthmatic children and salbutamol responsiveness; the workbook contains subject/visit characteristics and pre/post lung-function measurements.
- There are **38 visit rows from 34 unique subjects**, with all 38 containing valid paired pre/post FEV1 values. Four rows are extra repeat visits; repeated subject identifiers were collapsed to one mean value per subject for the primary analysis.
- Recomputed `post - pre` FEV1 exactly matched the supplied ΔL field: maximum absolute discrepancy **0 L**. Recomputed percent change differed from the supplied rounded percentage field by at most **0.871 percentage points**. The supplied 10% response label agreed with recomputed baseline-percent classification for **38/38 visits**.

**Analysis**

- The primary unit was one mean pre/post/delta value per subject (`n = 34`). Paired t and two-sided Wilcoxon tests were used; the mean-delta 95% CI used the t distribution. Percent change was `100 * (post - pre) / pre`.
- A visit-level intercept model with subject-clustered standard errors was a sensitivity analysis for repeat visits.
- Baseline percent-predicted FEV1 associations with response were exploratory Spearman correlations. A post-hoc split at 80% predicted was compared with a two-sided Mann–Whitney test. These analyses were not adjusted for multiple exploratory comparisons and are vulnerable to regression to the mean.

Script: `analysis/scripts/analyze_salbutamol_fev1.py`  
Outputs: `analysis/results/salbutamol_fev1_summary.json`, `analysis/results/salbutamol_fev1_subject_means.csv`, and `analysis/results/salbutamol_fev1_subjects_analyzed.csv`  
Figure: `analysis/figures/salbutamol_fev1.png`

---

## Link 1: ADRB2 signaling in ASM as the dominant bronchoconstriction brake

### Evidence for presence and perturbation

**ADRB2 transcript is detectable in ASM, but is not abundant relative to contractile markers.** In E-MTAB-7346, mean log2-RMA values across all 11 samples were:

- ADRB2: **3.764**, 42.7th percentile of matrix-row means.
- ADRB1: **3.331**, 28.8th percentile.
- ADRB3: **4.344**, 53.8th percentile.
- Contractile/lineage markers: ACTA2 **10.057**, TAGLN **11.214**, CNN1 **6.662**, and MYH11 **4.912**.
- PTPRC was **3.109** and EPCAM **2.783**, providing context for low leukocyte/epithelial signal in these samples.

These are probe intensities on a normalized microarray scale, not molar abundances. Nevertheless, they do not support a claim that ADRB2 is the most highly expressed adrenergic receptor transcript in these ASM samples: ADRB3 had a higher mean probe value.

In E-GEOD-52778, ADRB2 was detected at low counts in every sample. Across the DESeq2 model its baseMean was **5.846**. ADRB1 and ADRB3 had **zero counts in all 16 samples**. The cross-dataset difference for ADRB1/ADRB3 may reflect platform, annotation, cell state, or detection sensitivity; zero RNA-seq counts and low microarray signals cannot establish receptor-protein absence.

**Albuterol produced a weak and model-sensitive transcriptomic response.** For albuterol versus untreated:

- **8 genes** had `padj < 0.05`; **6** also had `|log2FC| >= 0.5` (four up and two down among those six).
- ADRB2 itself had log2FC **−1.129**, nominal p **0.0392**, and BH `padj = 0.994`; it is therefore not an FDR-supported response gene.
- In the donor-paired log-CPM sensitivity analysis, **0 genes** were significant at BH `q < 0.05`.
- For albuterol+dexamethasone versus dexamethasone, DESeq2 found **3 genes** at `padj < 0.05` and the effect threshold; ADRB2 log2FC was **+0.638**, p **0.324**, `padj = 0.997`.

The assay itself showed a much stronger response to the glucocorticoid positive-control perturbation. Dexamethasone versus untreated yielded **2,777 genes** at `padj < 0.05`, of which **1,954** also met the effect threshold; the paired log-CPM analysis yielded **817** BH-significant genes. All **16/16** samples had their nearest Spearman-expression neighbor from the same donor. Thus donor structure was recognizable and the RNA-seq assay could detect a strong treatment response, while the 18-hour albuterol transcriptional signature was much less robust.

This is **perturbation evidence with donor and assay-response controls**, but it is not a pathway-specific measurement. It does not show cAMP generation, PKA activation, reduced myosin phosphorylation, reduced force, or relaxation. An 18-hour steady-state RNA measurement can also miss rapid receptor signaling and does not directly test bronchoconstriction.

### Disease association

In E-MTAB-7346, the asthma-minus-normal ADRB2 difference was **−0.0808 log2 units**, with 95% CI **−0.293 to +0.132**, Welch p **0.408**, and BH q across the three receptors **0.408**. ADRB1 and ADRB3 likewise had q values of **0.408** and **0.225**, respectively. With only six asthma and five control samples and no power calculation, this is **no detected difference**, not evidence of equivalence or of no disease effect.

No genetic causal estimate, disease-progression analysis, or human ADRB2 loss-of-function analysis was performed. The expression contrast therefore remains an **association/detection** result.

### Judgment on “dominant” and “whatever triggered the spasm”

The analyzed data do not test dominance. Dominance would require a quantitative comparison of ADRB2-mediated relaxation with other bronchodilator/brake pathways, ideally across several contractile stimuli. Trigger independence would require testing distinct spasmogenic mechanisms and showing that ADRB2 activation suppresses each, with target-dependence demonstrated. Neither experiment is present.

Accordingly:

- **Supported:** ADRB2 transcript is present in human ASM; salbutamol has a detectable but modest effect on the ASM transcriptional state under one condition.
- **Not supported:** high or disease-altered ADRB2 abundance, ADRB2 protein dominance, ADRB2 as the principal functional brake, or efficacy independent of the bronchoconstrictor trigger.
- **Not refuted:** a large physiological effect from low receptor abundance through G-protein signaling and receptor reserve.

### Observations needed to close this link

1. **Target engagement and signaling:** in primary human ASM cells from multiple donors and asthma/control groups, measure ADRB2 protein and salbutamol concentration-response curves for cAMP, PKA substrate phosphorylation, and downstream contractile signaling; include vehicle and a selective ADRB2 antagonist.
2. **Functional relaxation:** measure isometric force or airway narrowing in human bronchial preparations after standardized precontraction with several mechanistically distinct stimuli, for example a muscarinic agonist, histamine, a leukotriene pathway stimulus, and depolarization. Generate salbutamol concentration-response curves for both potency and maximum relaxation.
3. **Causal attribution:** show that selective ADRB2 blockade shifts or abolishes the response and that ADRB2 knockdown/conditional deletion and rescue produce concordant results. Include ADRB1 blockade or ADRB1-specific controls to quantify any ADRB1 contribution.
4. **Dominance:** compare maximum effect and potency against other candidate relaxant/brake pathways in the same preparations, rather than inferring dominance from receptor mRNA.
5. **Trigger independence:** test the same target-dependent mechanism across triggers and in preparations from asthmatic and non-asthmatic donors. Confidence intervals and donor-level replication should be reported for each trigger.

---

## Link 2: salbutamol activation and functional selectivity at relevant exposure

### Direct structural engagement of ADRB2 and ADRB1

The chemical-component check confirms that the modeled ligand is salbutamol. Direct coordinate measurements gave the following representative contacts:

| Structure | Receptor construct | Resolution/method | Shortest modeled Asp contact across ligand instances | Ligand N1–Asp carboxylate oxygen |
|---|---|---:|---|---|
| `2Y04` | Turkey ADRB1, stabilized/mutated construct | **3.05 Å**, X-ray | ASP121: **2.91 Å** and **2.58 Å** in two copies | **3.028 Å** and **2.578 Å** |
| `6H7M` | Turkey ADRB1, engineered receptor plus Nb6B9 | **2.76 Å**, X-ray | ASP121: **2.64 Å** in both copies | **3.060 Å** and **3.072 Å** |
| `7DHI` | Human ADRB2, engineered receptor–Gs complex | **3.26 Å**, cryo-EM | ASP113: **2.86 Å** | **2.860 Å** to OD1 |

In `7DHI`, additional ADRB2 contacts within 4 Å included SER203 at **2.31 Å**, SER207 at **2.80 Å**, and ASN312 at **3.17 Å**. The same complex contains Gs protein. These measurements establish that the deposited models place salbutamol in the orthosteric ligand-binding region of both receptor subtypes, with the expected close amine–aspartate geometry and, for ADRB2, a Gs-containing receptor assembly.

This is stronger than docking for the narrow claim of **physical engagement in those experimentally determined structures**. It is nevertheless not a binding-affinity measurement, a solution occupancy assay, or a functional activation assay. In particular:

- The ADRB1 structures are turkey receptors with engineered/stabilizing modifications, not wild-type human ADRB1.
- The human ADRB2 construct in `7DHI` also contains engineered mutations.
- Different constructs, ligands, resolutions, and conformational states prevent quantitative affinity or efficacy comparisons across structures.
- The presence of Gs in a structure does not measure the rate or extent of Gs activation by salbutamol.
- Seeing salbutamol in both ADRB2 and ADRB1 pockets directly contradicts an absolute “ADRB2-only binding” claim, but it does **not** rule out functional ADRB2 selectivity: binding and potency/efficacy are different quantities.

### No functional selectivity or exposure comparison was measured

No analyzed dataset contains ADRB1 and ADRB2 concentration-response curves. Therefore there are no measured EC50, Emax, partial-agonism, Gs activation, β-arrestin recruitment, or bias factors to report. “Functional selectivity over ADRB1” could mean either subtype selectivity (ADRB2 versus ADRB1 potency/efficacy) or downstream signaling bias; neither was tested.

There is also no plasma, tissue, or free effect-site concentration in the clinical spreadsheet. The **1 µM, 18 h** ASM-cell treatment is an experimental condition and cannot be used as a clinical exposure benchmark. Consequently, the claim that salbutamol is ADRB2-selective **at relevant human exposures** remains unquantified.

The required observation is a matched functional panel:

- wild-type human ADRB1 and ADRB2 expressed in comparable cellular backgrounds, plus relevant native ASM cells;
- full concentration-response curves for proximal Gs/cAMP and at least one independent pathway such as β-arrestin recruitment or receptor internalization;
- vehicle, full-agonist, antagonist, and receptor-specific controls;
- potency and efficacy estimates with confidence intervals under identical assay conditions;
- measured unbound plasma/effect-site concentrations across the relevant dose range, with an explicit exposure–response margin.

Only then can “functional selectivity at relevant exposure” be accepted or rejected.

### Bronchodilation-associated FEV1 change

In the primary subject-level analysis, mean pre-FEV1 was **2.1456 L** and mean post-FEV1 was **2.3573 L**. The mean within-subject change was **0.21162 L** (SD **0.14605 L**), with 95% CI **0.16066–0.26258 L**. The paired t statistic was **8.4485**, p **9.22 × 10⁻¹⁰**; the Wilcoxon p value was **8.15 × 10⁻¹⁰**. Mean percent change from baseline was **12.70%**, median **9.44%**, and the percent-change one-sample t p value was **1.57 × 10⁻⁷**.

Of **34** subjects, **33** had an increase and **1** a decrease. **16/34** had a subject-mean increase of at least 10%, and **13/34** at least 12%. A visit-level model with **34 subject clusters** gave a similar mean ΔFEV1 of **0.22289 L** (95% CI **0.16934–0.27645 L**), so the direction is not an artifact of treating repeat visits as independent in the primary analysis.

Exploratory baseline analyses found:

- Baseline percent-predicted FEV1 versus percent FEV1 change: Spearman **ρ = −0.527**, p **0.00138**.
- Baseline percent-predicted FEV1 versus absolute ΔFEV1: Spearman **ρ = −0.480**, p **0.00404**.
- In the **10** subjects below 80% predicted, mean ΔFEV1 was **0.3455 L**, mean percent change **23.62%**, and median percent change **23.61%**; paired t p was **1.60 × 10⁻⁵**.
- In the **24** subjects at or above 80% predicted, mean ΔFEV1 was **0.15583 L**, mean percent change **8.15%**, and median **6.38%**; paired t p was **7.12 × 10⁻⁷**.
- The exploratory between-group Mann–Whitney comparison of percent change had p **0.000823**.

Thus improved FEV1 was common but heterogeneous and larger on average in subjects with lower baseline percent-predicted values. Because baseline and change share measurement error and because this was a post-hoc stratification, the correlation should not be interpreted as a validated predictive biomarker or as proof that severe obstruction causes a larger response.

Most importantly, the analyzed spreadsheet has no placebo/sham condition, randomization field, ADRB2 antagonist or genotype interaction, dose, post-dose interval, or exposure measurement. It therefore supports a **temporal within-person association between salbutamol administration and improved airflow**, with strong internal numerical consistency, but cannot separate drug effect from regression to the mean, repeated spirometry, effort, natural variation, or concurrent treatment. FEV1 is also not a direct measurement of ASM force. Finally, these fields do not identify an acute emergency bronchospasm episode or its trigger, so the dataset does not establish efficacy across triggers in that setting.

To connect bronchodilation specifically to ADRB2 activity, the needed human physiological evidence is a placebo-controlled, standardized pre/post-bronchodilator study with documented dose and timing, exposure measurement, and either ADRB2-selective blockade or another validated target-engagement/genetic perturbation. For the acute claim, enrollment should occur during documented acute bronchospasm, with trigger/severity stratification, timed spirometry or airway mechanics, and comparator/placebo controls where safe and ethically permissible.

---

## Overall assessment

The evidence forms a coherent but incomplete chain:

1. Human ASM contains ADRB2 transcript, although abundance and asthma/control differences do not establish dominance.
2. Salbutamol exposure alters a small number of ASM transcripts under one prolonged in-vitro condition, without a direct cAMP/force readout.
3. Experimentally determined structures show salbutamol engaging ADRB2 and ADRB1, but provide no functional subtype selectivity or exposure margin.
4. Salbutamol administration is followed by improved FEV1 in an asthmatic pediatric cohort, but ADRB2-specific mediation and acute trigger-independent efficacy remain untested.

Accordingly, the strongest honest summary is **“partial direct engagement plus uncontrolled physiological and transcriptomic support; causal dominance and clinically exposure-relevant ADRB2 selectivity not established.”** It would be an overclaim to describe docking or structures as agonism, mRNA abundance as receptor dominance, or the pre/post FEV1 association as ADRB2-specific causal proof.

---

## Reproducibility and traceability

- Archived inputs and SHA-256 hashes: `analysis/data/source_manifest.json`.
- Download URLs: `analysis/scripts/source_sources.json`.
- Environment: Python **3.12.16**, PyDESeq2 **0.4.12**, pandas **2.2.3**, SciPy **1.14.1**, Biopython **1.85**; full record in `analysis/results/software_versions.json`.
- Re-run all analyses: `sh analysis/run_all.sh`.
- Verify archived files: `python3 analysis/scripts/download_used_data.py --check`.
- Key machine-readable results:
  - `analysis/results/gse52778_analysis_summary.json`
  - `analysis/results/asm_microarray_summary.json`
  - `analysis/results/asm_microarray_receptor_and_marker_expression.csv`
  - `analysis/results/salbutamol_structure_summary.json`
  - `analysis/results/salbutamol_structure_contacts.csv`
  - `analysis/results/structure_provenance.json`
  - `analysis/results/salbutamol_fev1_summary.json`

Every quantitative analysis result above is present in the listed result files or can be recomputed directly from the archived source files and scripts; selected extraction output is saved under `analysis/logs/`. Percentages and distances in the prose are rounded only for readability.
