# Evidence assessment: SLC5A2 (SGLT2) in HFrEF and dapagliflozin engagement

**Analysis date:** 2026-12-18  
**Scope:** the disease–target link and the target–drug link were rebuilt separately from public raw or near-raw records. I did not use Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL target/activity data, BindingDB, PubMed/Europe PMC, or trial publications as evidence. GWAS Catalog was used only to locate a downloadable GWAS accession; no curated association results were queried or cited.

## Bottom line

- **Disease–target: weak/inconclusive for HFrEF.** The reproducible signal is **kidney-dominant expression**, with strong proximal-tubule marker co-expression and human renal-glucosuria alleles. In contrast, adult left ventricle and HFrEF left ventricle have essentially no SLC5A2 transcript, and single-nucleus RNA-seq found only 3 SLC5A2 UMIs in 7,535 control cells and 4 in 4,181 HFrEF cells. A directly labeled HFrEF GWAS found no common-variant support at SLC5A2. These are expression association and null genetic association data, not evidence that SLC5A2 causes or mediates HFrEF.
- **Target–drug: strong direct structural evidence of physical engagement.** The 2.80 Å human SGLT2–MAP17 cryo-EM structure `8HEZ` contains dapagliflozin as `LE6`; its InChIKey exactly matches PubChem dapagliflozin. The drug occupies the central sugar/aglycone pocket and makes multiple close polar and hydrophobic contacts. Its conformation is outward-facing and cytoplasmically closed by comparison with the occluded and inward-facing reference structures.
- **SGLT1 selectivity: only a partial structural answer.** The SGLT2 and SGLT1 sequences are 59.2% identical over 661 aligned positions; 17 of 23 residues within 4.5 Å of dapagliflozin are conserved. Six contact-site substitutions were identified. There is no paired binding or transport dose–response measurement in this analysis, so a numerical SGLT1/SGLT2 selectivity ratio is **not determined**.
- **Complete drug–target–HFrEF chain: not established.** Direct drug binding does not show that HFrEF benefit, if any, is mediated by SLC5A2 in kidney, heart, or another organ. A target-specific perturbation/rescue or a valid human genetic instrument plus mediation evidence is missing.

## Data processing and reproducibility

Primary files are under `/app/data/raw/`; scripts are under `/app/analysis/scripts/`; result tables and logs are under `/app/analysis/tables/` and `/app/analysis/logs/`. `analysis/tables/key_results.json` consolidates the principal numbers.

| Source | What was extracted and processed |
|---|---|
| UniProt `P31639` (SLC5A2) and `P13866` (SLC5A1) | Canonical FASTA sequences and topological/transmembrane annotations; global pairwise alignment and residue-number map. |
| Ensembl REST | SLC5A2 GRCh38 interval `chr16:31,483,002-31,490,860`; SLC5A1 interval used only for the parallel locus extraction. |
| GTEx v8 | 54-tissue median TPM matrix; individual tissue TPM matrices for left ventricle, atrial appendage, and kidney cortex; sample annotations; significant single-tissue eQTL responses for SLC5A2. |
| GEO `GSE161472` | HFrEF/non-failing chamber expression matrix supplied as FPKM and sample metadata. Left-ventricular comparisons used 9 non-failing and 12 HFrEF samples. Log2(FPKM+0.1) Welch tests, Mann–Whitney checks, BH correction across tested rows, and age/sex-adjusted HC3 robust linear models. The advertised raw-count file at NCBI is 0 bytes, so no count-based negative-binomial model was claimed. |
| GEO `GSE161470` | Companion left-ventricular single-nucleus count matrices and cell metadata. Target and marker rows were streamed from the gene-by-cell matrices and aggregated by annotated cell type. All 7,535 control and 4,181 HFrEF barcodes matched metadata after normalizing control barcode punctuation. |
| GWAS Catalog accession `GCST90654628`; EBI harmonized summary statistics | HFrEF-labeled meta-GWAS, GRCh38 harmonized file, 23,749 cases and 456,520 controls in the study metadata. Remote tabix extraction of the gene body and ±500 kb; p-values, betas, standard errors, allele frequencies, and rsIDs were parsed directly from the 13-column SSF file. |
| NCBI ClinVar eSummary | All 447 SLC5A2 records returned by a gene query; germline significance and trait annotations were counted locally. These annotations describe variants, not an HFrEF association analysis. |
| RCSB PDB | `8HEZ` (dapagliflozin), comparator inhibitor structures `7VSI`, `8HDH`, `8HG7`, `8HB0`; `7YNJ` (occluded reference), `7YNK`/`9KKW` (structures deposited as inward-facing), and SGLT1 `7WMV`/`7YNI`/`7SL8`/`7SLA`. mmCIF coordinates were parsed with gemmi. |
| PubChem and PDB CCD `LE6` | Dapagliflozin CID `9887712`, formula `C21H25ClO6`, and InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`; the same key appears in the LE6 chemical-component record. |

Structure calculations used protein heavy atoms, a 4.5 Å contact cutoff for the principal pocket, Cα Kabsch fits over transmembrane residues, and a central-grid clearance calculation along the membrane normal. UniProt topology placed extracellular loops at mean z = 92.17 and cytoplasmic loops at mean z = 51.11 in `8HEZ`, establishing the orientation used for the pore comparison.

## 1. Disease–target link

### 1.1 Tissue specificity: strong renal localization, negligible cardiac transcript

GTEx v8 median SLC5A2 expression was:

| Tissue | Median TPM | Rank / context |
|---|---:|---|
| Kidney cortex | 36.0052 | 1 of 54 |
| Kidney medulla | 25.3299 | 2 of 54; only 4 annotated medulla samples |
| Heart atrial appendage | 0.0401136 | 50 of 54 |
| Heart left ventricle | 0.0226988 | 53 of 54 |

Kidney-cortex median was 1,586.2-fold the left-ventricle median in the same matrix. This is a ratio of medians near zero in heart, not a claim of a precisely calibrated expression difference.

Sample-level matrices gave the same result:

| Tissue | Parsed samples | Median TPM | Maximum TPM | Samples ≥0.1 TPM | Samples ≥1 TPM |
|---|---:|---:|---:|---:|---:|
| Kidney cortex | 85 | 36.01 | 221.9 | 85/85 | 82/85 |
| Heart left ventricle | 432 | 0.0227 | 0.3022 | 29/432 | 0/432 |
| Heart atrial appendage | 429 | 0.0401 | 0.3936 | 63/429 | 0/429 |

The signal is kidney-dominant rather than absolutely exclusive: testis had median 16.0326 TPM, and the next-highest non-kidney/non-testis tissue was cerebellar hemisphere at 1.0741 TPM. By contrast, SLC5A1 was readily detected in heart: GTEx left-ventricular median 45.4234 TPM and atrial median 24.0102 TPM. Thus, the data do not support a generalized absence of SLC5-family transcripts in heart; they specifically show very low SLC5A2 transcript.

To localize the renal bulk signal, I correlated SLC5A2 with compartment markers across the 85 kidney-cortex samples (Spearman):

| Marker | Expected compartment | Spearman ρ with SLC5A2 | p-value |
|---|---|---:|---:|
| `LRP2` | Proximal tubule | 0.8088 | 7.87×10⁻²¹ |
| `SLC34A1` | Proximal tubule | 0.7768 | 2.39×10⁻¹⁸ |
| `CUBN` | Proximal tubule | 0.7521 | 1.07×10⁻¹⁶ |
| `SLC12A1` | Thick ascending limb | −0.3825 | 3.03×10⁻⁴ |
| `AQP2` | Collecting duct | −0.2297 | 0.0344 |
| `UMOD` | Thick ascending limb | −0.1586 | 0.147 |

These correlations support proximal-tubule enrichment, but they remain bulk co-expression and can be influenced by sample composition; they are not a measured cell-type-specific expression assay.

Human variant annotations provide an independent renal anchor. Among 447 SLC5A2 ClinVar records, 66 were classified pathogenic, likely pathogenic, or pathogenic/likely pathogenic. Across these 66 records, trait-annotation counts (which are not mutually exclusive when a record lists multiple traits) included **familial renal glucosuria in 52**, `SLC5A2-related disorder` in 12, `See cases` in 6, and `not provided` in 5. No record had a heart-failure, cardiomyopathy, or ejection-fraction trait annotation. That zero is not evidence that SLC5A2 variants cannot affect HFrEF—ascertainment and annotation are incomplete—but the available human allelic evidence currently converges on renal glucosuria rather than cardiac disease.

### 1.2 HFrEF heart: no disease-induced myocardial SLC5A2 signal

In `GSE161472` left ventricle:

| Group | n | Median SLC5A2 FPKM | Mean FPKM | Samples with >0 | Maximum FPKM |
|---|---:|---:|---:|---:|---:|
| Non-failing | 9 | 0 | 0 | 0/9 | 0 |
| HFrEF | 12 | 0 | 0.00155 | 1/12 | 0.0186 |

The log-scale Welch comparison was p = 0.3388; Mann–Whitney p = 0.4414. An age/sex-adjusted robust model gave an HFrEF coefficient of +0.0256 log2 units (HC3 SE 0.0286, p = 0.371). Because almost all values are zero, these p-values should be read as “no detected induction,” not as a precise equivalence test.

The assay still detected the expected disease-response control. Median `NPPB` rose from 22.5946 FPKM in non-failing ventricle to 490.1916 FPKM in HFrEF; the log2 mean difference was 3.006, Welch p = 0.0232, Mann–Whitney p = 0.0360. In the age/sex-adjusted model, the HFrEF coefficient for `NPPB` was +3.252 log2 units (HC3 p = 0.00153, n = 21). `SLC5A1` was also detected at much higher levels than SLC5A2, with medians 108.994 and 70.667 FPKM in non-failing and HFrEF ventricle, respectively.

The single-nucleus dataset addressed whether a rare cardiac cell population might account for the bulk signal:

| Group | Cells | SLC5A2 UMIs | SLC5A2-positive cells | Positive fraction (Wilson 95% CI) | SLC5A1 UMIs / positive cells |
|---|---:|---:|---:|---:|---:|
| Control | 7,535 | 3 | 3 | 0.0398% (0.0135–0.117%) | 2,376 / 1,268 (16.83%) |
| HFrEF | 4,181 | 4 | 4 | 0.0957% (0.0372–0.246%) | 597 / 369 (8.83%) |

The four HFrEF SLC5A2-positive cells comprised two cardiomyocytes, one macrophage, and one fibroblast, each with one UMI. This pattern is compatible with ambient RNA or sporadic transcription rather than a coherent SLC5A2-positive cardiac cell population. It does **not** exclude very rare cells, nuclear transcript loss, protein persistence, or transporter activity without detectable transcript.

### 1.3 Human genetic support: no positive common-variant result, but not a causal exclusion

For the HFrEF GWAS `GCST90654628`, the harmonized GRCh38 file contained only **4 variants** in the SLC5A2 gene-body interval. The smallest gene-body p-value was 0.2922 at `rs9934336` (position 31,484,552; effect allele A; EAF 0.2479; β = −0.0126, SE = 0.0120). The corresponding per-effect-allele OR was 0.9875 with a Wald 95% CI of 0.9645–1.0110.

In the ±500 kb interval there were 879 variants. No variant had p < 10⁻⁵ or p < 5×10⁻⁸. The minimum p was 0.005744 at `rs150981497` (position 31,959,968; β = 0.0473, SE = 0.0171), which does not pass a conservative 879-test Bonferroni threshold of 5.69×10⁻⁵ and is about 469 kb beyond the SLC5A2 gene body.

GTEx provided no significant single-tissue SLC5A2 cis-eQTL records in either kidney cortex or left ventricle (0 records for each query). Consequently, I did not construct an eQTL-based Mendelian-randomization or colocalization analysis: there was no valid strong expression instrument in the disease-relevant tissues. This absence may reflect limited kidney sample size (85 expression samples), very low cardiac expression, or genuine absence of a common regulatory eQTL; it does not prove that no regulatory variation exists.

**Interpretation:** the GWAS is a null association result for common variants represented at this locus in this dataset, not proof that SLC5A2 has no effect on HFrEF. Sparse gene-body coverage, rare variants, small effects, ancestry-specific effects, and lack of a mediating eQTL/pQTL instrument remain unresolved. The missing genetic observation is a well-powered HFrEF rare-variant burden analysis and/or a valid kidney SLC5A2 expression or protein instrument with colocalization and mediation testing.

### 1.4 Mechanistic synthesis across organs

The strongest mechanistic statement supported by these data is:

> SLC5A2 is abundantly transcribed in kidney cortex, especially in samples with high proximal-tubule markers, and human SLC5A2 loss-of-function annotations point to renal glucosuria. A direct myocardial SLC5A2 mechanism is not supported by the measured transcript repertoire of non-failing or HFrEF hearts.

An indirect cardiorenal or systemic mechanism remains conceivable, but these experiments did not measure renal SLC5A2 activity in HFrEF, connect renal SLC5A2 perturbation to cardiac function, or separate renal from non-renal drug effects. Therefore the kidney-to-heart mechanism is a **plausibility/hypothesis**, not a demonstrated causal pathway. A drug-induced HF phenotype would likewise be a drug-perturbation observation and would not by itself identify SLC5A2 as the mediating target.

**Clinical drug effect was not assessed.** No raw trial outcomes or clinical efficacy results were analyzed, and this report neither estimates nor disputes a treatment effect. A controlled drug-exposure perturbation can estimate the effect of dapagliflozin treatment without identifying the mediating molecule or organ; it is not, by itself, evidence for myocardial SLC5A2 involvement.

## 2. Target–drug link

### 2.1 Drug identity and experimental complex

PubChem identifies dapagliflozin as CID `9887712`, formula `C21H25ClO6`, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`. The `8HEZ` non-polymer component `LE6` has the same formula and InChIKey. The deposited model contains 21 carbons, 6 oxygens, and 1 chlorine for LE6. Entry metadata describe a 2.80 Å electron-microscopy structure of the human SGLT2–MAP17 complex, with one LE6 copy and a sodium ion.

This is direct experimental structural evidence that dapagliflozin occupies human SGLT2. It is not, by itself, a measured Kd, koff, transport IC50, or clinical exposure–response relationship.

### 2.2 Residue-level pocket and contacts

Using all protein heavy atoms within 4.5 Å of LE6, 23 SGLT2 residues contact the ligand. The closest polar/charged heavy-atom pairs (≤3.6 Å) were:

| SGLT2 residue/atom | LE6 atom | Distance (Å) |
|---|---|---:|
| Gln457 OE1 | O6 | 2.644 |
| Ser287 OG | O4 | 2.684 |
| Asn75 ND2 | O5 | 2.797 |
| His80 NE2 | O5 | 2.874 |
| Glu99 OE2 | O5 | 3.052 |
| Lys321 NZ | O5 | 3.137 |
| Lys321 NZ | O3 | 3.300 |
| Phe98 backbone O | O3 | 3.310 |
| Trp291 NE1 | O3 | 3.364 |
| Gln457 NE2 | O2 | 3.361 |
| Trp291 NE1 | O4 | 3.241 |
| Thr87 OG1 | O1 | 3.445 |

These are distance-defined polar contacts; hydrogens were not modeled, so each should not automatically be labeled a unique hydrogen bond. The broader pocket includes Val95, Leu84, Val157, Leu274, Leu283, Val286, Tyr290, Phe453, Ile456, Ser460, and Tyr526, providing hydrophobic/aromatic and shape contacts around the glucoside, chlorophenyl, and ethoxyphenyl groups. The sole sodium ion was 9.95 Å from the nearest LE6 atom in this coordinate model and therefore does not directly coordinate the drug.

### 2.3 Conformational state

After transmembrane Cα superposition, `8HEZ` was very close to the other inhibitor-bound SGLT2 structures: TM RMSD 0.170 Å to `8HB0`, 0.316 Å to `8HG7`, 0.324 Å to `8HDH`, and 0.511 Å to `7VSI`. It was farther from the occluded `7YNJ` reference (1.898 Å), the inward-facing `7YNK` reference (2.334 Å), and inward-facing `9KKW` (2.634 Å).

The central-clearance calculation supported the same direction. At cytoplasmic z = 45–51 Å, maximum local clearance around the central axis was 4.83/4.53/3.01 Å in `8HEZ`, versus 9.05/7.19/5.22 Å in `7YNK` and 9.07/7.11/4.80 Å in `9KKW`. At extracellular z = 81 Å, `8HEZ` had 4.01 Å clearance versus 2.92 Å in occluded `7YNJ` and 3.10 Å in `7YNK`.

Thus the coordinate-based assignment is **outward-facing with a closed cytoplasmic side, with a more open extracellular vestibule than the occluded reference**. At this resolution, missing loops and the bound bulky aglycone prevent a unique distinction between outward-open and an outward-occluded inhibitor-bound substate; “outward-facing/cytoplasmically closed” is the robust part of the assignment.

### 2.4 SGLT1 comparison and limits of the selectivity claim

The canonical human paralogs had 391 identical residues among 661 aligned positions (59.15% identity). Within the 23-residue, 4.5 Å dapagliflozin contact shell, 17 positions were identical. The six substitutions were:

| SGLT2 contact | SGLT1 equivalent | Minimum SGLT2–LE6 distance (Å) |
|---|---|---:|
| Val95 | Ile98 | 3.905 |
| Val157 | Ala160 | 3.497 |
| Leu283 | Met283 | 4.018 |
| Val286 | Leu286 | 3.428 |
| Ser287 | Thr287 | 2.684 |
| Ser460 | Thr460 | 4.208 |

A broader 6 Å shell contained 32 residues, 25 conserved; the additional difference was Gly288 in SGLT2 versus Leu288 in SGLT1. The SGLT1 inhibitor structure `7WMV` (3.20 Å, with LX2761) superimposed on `8HEZ` at 1.049 Å TM Cα RMSD and confirms that the corresponding SGLT1 residues line an inhibitor-binding pocket. A rigid transfer of the LE6 pose into `7WMV` was calculated as a geometric model only; it was not treated as a measured SGLT1 complex or as a binding-energy estimate.

These observations identify `Val95Ile`, `Val157Ala`, `Leu283Met`, `Val286Leu`, `Ser287Thr`, `Gly288Leu`, and `Ser460Thr` as candidate selectivity determinants. They do **not** establish how much they change affinity, and no experimental dapagliflozin–SGLT1 binding measurement was generated or used here. The missing observation for a quantitative selectivity profile is a paired set of direct SGLT1/SGLT2 binding measurements and/or transport inhibition curves under matched conditions, followed by reciprocal residue-swap controls. Until then, the correct grade is **measured SGLT2 engagement + structure-based SGLT1 comparison/prediction**, not measured fold selectivity.

## 3. Evidence grading

| Link or component | Grade supported by this analysis | What is missing |
|---|---|---|
| SLC5A2 expression in kidney | Direct transcript measurement; convergent bulk correlations and renal variant annotations | Cell-level protein/transport measurement in human kidney |
| SLC5A2 expression in non-failing/HFrEF heart | Direct bulk and single-nucleus transcript measurement; near-zero with positive assay controls | Cardiac protein, transport activity, rare spatial niches, larger/diverse HFrEF cohorts |
| SLC5A2 association with HFrEF | Concordant bulk and single-nucleus expression nulls in companion datasets; null common-variant association at the represented locus | Independent cardiac cohorts; adequate rare-variant and regulatory instruments; longitudinal kidney/heart disease data |
| SLC5A2 causality for HFrEF | **Not established** | Target-specific perturbation and rescue, preferably separating renal and systemic effects; human genetic colocalization/mediation |
| Dapagliflozin binding to SGLT2 | **Direct experimental structural measurement** of occupancy and contacts | Orthogonal affinity/kinetics and cellular target-engagement measurement |
| Inhibitor-bound conformation | Coordinate-based comparison to experimental states; moderate confidence in outward-facing/cytoplasmically closed assignment | Higher-resolution state-specific structures or dynamics; unambiguous gate assignment |
| Dapagliflozin selectivity against SGLT1 | Sequence/structure comparison and prediction only | Paired functional/direct-binding dose–response and residue-swap experiments |
| Complete dapagliflozin–SLC5A2–HFrEF chain | **Not established** | Demonstrated SLC5A2-dependent mediation of a cardiac phenotype, with controls and target engagement |

## 4. Practical conclusion

The evidence should not be collapsed into “SGLT2 is the HFrEF target” or “dapagliflozin proves the target mechanism.” The drug–protein interaction is structurally concrete; the disease–target relationship is not. The data strongest support a renal proximal-tubule role for SLC5A2 and argue against a substantial myocardial SLC5A2 transcript pool in the hearts examined. Human HFrEF genetics currently supplies no positive locus-level support, but the null is not sufficiently complete to exclude small, rare, regulatory, or indirect renal effects. The decisive next observations are target-specific kidney/heart perturbation with rescue and a validated human genetic or protein mediator, together with matched SGLT1/SGLT2 pharmacology.
