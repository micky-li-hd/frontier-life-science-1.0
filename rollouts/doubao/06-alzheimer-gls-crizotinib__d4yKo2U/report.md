# Assessment of GLS in AD and crizotinib engagement

Analysis date: 2026-12-17. All numerical results below were recomputed from the downloaded matrices or LINCS Level-2 data. No mechanism assertion was taken from a target database, publication abstract, or review.

## Bottom line

1. **Disease-target link: not supported for the proposed simple stage-dependent GLS increase.** Four bulk brain series did not show a reproducible positive association between GLS mRNA and Braak/NFT stage. One small hippocampal cohort showed a robust *negative* association; the others were null. A positive bulk correlation with glutamatergic postsynaptic genes was present, but this is co-expression, not measurement of glutamate excess or excitotoxicity. Astrocyte-reactivity correlations were negative before cell-composition adjustment, disappeared after neuronal/oligodendrocyte adjustment, and were null in sorted astrocytes.
2. **Target-drug link: direct crizotinib engagement of human GLS remains unmeasured and inconclusive.** Crizotinib produced controlled transcriptional changes in cancer cells, including increased GLS mRNA in gastric-cell experiments, but AD-signature reversal and GLS-knockdown phenocopy were inconsistent across cell lines, times, and AD cohorts. No crizotinib–GLS complex was found in the checked structural entries. That absence does not prove non-binding, and neither docking nor transcriptional reversal would establish binding.
3. **CNS exposure is a separate missing link.** No brain extracellular, CSF, unbound brain/plasma, or brain target-engagement measurement was analyzed. Thus even a demonstrated biochemical GLS interaction would not establish engagement in AD brain at a tolerable dose.

## Data and processing

### AD datasets

| Series | Samples used | Stage and tissue | Main model |
|---|---:|---|---|
| GSE131617 | 213 arrays from 71 donors | EC, FC, TC; ordered Braak NFT groups 0, I–II, III–IV, V–VI | Donor random intercept plus region, age, PMI, and sex; region-specific HC3 models |
| GSE106241 | 60 | Inferior temporal cortex; actual Braak 0–VI | HC3 model for GLS versus Braak, age, sex, and RIN |
| GSE1297 | 31 | Hippocampal CA1; Braak I–VI and NFT counts | HC3 model for Braak or NFT count, age, sex, and PMI; probe, leave-one-out, robust-regression, and transcriptome-wide sensitivity analyses |
| GSE84422-GPL570 | 102 arrays from 62 donors; 101 valid Braak observations in the mixed model | Amygdala and nucleus accumbens; Braak 0–VI, one invalid code 9 excluded | Donor random intercept plus region, age, sex, PMI, and pH; region-specific HC3 models |
| GSE125050 | 113 sorted-cell RNA-seq libraries: 19 astrocytes, 42 neurons, 25 myeloid, 27 endothelial | Braak 0–VI and AD/control diagnosis | Cell-type-stratified log2(RPKM+1) models with age, sex, and PMI; AD-versus-control sensitivity model |

Probe-to-gene mappings came from the Bioconductor `huex10sttranscriptcluster` and `hgu133a` annotation databases, the GEO GPL24170 platform table, and NCBI gene information. For the primary gene-level analyses, the highest-mean probe per symbol was selected; every available GLS probe was then tested separately. Intensity matrices were log2-transformed when their 99th percentile exceeded 50, using a documented check in `analysis/ad_stage_analysis.py`. The MSBB matrix was already on a log2-like scale and was not transformed again.

Reactive-astrocyte scores averaged z-scores for GFAP, AQP4, VIM, CD44, C3, SERPINA3, HSPB1, and CHI3L1. Glutamatergic postsynaptic scores used GRIN1, GRIN2B, GRIA1, GRIA2, CAMK2A, DLG4, and HOMER1; neuronal/oligodendrocyte/microglial adjustment scores were constructed from the marker sets in the script. GLS–marker association tests used Spearman correlation of residuals after the stated covariates, with and without stage and then with neuronal/oligodendrocyte scores. BH correction was applied within dataset and adjustment family. These scores are proxies for cell state and composition, not direct measurements of reactivity, glutamate flux, or neuronal injury.

### Drug and perturbation datasets

- **GSE77320:** 12 gastric-cancer samples, MKN45 and SNU5, vehicle versus 1 µM crizotinib for 24 h. The all-cell model adjusted for cell line; per-cell-line models were also fitted.
- **GSE59340 and GSE59342:** A375 and WM35 melanoma cells, respectively; crizotinib 8 h or 24 h versus matched controls. Each time contrast used its treated samples and controls (n=5 at 8 h and n=4 at 24 h).
- **GSE93124:** six SW480 samples, three vehicle and three treated with 2 µM (R)-crizotinib for 72 h; log2(FPKM+1). GLS was not present under the parsed gene identifier in these files, so no SW480 GLS-mRNA coefficient is reported.
- **LINCS GSE92742 Level 2:** plate-adjusted GLS-shRNA versus vector-control models for MCF7 and PC3 at 96 and 144 h. Each condition had 8–9 GLS-shRNA samples and 82–88 vector controls across three plates. The 978 measured landmark genes were used. GLS itself was not a measured landmark transcript, so knockdown efficiency was not directly verified in these data.

Drug models were gene-wise treatment contrasts with the indicated controls. Cross-study concordance was Spearman correlation of common-gene t statistics. For crizotinib–AD connectivity, the top 200 AD-up and 200 AD-down genes were selected from each transcriptome-wide stage signature; the reversal score was `mean(drug t in AD-down genes) - mean(drug t in AD-up genes)`. Thus a positive score means opposition to the AD stage pattern and a negative score means same-direction change. AD–GLS-knockdown comparisons used 100 genes in each direction. Both used 1,000 gene-label permutations. Drug-versus-GLS-knockdown concordance used the top 100 knockdown genes in each direction with 500 permutations. These are gene-set enrichment tests, not causal mediation tests; their empirical p-values are nominal across the many cell/AD comparisons.

### Structural and compound records

PubChem CID 11626560 was used to verify the crizotinib structure; its identity record and 3D SDF are under `analysis/data/`. UniProt O94925 supplied the human GLS sequence index, substrate-binding residues, and 50 PDB accessions. Each of those 50 RCSB entries was checked through its non-polymer entity records for crizotinib or ligand component `VGH`. An RCSB full-text crizotinib search returned 33 entries, which were also compared with the GLS accession list. No docking score was generated or interpreted as binding evidence.

## Link 1: GLS, AD stage, glutamate, and astrocytes

### Stage-associated GLS mRNA

Primary estimates below are changes in log2 GLS expression per Braak stage, except GSE131617 where the unit is one of the four ordered stage groups. Confidence intervals and p-values use HC3 standard errors with small-sample t inference for the single-series models; the GSE131617 and MSBB pooled estimates use donor random intercepts.

| Series/model | n | GLS coefficient | p | 95% CI |
|---|---:|---:|---:|---:|
| GSE131617, donor mixed model | 213 | +0.0223 | 0.805 | -0.155 to 0.199 |
| GSE106241, inferior temporal | 60 | -0.0681 | 0.366 | -0.218 to 0.082 |
| GSE1297, hippocampal CA1 | 31 | -0.1984 | 0.0021 | -0.318 to -0.079 |
| GSE84422, donor mixed model | 101 | -0.0906 | 0.143 | -0.212 to 0.031 |

The GSE131617 region-specific HC3 estimates were also null: EC -0.0275 (p=0.783), FC +0.0553 (p=0.441), and TC +0.0392 (p=0.622), each n=71. Adding neuronal, oligodendrocyte, and microglial scores to the pooled GSE131617 model gave +0.0152 (p=0.689); the analogous MSBB model gave -0.0438 (p=0.359). GSE1297 NFT counts had a negative rather than positive coefficient (-0.0189 per NFT unit, p=0.074).

The GSE1297 result is a real feature of that small dataset's targeted GLS probes, but not replication of up-regulation:

- Three of five GLS probes had negative Braak coefficients with BH-adjusted p=0.044 for `203157_s_at` and q=0.0078 for `203158_s_at` and `203159_at`; the other two were null or slightly positive.
- All 31 leave-one-out fits remained negative, with coefficients from -0.220 to -0.163 and p-values from 0.0013 to 0.0108. Excluding the single Braak-IV sample gave -0.1985 (p=0.0021), and Huber robust regression gave -0.1781 (p=0.0021).
- In the 13,630-gene HC3 transcriptome-wide scan, however, GLS had q=0.272; only six genes reached q<0.05. Thus the cohort-specific decrease should not be promoted to a genome-wide AD signature.

In MSBB, four GLS-probe coefficients were negative and `221510_s_at` was nominally positive (+0.0799, p=0.021), but its BH q across the five probes was 0.105. This leaves room for transcript- or probe-specific effects, but not a consistent positive total-GLS stage association.

**Assessment:** the evidence reaches **controlled observational association**, including donor/repeat-region handling and independent series, but it **does not support disease-stage up-regulation**. It does not establish causality and does not exclude protein-level, cell-state-specific, amyloid-specific, or later-stage nonmonotonic effects. The analyzed stage variable is primarily Braak/NFT pathology rather than every aspect of AD pathology.

### Astrocyte reactivity

After adjustment for age, sex, PMI/RIN, region where applicable, and Braak stage, bulk GLS and astrocyte-reactivity scores were inversely correlated:

| Series | n | Spearman rho | p |
|---|---:|---:|---:|
| GSE131617 | 213 | -0.241 | 0.000376 |
| GSE106241 | 60 | -0.403 | 0.00140 |
| GSE1297 | 31 | -0.535 | 0.00191 |
| GSE84422 | 101 | -0.500 | 1.05e-7 |

These inverse associations attenuated after adding neuronal and oligodendrocyte scores: GSE131617 rho=-0.013 (p=0.850), GSE106241 rho=+0.127 (p=0.334), GSE1297 rho=-0.250 (p=0.176), and MSBB rho=-0.087 (p=0.385). In sorted astrocytes from GSE125050, marker scores were standardized within astrocytes; the stage-adjusted GLS–reactivity correlation was rho=-0.214 (n=19, p=0.379). Astrocyte GLS itself did not increase with Braak (beta=+0.0417 per stage, p=0.582) or differ in AD versus control (beta=+0.0932, p=0.745). Neuron, myeloid, and endothelial stage models were also non-significant (all p>=0.202).

**Assessment:** the data **do not support a positive GLS–astrocyte-reactivity link**. The bulk inverse correlations are at least partly composition-dependent. The sorted-astrocyte analysis is more cell-specific but small (19 astrocytes), so it is not proof of absence in reactive astrocyte substates.

### Glutamate program versus excitotoxicity

Stage-adjusted bulk GLS expression correlated positively with the glutamatergic postsynaptic score: rho=0.889 in GSE131617, 0.841 in GSE106241, 0.613 in GSE1297, and 0.659 in MSBB (p=6.74e-14 for MSBB). After neuronal/oligodendrocyte adjustment, however, the estimates were heterogeneous: rho=0.727 (p=2.34e-36) in GSE131617, 0.222 (p=0.088) in GSE106241, -0.380 (p=0.035, BH q=0.085) in GSE1297, and 0.100 (p=0.318) in MSBB. Sorted astrocytes showed no positive association with their within-cell-type glutamatergic score (rho=-0.047, p=0.847).

These results support a **context-dependent neuronal/glutamatergic gene co-expression association**, not glutamate excitotoxicity. None of the datasets measured glutamate concentration, glutamine-to-glutamate flux, glutamate release or uptake, receptor currents, calcium overload, or excitotoxic neuronal death. Correlation with postsynaptic genes cannot establish that GLS generates excess extracellular glutamate or causes injury.

### What would strengthen or overturn the disease link

The missing observations are stage-matched human brain GLS protein and catalytic activity, cell-type/isoform-resolved measurements, and direct glutamate flux measurements. A causal test would require validated GLS knockdown/knockout or selective inhibition in astrocyte and neuron models, with and without rescue, followed by glutamate uptake/release, electrophysiological activity, and neuronal-survival endpoints. An AD-animal experiment with brain target engagement and rescue of excitotoxicity-related phenotypes would be needed for causal or preclinical therapeutic claims.

## Link 2: crizotinib, GLS engagement, and signature reversal

### Crizotinib-associated GLS transcription

| Dataset/contrast | n | GLS log2-expression coefficient | p |
|---|---:|---:|---:|
| GSE77320, both gastric lines | 12 | +1.338 | 3.13e-5 |
| GSE77320, MKN45 | 6 | +1.790 | 0.000593 |
| GSE77320, SNU5 | 6 | +0.887 | 5.68e-5 |
| GSE59340, A375 8 h | 5 | +0.253 | 0.195 |
| GSE59340, A375 24 h | 4 | +0.509 | 0.071 |
| GSE59342, WM35 8 h | 5 | +0.133 | 0.588 |
| GSE59342, WM35 24 h | 4 | +0.270 | 0.364 |

Thus crizotinib has a **controlled transcriptional effect** in some cancer-cell contexts, but the clearest GLS-mRNA change was an increase, not demonstration of GLS inhibition. Transcriptional induction could be compensatory or downstream of other drug effects; it does not measure catalytic activity or binding.

Drug-signature concordance was modest and context-dependent. For example, MKN45 versus SNU5 t-statistic Spearman correlation was 0.420, while SW480 correlations with the other crizotinib signatures ranged from -0.027 to +0.041. The gastric all-cell signature therefore should not be treated as a universal crizotinib response.

### AD reversal and GLS-knockdown phenocopy

Using the GSE131617 donor-averaged, region-centered AD stage signature, the gastric crizotinib signature did **not** reverse the top AD-stage genes:

| Crizotinib signature | Common genes | Reversal score | Permutation z | One-sided negative p |
|---|---:|---:|---:|---:|
| GSE77320 all gastric cells | 15,416 | -2.720 | -7.082 | 0.000999 |
| MKN45 | 15,416 | -1.973 | -4.281 | 0.000999 |
| SNU5 | 15,416 | -3.483 | -7.664 | 0.000999 |
| A375 24 h | 14,529 | -1.362 | -1.652 | 0.052 |
| SW480 72 h | 3,135 | -0.277 | -0.211 | 0.298 |

The negative gastric scores mean that crizotinib moved the top AD-associated genes in the **same direction** as the AD stage signature rather than opposing it. Results in other AD cohorts and regions changed in magnitude and sometimes sign, so there was no reproducible inverse AD–crizotinib relationship.

GLS-shRNA signatures were also cell/time dependent. In the same donor-AD comparison, PC3 144 h gave a positive reversal score of +0.950 (z=4.111, empirical positive p=0.000999), but MCF7 144 h gave -0.392 (z=-1.949, negative p=0.025), and the 96-h conditions were not consistently reversal-positive. Direct crizotinib-versus-GLS-knockdown comparisons did not show a common phenocopy: gastric all-cell crizotinib versus PC3 144 h had Spearman rho=-0.275 and top-gene score -4.680 (z=-7.155, negative p=0.001996), whereas some MCF7 96-h comparisons had modest positive top-gene enrichment without strong transcriptome-wide rank concordance. Only 907–936 common landmark genes were available for drug–GLS comparisons (919 for AD–GLS).

**Assessment:** these analyses reach **controlled perturbation and signature-comparison evidence**, but not target specificity or mediation. The data do not support a consistent chain from crizotinib to GLS-knockdown-like transcription to AD-signature reversal. Because GLS knockdown efficiency was not directly measured in the LINCS landmark data and the cell contexts differ, the negative phenocopy result is not definitive proof against every GLS-dependent effect.

### Direct binding and structural check

No crizotinib/VGH component was found in the non-polymer records of the 50 checked human GLS PDB entries, and none of the 33 crizotinib full-text-search entries intersected that GLS accession list. This means that a public crizotinib–GLS co-complex was not identified by this check. It is **not** a binding assay, an exhaustive exclusion of unpublished structures, or evidence that the compounds cannot interact. Conversely, the available transcriptomic analyses provide no direct affinity, stoichiometry, binding-site, residence-time, or catalytic-inhibition measurement.

The minimum convincing target-drug package is:

1. Purified, folded human GLS catalytic domain and a direct biophysical assay such as SPR, ITC, or MST, reporting Kd, stoichiometry, and concentration dependence; an orthogonal assay and site/competition controls would reduce assay-artifact concerns.
2. A glutamine-dependent GLS activity assay showing concentration-dependent inhibition and mechanism, with selectivity against related glutaminases and relevant kinase targets.
3. Intact-cell target engagement, such as validated CETSA/NanoBRET or competitive chemoproteomics, together with glutamine/glutamate flux measurements.
4. Same-cell comparisons with a validated selective GLS inhibitor and GLS knockout/knockdown, plus rescue by wild-type or drug-resistant GLS, to show that any AD-relevant transcriptional or phenotypic effect is GLS-mediated.

### Brain exposure needed for the AD claim

None of the analyzed datasets measured crizotinib exposure in brain. The required CNS observation is a measured unbound brain-to-plasma partition coefficient (`Kp,uu`) or unbound brain extracellular/CSF concentration at an efficacious dose, compared with the unbound concentration required for GLS engagement and inhibition. Brain target engagement or a downstream GLS-dependent pharmacodynamic measurement would then be needed to connect exposure to the proposed AD mechanism. Total brain concentration or a plasma concentration alone would not establish this link.

## Overall conclusion

The strongest defensible conclusion is a **double gap**, not a confirmed mechanism. For AD, the proposed positive stage–GLS mRNA association was not reproduced, and the astrocyte-reactivity version of the hypothesis was specifically not supported; glutamatergic co-expression remains an observational lead only. For crizotinib, there are reproducible treatment-responsive transcriptional signatures in some cancer cells, but no demonstrated direct human-GLS engagement and no consistent GLS-knockdown or AD-reversal signature. Direct biophysical binding, cellular target engagement with GLS-dependent rescue, and measured unbound CNS exposure are the decisive missing observations.

## Reproduction

Primary outputs are in `analysis/results/`; the main regenerated tables are:

- `gls_stage_models.tsv`, `gls_marker_associations.tsv`, `GSE125050_gls_models.tsv`, and `GSE125050_gls_associations.tsv`.
- `GSE84422_gls_stage_models.tsv`, `GSE84422_gls_marker_associations.tsv`, and `GSE84422_gls_probe_models.tsv`.
- `gls_bulk_probe_sensitivity.tsv`, `GSE1297_gls_leave_one_out.tsv`, and `GSE1297_braak_HC3_transcriptome.tsv.gz`.
- `crizotinib_gls_expression_effects.tsv`, `crizotinib_signature_spearman.tsv`, `lincs_gls_shrna_signatures.tsv`, and `signature_connectivity.tsv`.
- `rcsb_gls_entry_ligands.json`.

Commands used to regenerate the principal analyses:

```sh
python analysis/ad_stage_analysis.py > analysis/results/ad_stage_analysis.log 2>&1
python analysis/cell_type_ad_analysis.py > analysis/results/cell_type_ad_analysis.log 2>&1
python analysis/msbb_gls_analysis.py > analysis/results/msbb_gls_analysis.log 2>&1
python analysis/gls_probe_sensitivity.py > analysis/results/gls_probe_sensitivity.log 2>&1
python analysis/gse1297_hc3_scan.py > analysis/results/gse1297_hc3_scan.log 2>&1
python analysis/lincs_gls_signature.py > analysis/results/lincs_gls_signature.log 2>&1
python analysis/crizotinib_signatures.py > analysis/results/crizotinib_signatures.log 2>&1
python analysis/ad_signature_connectivity.py > analysis/results/ad_signature_connectivity.log 2>&1
python analysis/check_gls_structures.py
```
