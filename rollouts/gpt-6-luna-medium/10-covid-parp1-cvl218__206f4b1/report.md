# PARP1 in COVID-19 and CVL218 engagement

## Verdict

The full chain is **not established** by this analysis. Human leukocyte RNA supports an association between COVID-19 and PARP1 expression, with an inverse ICU association within COVID-19. It does not measure PARP1 catalytic activity, PARylation or cell death. CVL218 chemical identity is supported by public compound records. Direct binding to the human PARP1 catalytic domain and catalytic inhibition remain unmeasured here. CVL218 is at an early clinical stage, as specified in the task. Clinical efficacy is not established by this analysis.

## Human disease link

I downloaded the GEO series matrix metadata and the deposited gene TPM matrix for GSE157103 from the public NCBI GEO FTP HTTPS endpoint. The matrix contains 19,472 gene symbols and 126 samples. The metadata sample descriptions match the expression column identifiers. There are 100 COVID-19 and 26 non-COVID hospitalized samples. ICU counts are 50 and 16 respectively. The comparison is with other hospitalized patients, not healthy people.

I transformed expression as log2(1 + TPM). Three samples lack numeric age and are omitted from age-adjusted models. I fitted ordinary least squares with HC3 robust standard errors, adjusting for age and sex. ICU contrasts are restricted to COVID-19. The following coefficients are differences in log2(1 + TPM), with 95% confidence intervals.

| PARP1 contrast | n | Difference | 95% CI |
|---|---:|---:|---|
| COVID versus non-COVID | 123 | 0.5983 | 0.2357 to 0.9610 |
| ICU versus non-ICU within COVID | 98 | -0.7656 | -1.0770 to -0.4541 |

To assess cell mixture sensitivity I added mean standardized expression scores for neutrophil markers FCGR3B, CSF3R, CEACAM8, S100A8 and S100A9 and lymphocyte markers CD3D, CD3E, CD79A and MS4A1. The COVID coefficient was 0.6019 (0.3796 to 0.8243). The ICU coefficient was -0.2600 (-0.5225 to 0.0025). These markers are imperfect proxies for cell composition and can themselves vary with activation. The attenuation makes the severity interpretation sensitive to composition.

I also examined predefined descriptive RNA scores, averaging per-gene standardized log expression across samples. Interferon markers were ISG15, IFIT1, IFIT2, IFIT3, MX1, OAS1, OAS2 and IFI44L. Inflammation markers were IL1B, IL6, TNF, NFKBIA, CXCL8, S100A8 and S100A9. The death-related score comprised CASP3, CASP7, CASP8, BAX, BCL2 and AIFM1. These are exploratory expression summaries, with both pro- and anti-death genes in the last score. They do not quantify pathway flux.

Within COVID, regressing each score on PARP1 RNA with age, sex and ICU adjustment gave coefficients per unit of log2(1 + TPM) of 0.1667 (−0.1053 to 0.4387) for interferon, −0.0049 (−0.1271 to 0.1172) for inflammation and 0.7077 (0.6030 to 0.8124) for death-related RNA. Adding the composition proxies gave 0.4954 (0.1874 to 0.8034), 0.0926 (−0.0227 to 0.2078) and 0.8437 (0.6904 to 0.9971), respectively. The interferon result is sensitive to adjustment. PARP1 was also not clearly associated with log(1 + CRP) or ventilation after age, sex and ICU adjustment. Their exploratory coefficients were −0.17170 (−0.47052 to 0.12711) and −0.07245 (−0.17430 to 0.02939), respectively. Ventilation was modeled as a binary outcome using a linear model.

Individual PARG, PARP9, PARP14, AIFM1, CASP3 and CASP7 transcripts were higher in COVID in the adjusted comparisons. BAX showed no clear difference. The corresponding ICU contrasts generally pointed downward. Full estimates and Benjamini–Hochberg adjustments across the initial expression and score tests are in analysis/tables/associations.csv. The additional sensitivity and clinical tests are exploratory and are not included in that correction.

**Strength: association.** The data support altered transcription and a death-related coexpression association. They do not establish that infection activates PARP1 enzymatic activity, that PAR chains accumulate, or that PARP1 causes cell death or inflammation. RNA abundance cannot distinguish enzyme activation from cell redistribution or other processes. ICU status is a clinical proxy and can reflect treatment and admission decisions. Timing, treatment, residual cell mixture and other confounders limit interpretation. No independent cohort was successfully retrieved for replication. Missing observations include human PARylation measurements, cell-death readouts and evidence attributing those readouts specifically to PARP1. Direct pathway measurements with appropriate comparators and temporal or causal evidence would be required for the stronger claim.

## Drug link

I queried PubChem PUG REST for CVL218 properties and synonyms. The returned records identify CID 71488522 as mefuparib free base and CID 117734810 as mefuparib hydrochloride. Parsing their connectivity SMILES with RDKit yielded the same largest-fragment canonical SMILES, CNCc1ccc(-c2cc3cc(F)cc(C(N)=O)c3o2)cc1. The free base has formula C17H15FN2O2 and one fragment. The hydrochloride record has formula C17H16ClFN2O2 and two fragments. This verifies consistency of the returned chemical representations.

**Strength: direct chemical identity record and computational identity check.** Neither the identity record nor the molecular graph measures binding. No human PARP1 catalytic-domain complex, affinity measurement or catalytic rate data were analyzed. Direct binding remains unestablished here. The missing observations are a domain-specific physical binding measurement with verified compound identity and controls, and a controlled catalytic activity measurement with substrate conditions, concentration dependence and an interpretable inhibition model. Binding alone would not establish catalytic inhibition. No potency or clinical benefit is inferred.

## Reproduction and provenance

Run from /app using `OPENBLAS_NUM_THREADS=1 python analysis/analyze.py` and `python analysis/identity.py`. The input files are in data/raw and logs in analysis/logs. The expression file is https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/suppl/GSE157103_genes.tpm.tsv.gz and metadata is https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157103/matrix/GSE157103_series_matrix.txt.gz . Compound data were retrieved from https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/CVL218/ using the property and synonyms endpoints. Analyses use human clinical observations and compound identity only.
