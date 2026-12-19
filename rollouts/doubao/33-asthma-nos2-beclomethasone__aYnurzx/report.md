# NOS2 in asthma and beclomethasone engagement

**Analysis date:** 2026-12-18  
**Scope:** sample-level public expression data, archive metadata, chemical/structural records, and new statistical analyses. No publication abstracts, target-mechanism databases, pathway scores from a precomputed answer service, or drug-target activity databases were used.

## Bottom line

| Link | Evidence reached here | Strength and conclusion |
|---|---|---|
| **NOS2 ↔ asthma airway disease** | Two principal bronchial epithelial cohorts (190 asthma, 70 controls), a third directionally consistent but scan-batch-sensitive cohort, Th2/inflammatory-marker analyses, composition sensitivities, and one paired allergen challenge. | **Replicated disease-state association and independent convergence in the two principal cohorts.** Their exploratory pooled effect was Hedges `g = 0.938` (95% CI `0.641–1.234`; `p = 6.00e-10`; `I² = 0%`). This is **not evidence that NOS2 causes asthma or airway inflammation**. Severity and FeNO relationships remain unestablished. |
| **Beclomethasone → human NOS2** | Chemical identity records, RCSB searches, archive searches for perturbation data, and a placebo-controlled fluticasone airway-expression dataset as a class-level control. | **Direct engagement is not established.** I found no NOS2–beclomethasone complex or purified-protein binding/activity measurement. Expression data can show drug-pathway modulation, but cannot show that beclomethasone binds NOS2. Even whether beclomethasone itself suppresses airway NOS2 was not directly demonstrated here. |
| **NOS2 functional role** | No accessible asthma-relevant NOS2-specific knockout, knockdown, or inhibitor experiment; a five-subject allergen challenge did not significantly change NOS2. | **Functional role remains inconclusive.** A NOS2-specific perturbation with inflammatory endpoints and catalytic rescue is required to separate a causal mediator from an inflammation-induced biomarker. |

## Data and processing

NCBI endpoints were unreachable from the execution environment, so GEO series were obtained through the EBI BioStudies/EBI FTP raw-archive mirrors. I used sample metadata and per-sample processed expression values, not published differential-expression results. The values were already on log2-like scales for the microarray cohorts; no fold-change interpretation beyond log2 differences was imposed.

| Series | Samples and use | Processing/annotation |
|---|---|---|
| **GSE67472 / E-GEOD-67472** | 62 asthma (`40` Th2-high, `22` Th2-low) and 43 healthy airway-epithelial brushing samples. | RMA/ComBat values; Entrez IDs recovered by removing `_at`; NOS2 Entrez `4843`. Age/sex-adjusted HC3 models, Spearman correlations, Welch tests, Mann–Whitney sensitivity tests, and a transcriptome-wide Welch scan with BH-FDR. |
| **GSE63142 / E-GEOD-63142** | 128 asthma (`72` mild–moderate, `56` severe) and 27 normal freshly isolated bronchial epithelial samples. | Agilent processed values; `A-AGIL-28.adf.txt` used for probe annotation. NOS2 probe `A_23_P502464`. |
| **GSE4302 / E-GEOD-4302** | 118 arrays total. Baseline disease comparison used 42 asthmatic and 28 healthy samples; treatment analysis used 19 fluticasone and 13 placebo after-treatment samples with inferred baseline pairs. | Log2 matrix and `A-AFFY-44.adf.txt`; NOS2 probe `210037_s_at`. Welch tests, paired t/Wilcoxon tests, difference-in-differences, baseline-adjusted ANCOVA, and transcriptome-wide BH-FDR. |
| **GSE3004 / E-GEOD-3004** | Five asthma subjects with paired bronchial epithelium before and after segmental allergen challenge (10 arrays). | U95Av2 annotation `A-AFFY-1`; MAS5-like signals transformed as `log2(signal + 1)`; paired analysis for all three NOS2 probes. Median-centering was a sensitivity analysis. |
| **GSE41861 / E-GEOD-41861** | 81 bronchial and 57 nasal samples with disease/severity metadata. | The supplied processed tables omitted the sole annotated NOS2 probe `210037_s_at`; therefore this series was **not** counted as either replication or contradiction for NOS2. |
| **Chemical/structural records** | ChEBI `CHEBI:3001` and `CHEBI:3002`; UniProt `P35228`; RCSB search and entry records. | RDKit used to validate structures and calculate formula/mass. RCSB used only for deposited structural evidence, not for a target-activity interpretation. |

The principal code is in `analysis/scripts/analyze_expression.py`, `analyze_4302.py`, `analyze_allergen.py`, and `summarize_results.py`. Numerical outputs are in `analysis/tables/`; complete console logs are in `analysis/logs/`. `analysis/tables/key_results.json` contains the main summarized values.

## Link 1: NOS2 and asthma airway disease

### Replicated disease-state association

Using the primary NOS2 probe in each cohort:

| Cohort | Asthma vs control n | NOS2 difference, log2 units | Hedges `g` | Welch `p` |
|---|---:|---:|---:|---:|
| GSE67472 | 62 vs 43 | `+0.443` | `1.056` | `1.25e-07` |
| GSE63142 | 128 vs 27 | `+1.104` | `0.813` | `2.44e-04` |
| GSE4302, baseline only | 42 vs 28 | `+0.286` | `1.069` | `6.45e-06` |

In GSE67472, NOS2 remained significant in a transcriptome-wide scan (`BH q = 1.30e-05`). In GSE63142, NOS2 gave `q = 0.000733` across nine tested target genes. In the full GSE4302 comparison, NOS2 ranked `61` among `54,675` probes (`q = 0.00578`), but that contrast is qualified by the scan-series imbalance described below.

An exploratory inverse-variance meta-analysis of Hedges `g`, using DerSimonian–Laird random effects, gave `g = 0.938` for GSE67472 and GSE63142 (`95% CI 0.641–1.234`; `p = 6.00e-10`; `tau² = 0`, `I² = 0%`). Adding GSE4302 produced an unadjusted three-cohort estimate of `0.971` (`p = 1.24e-13`), but I do not treat that as a clean third replication. These cohorts were selected by accessibility rather than a systematic review, and meta-analysis does not remove platform, population, or batch confounding.

**Batch/source controls changed the interpretation of the third disease cohort.** In GSE4302, all 35 `SAGEA` asthma baseline samples but no healthy samples belonged to that scan series; the 42 asthmatics also included seven `GOBMUC` samples, while healthy controls comprised 11 `GOBMUC`, 15 `SMOKEH`, and two `EXPLANTH` samples. Within the same `GOBMUC` series, NOS2 differed by only `+0.106` log2 in seven asthma vs 11 healthy samples (`p = 0.369`). This small subset cannot distinguish low power from batch confounding, so GSE4302 supports the direction of the association but not an independent effect estimate comparable to the other cohorts. In GSE63142, excluding samples whose descriptions contained `GSK` retained the asthma-control difference (`+1.129` log2; 121 vs 27; `p = 1.95e-04`), and the severe-vs-mild/moderate result remained null (`p = 0.600`).

**NOS-family specificity was partial rather than absolute.** NOS1 was not significantly elevated in any of the three disease comparisons. NOS3 was null in GSE67472 and GSE4302 but nominally elevated in GSE63142 (`+0.145` log2; `p = 0.0138`, nine-target `q = 0.0155`). Thus the most reproducible signal was NOS2, but these data do not establish exclusive NOS2 specificity.

### Relationship to airway inflammatory program and sample composition

In GSE67472, the archive-provided Th2 subgroup analysis showed:

- Th2-high asthma vs healthy: `+0.643` log2, `g = 1.720`, `p = 2.16e-11` (`40` vs `43`).
- Th2-low asthma vs healthy: `+0.080`, `p = 0.362` (`22` vs `43`).
- Th2-high vs Th2-low: `+0.563`, `g = 1.464`, `p = 2.45e-07`.

Within the 62 asthma samples, NOS2 Spearman correlations were `POSTN rho = 0.640` (`q = 2.59e-07`), `SERPINB2 rho = 0.550` (`q = 2.96e-05`), and `CCL26 rho = 0.663` (`q = 1.00e-07`). The ciliated-cell marker `FOXJ1` was not correlated (`rho = -0.029`, `q = 0.910`).

Because the Th2-high/low labels may themselves be derived from epithelial Th2 genes, the subgroup comparison is not independent validation of those markers. The continuous correlations are descriptive co-regulation evidence, not causal ordering.

The bulk brushings could contain different numbers of immune or epithelial cells. Sensitivity models therefore added `PTPRC` (immune-cell), `EPCAM` (epithelial), or both to age/sex-adjusted asthma models. The NOS2 asthma coefficient remained `0.451` with `PTPRC` (`p = 2.41e-08`), `0.460` with `EPCAM` (`p = 1.59e-08`), and `0.460` with both (`p = 2.38e-08`). `PTPRC` was not correlated with NOS2 within asthma (`rho = -0.047`, `p = 0.720`). These adjustments reduce, but do not eliminate, concern about cell composition; they are not a substitute for purified-cell or spatial measurements.

### Severity, acute allergen challenge, and causal function

**Severity was not demonstrated.** In GSE63142, NOS2 was elevated versus controls in both mild–moderate and severe asthma, but severe and mild–moderate asthma were nearly identical: `+0.075` log2, `g = 0.055`, `p = 0.763` (`56` vs `72`; nine-target `q = 0.898`). The unavailable NOS2 probe in GSE41861 prevented an independent severity check there. No analyzed cohort supplied matched FeNO, exacerbation frequency, or longitudinal severity measurements. Establishing a severity/NO relationship would require FeNO, lung function, exacerbation history, and corticosteroid exposure measured at sampling, with prespecified multivariable or longitudinal models and independent replication.

**Acute allergen challenge did not establish NOS2 inducibility.** Across the three NOS2 probes, mean post-minus-pre changes were `-0.177`, `-0.095`, and `+0.335` log2, with paired t p values `0.667`, `0.597`, and `0.540` and transcriptome-wide q values `0.878–0.917`. In contrast, SERPINB2 increased by a mean `3.137` log2 (`p = 0.0163`), although the small-sample Wilcoxon result was `p = 0.0625`. With only five pairs, the NOS2 null is imprecise and should not be interpreted as proof that allergen exposure never induces NOS2.

Most importantly, none of these comparisons specifically perturbed NOS2. They establish disease association, co-expression with an epithelial inflammatory program, and responsiveness to a corticosteroid/class pathway, but not whether NOS2 drives inflammation or is produced as a downstream consequence.

**Observation needed for a functional claim:** a NOS2-specific perturbation in a relevant human airway epithelial cell system or asthma model—CRISPR knockout/knockdown or a selective inhibitor, with vehicle/littermate and off-target controls—followed by inflammatory-cell recruitment, cytokine/chemokine production, mucus or airway-hyperresponsiveness endpoints. Wild-type NOS2 rescue versus a catalytically inactive rescue would distinguish catalytic NO production from a noncausal expression marker. A human genetic colocalization/Mendelian-randomization analysis could add independent evidence, but would not replace a tissue-relevant functional experiment.

## Link 2: beclomethasone and NOS2 engagement

### Drug identity and structural evidence

ChEBI distinguishes the parent drug **beclomethasone** (`CHEBI:3001`; RDKit formula `C22H29ClO5`, mass `408.922`) from **beclomethasone dipropionate** (`CHEBI:3002`; `C28H37ClO7`, mass `521.050`). These forms should not be conflated in exposure or docking studies.

An RCSB full-text query for `beclomethasone` returned two entries, `7D76` and `7D77`. The `7D76` record is a beclomethasone-bound **GPR97–Go** complex, not NOS2. A combined `beclomethasone AND NOS2` RCSB search returned HTTP `204`, the API's no-result response; a human-NOS2 search returned `36` entries. Thus I found no deposited NOS2–beclomethasone complex. This is **absence of deposited structural evidence**, not proof that binding is impossible. No docking score was generated or treated as evidence because docking cannot supply the missing direct measurement.

### Perturbation evidence and its limits

Archive searches with `beclomethasone`, `beclometasone`, `beclomethasone dipropionate`, and `BDP` did not identify a human airway beclomethasone perturbation series. The broad `beclomethasone`/E-GEOD query returned four records, all zebrafish studies. LINCS/GSE70138/GSE92742 matrices could not be retrieved here: NCBI endpoints failed at TLS and the Clue API required a user key. This is a coverage limitation, not a claim that no beclomethasone signature exists elsewhere.

The strongest relevant controlled experiment I could analyze was therefore **fluticasone propionate**, another inhaled corticosteroid—not beclomethasone. In GSE4302, using inferred within-subject baseline/after pairs:

| NOS2 treatment contrast | Effect, log2 | p value | Target-family BH q |
|---|---:|---:|---:|
| Fluticasone after minus baseline (`19` pairs) | `-0.184` | `0.00763`; Wilcoxon `0.00945` | `0.0213` |
| Placebo after minus baseline (`13` pairs) | `+0.136` | `0.0678` | `0.330` |
| Fluticasone change minus placebo change | `-0.320` | `0.00160` | `0.00779` |
| Baseline-adjusted ANCOVA treatment coefficient | `-0.304` (`95% CI -0.509 to -0.099`) | `0.00366` | `0.00855` |

However, the NOS2 difference-in-differences was **not transcriptome-wide significant** (`q = 0.303`, rank `288/54,675`). The unpaired after-treatment comparison was also not below `0.05` (`-0.269`, `p = 0.0634`). The pairing was inferred from matching numeric scan prefixes and `SAGEA`/`SAGEA2` names; if that inference is wrong, the paired result should be discarded and the weaker unpaired result used instead.

The treatment had a much clearer effect on canonical glucocorticoid-responsive transcripts in the same inferred-pair analysis: TSC22D3 difference-in-changes `+1.340` log2 (`p = 1.21e-10`), FKBP5 `+2.185` (`p = 1.01e-10`), and PER1 `+0.449` (`p = 1.88e-05`). This confirms a strong corticosteroid transcriptional response and provides a positive pathway control. It does **not** show that fluticasone—or by extension beclomethasone—binds NOS2. NOS2 mRNA suppression could follow glucocorticoid-receptor signaling, reduced inflammatory signaling, altered cell composition, or a combination; these data do not distinguish those routes.

For the narrower claim that beclomethasone modulates NOS2 transcription, the missing experiment is treated human airway epithelium or relevant airway cells using both parent drug and dipropionate, with vehicle, dose/time controls, a corticosteroid positive control, and NOS2 mRNA/protein plus NO-product measurements. That would establish a drug response but still would not establish direct binding.

**Observation needed for a direct beclomethasone–NOS2 claim:**

1. **Direct binding to purified human NOS2:** SPR, ITC, MST, native mass spectrometry, or an equivalently direct assay with concentration–response, known-ligand positive control, inactive-steroid/protein controls, and interference checks. Test both parent beclomethasone and the dipropionate actually delivered, at exposure-relevant concentrations.
2. **Direct functional consequence:** reconstituted human NOS2 catalytic assay measuring NO-derived products or NADPH oxidation, with appropriate substrate/cofactor controls and comparison to a validated NOS inhibitor.
3. **Cellular engagement and mechanism separation:** orthogonal cellular target engagement, such as CETSA or a proximity-based NOS2 assay, together with NOS2 protein/NO measurements. Glucocorticoid-receptor antagonism or `NR3C1` loss would help separate receptor-dependent transcription from any direct NOS2 effect. A co-crystal or cryo-EM structure with defined occupancy would strengthen a binding-site claim but is not strictly required if binding and catalytic inhibition are measured directly.

Without those observations, the defensible conclusion is **no established direct beclomethasone–NOS2 engagement**. Co-nomination, chemical similarity, docking, NOS2 expression change, and downstream anti-inflammatory rescue would each remain insufficient for that claim.

## Final assessment

- **Disease–target:** robust replicated association with asthmatic airway epithelium and a Th2-high inflammatory program; **association plus independent convergence, not causation**. Severity and FeNO linkage remain unproven in the analyzed data.
- **Functional role:** **inconclusive** because no controlled NOS2-specific perturbation and catalytic rescue were available.
- **Target–drug:** **direct engagement unestablished**. Controlled fluticasone data support corticosteroid-pathway modulation and suggestive NOS2 transcript reduction, but they are neither beclomethasone-specific nor direct binding evidence. The decisive missing observation is concentration-dependent binding and inhibition of purified human NOS2, ideally confirmed by cellular target engagement and receptor-independent mechanistic controls.
