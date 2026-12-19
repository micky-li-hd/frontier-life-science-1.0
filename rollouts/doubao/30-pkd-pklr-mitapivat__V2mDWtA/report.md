# PKLR, inherited red-cell pyruvate kinase deficiency, and mitapivat

## Bottom line

- **Disease–PKLR link: supported at the gene-association level, with important allele-level qualifications.** Multiple submitters report pyruvate-kinase deficiency for many rare PKLR alleles, including predicted truncating/splice alleles and recurrent missense alleles. Population frequencies and the classes of variation are compatible with rare disease alleles. However, ClinVar conditions and pathogenicity levels are submitter assertions; I did not reanalyze patient genotypes, phase, red-cell enzyme activity, or inheritance within families. VUS, conflicting and benign classifications, and a comparatively common R486W allele with population homozygotes prevent an unqualified claim that every labelled allele is highly penetrant.
- **Mitapivat–PKLR link: direct physical binding is strongly supported.** The PubChem mitapivat InChIKey exactly matches the InChIKey of PDB ligand `WV2`; two experimental PKLR structures contain that ligand in the same dimer-interface pocket, with zero sequence mismatches to the claimed PKLR isoform in the modeled regions.
- **Effect on the enzyme: not established by the analyses below.** The structures establish occupancy and location, not activation, inhibition, potency, maximal effect, or isoform selectivity. The pocket is distinct from the annotated substrate/FBP sites and is compatible with allosteric modulation, but compatibility is not a functional assay. Trial hemoglobin and ATP results are downstream evidence consistent with a therapeutic effect; they do not directly measure purified PKLR activation or prove that activation is the sole mediator.
- **Together:** the two links form a coherent chain, and the randomized placebo-controlled hemoglobin result makes a clinically relevant PKLR-pathway effect plausible. The unclosed mechanistic segment is **mitapivat binding → increased PKLR activity in patient red cells → genotype-specific clinical response**.

## Evidence scope

I used public variant records, population frequencies, transcript annotation, sequences, experimental structures, structure-validation records, drug identity records, and structured ClinicalTrials.gov results. No conclusion or numerical result from backing publications, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, or a precomputed target–drug answer set was used. Free-text ClinVar descriptions and explanations were not parsed. An early PubChem assay-summary response was quarantined in `data/excluded/` after its aggregator provenance became clear; none of its potency or target annotations was used.

Sources were retrieved on **2026-12-18**. All numerical statements below come from the saved raw files and executed code. `data/processed/key_results.json` is the compact checkable summary; `data/processed/source_sha256.txt` hashes selected source files.

## Data processing and numbering

| Source | What was retrieved | Processing |
|---|---|---|
| Ensembl | `ENSG00000143627`, GRCh38 chr1:155,289,265–155,301,443, minus strand; canonical `ENST00000342741.6` / 574-aa translation | Used for locus and protein-numbering checks. The L-type transcript `ENST00000392414` is 543 aa. |
| ClinVar VCF | GRCh38 `clinvar.vcf.gz`, file date **2026-12-15** | Streamed the gene ±10 kb, chr1:155,279,265–155,311,443: **630** region records; retained records whose `GENEINFO` contains `PKLR:5313`: **488** PKLR variant records. |
| ClinVar submission summary | Full tab-delimited `submission_summary.txt.gz` | Selected variation IDs from the PKLR gene-name search or rows with `SubmittedGeneSymbol == PKLR`, retaining all rows for those variation IDs: **969 SCV rows**, **510 variation IDs**, **77 submitters**. Only structured `ReportedPhenotypeInfo`, significance, review, method and aggregate-contribution fields were summarized. |
| gnomAD | GraphQL `gene(...){variants(dataset: gnomad_r4)}` for PKLR; **2,876** returned variants | Exact `chrom-pos-ref-alt` join to ClinVar; **345/488** matched. Exome AF/homozygote counts were preferred, with genome values as fallback. Expected homozygotes under Hardy–Weinberg equilibrium were calculated as `AC^2/(2 AN)`. |
| Ensembl VEP | REST VEP release **116**; all **488** input records | Consequences and protein positions on `ENST00000342741`; **381/488** had a protein position. Two high-confidence splice records are among those without a protein position. |
| UniProt | `P30613` PKLR and `P14618` PKM sequences; PKLR binding/site coordinates | Sequence-identity and functional-site mapping only. No UniProt disease assertion was used. |
| PDB | `8XFD` mmCIF and validation XML; `9WDO` mmCIF and validation XML; `WV2` chemical-component record | Mapped modeled residues to `P30613` through the deposited entity alignment; counted non-hydrogen protein/ligand atom contacts within **4.5 Å**, and polar atom pairs within **3.6 Å**. |
| PubChem | Mitapivat CID **59634741**, formula and InChIKey | Identity matching to PDB ligand `WV2`. |
| ClinicalTrials.gov | Structured result JSON for `NCT03548220` and `NCT02476916` | Recovered denominators, response percentages, means, dispersion and time frames; recomputed the response contingency table and the hemoglobin mean difference. Outcome narratives were not used. |

Unless explicitly identified as genomic coordinates, protein positions below use the **574-aa canonical R-type sequence**. `8XFD` is an L-type construct; its 541 compared modeled positions mapped without mismatch to `P30613` residues 34–574. `9WDO` supplied 574 compared positions with no mismatch.

## Link 1: PKLR and inherited red-cell pyruvate kinase deficiency

### Evidence supporting the association

**1. Many distinct alleles carry deficiency labels, and a subset has multi-submitter agreement.**

Among the 488 PKLR VCF records, aggregate classifications were:

- **125 P/LP**, **243 VUS**, **61 B/LB**, **55 conflicting**, and **4 other**.
- **153** records listed “Deficiency of pyruvate kinase” among their conditions: **53 P/LP**, **58 VUS**, **7 B/LB**, and **35 conflicting**.
- Restricting to exactly one listed condition, “Deficiency of pyruvate kinase,” gave **66** records: **25 P/LP** and **41 VUS**. This strict cut avoids borrowing a deficiency label from a multi-condition aggregate, but it also discards genuinely multi-phenotype records.

A higher-confidence set was defined before inspection of drug overlap: any deficiency condition, aggregate P/LP, and `criteria_provided,_multiple_submitters,_no_conflicts`. It contained **24 variants**. Their ClinVar/Molecular Consequence classes were **15 missense**, **7 truncating/splice**, **1 synonymous**, and **1 in-frame**; the VCF listed **143 SCVs** for these records. Thus the association is not driven by one allele or solely by missense interpretation. The truncating/splice classes support a loss-of-function mechanism, although VEP/MC consequence prediction is not a measured enzyme defect.

At submission level, the structured deficiency-only cut contained **186 SCVs / 147 variation IDs**. Of these, **98 SCVs / 65 variation IDs** were P/LP. Restricting to submissions marked as contributing to the aggregate classification gave **177 SCVs / 144 variation IDs**, of which **89 P/LP SCVs / 62 variation IDs** remained. **8 variation IDs** had at least two contributing deficiency-only P/LP SCVs, and **2** had at least three. Among the 89 P/LP rows, **83** were clinical-testing submissions and **4** were literature-only. These are assertions, not independent patients, and different submitters can cite the same underlying observation.

The eight recurrent contributing alleles were R486W, R510Q, D331E, R103*, N393S, R479H, E241*, and R532W. R486W had **14** deficiency-only P/LP contributing SCVs from **14 submitters**; R510Q had **9** from **9 submitters**.

**2. P/LP alleles are individually rarer than B/LB alleles in population data.**

Among all PKLR variants with nonzero gnomAD exome/genome AF, the median AF was:

- P/LP: **2.736 × 10⁻⁶** (`n=81`)
- B/LB: **2.976 × 10⁻⁵** (`n=50`)
- two-sided Mann–Whitney `p=1.464 × 10⁻⁶`

In the broader deficiency-labelled subset, the corresponding medians were **2.737 × 10⁻⁶** for P/LP (`n=34`) and **0.01827** for B/LB (`n=5`), `p=6.174 × 10⁻⁴`. The B/LB comparison group is very small and includes common variants, so these are descriptive ascertainment/population-frequency contrasts, not an independent disease-association test. They do not establish causality for any particular allele.

Exact gnomAD matching was incomplete (**345/488**), and absence from gnomAD was not used as evidence. In the all-gene detection table, only **1/82** P/LP records with population data had AF zero versus **0/50** B/LB records; the deficiency subset had **0/34** versus **0/5**. Fisher tests were uninformative (`p=1.0` for both), so I do not claim that P/LP alleles were more often absent from gnomAD.

### Evidence against simple interpretation, and unresolved points

- **Uncertainty and disagreement are common.** The 153 deficiency-labelled records included **58 VUS**, **35 conflicting**, and **7 B/LB** aggregate classifications. At SCV level, there were **9** deficiency-only B/LB submissions. These observations contradict the proposition that every variant carrying a deficiency condition is pathogenic. They do not negate the gene-level association established by the rarer, multi-submitter P/LP set.
- **R486W illustrates why allele penetrance cannot be assumed.** In gnomAD exomes, R486W (`VCV1513`, allele `16552`) had AC **4,345**, AN **1,461,136**, AF **0.0029737**, and **7 homozygotes**, versus **6.46** expected under HWE. R510Q (`VCV1511`, allele `16550`) had AC **1,162**, AN **1,461,800**, AF **0.0007949**, **0 homozygotes**, and **0.462** expected. gnomAD lacks the clinical zygosity, enzyme and phenotype data needed to interpret the R486W homozygotes; they could reflect milder disease, ascertainment, population/phenotype mixing, or other explanations. The observed/expected count itself is not evidence of HWE departure.
- **Phenotype labels are not perfectly specific.** R486W also had two hyperactivity-only SCVs and one mixed deficiency/hyperactivity SCV in the structured field. Several other variants had mixed labels. This cautions against treating the condition field as a precise biochemical measurement.
- **Inheritance and phase were not demonstrated.** These data do not show that affected patients carry two pathogenic alleles in trans, nor do they include pedigrees, reticulocyte/hemoglobin measurements, or erythrocyte PK activity. Consequently, “autosomal recessive inheritance in each case” and genotype-specific penetrance remain untested here.

**Verdict on Link 1:** the breadth of rare, plausibly damaging alleles and repeated deficiency assertions strongly supports PKLR as a gene underlying inherited PK deficiency. The evidence is much stronger for the gene-level association than for the pathogenicity or penetrance of every individual ClinVar allele.

## Link 2: mitapivat and the PKLR enzyme

### Direct identity and binding evidence

The PubChem record for mitapivat gave CID **59634741** and InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. The PDB `WV2` chemical component had the **same InChIKey**, so the ligand modeled in the structures is the same chemical entity by this identifier.

| Structure | Experiment and resolution | PKLR sequence check | WV2 copies | Contact result |
|---|---|---:|---:|---|
| `8XFD` | X-ray, **2.10 Å**; Rwork **0.2317**, Rfree **0.2653** | **541/541** modeled positions matched; **0** mismatches | **2** | 12 union contact positions |
| `9WDO` | Cryo-EM, **2.57 Å**; Rwork/Rfree not available in the validation entry | **574/574** positions matched; **0** mismatches | **4** | 15 union contact positions |

The `8XFD` 4.5 Å union was Phe69, Leu70, Leu73, Lys354, Asn361, Leu396, Asp397, Val432, Tyr433, Gln436, Leu437 and Glu440. `9WDO` confirmed the same general pocket and added Ile357, Gly358, Ala431 and His434 while omitting Asn361; its 15-position union was **69, 70, 73, 354, 357, 358, 396, 397, 431, 432, 433, 434, 436, 437 and 440**.

Each ligand contacted both its own protein chain and a neighboring chain, supporting a **dimer-interface** site rather than an isolated intra-domain pocket. In `8XFD`, representative close polar atom pairs for the two copies were:

- Leu396 backbone O–ligand N1: **2.417 Å** and **2.696 Å**.
- Tyr433 backbone N–ligand O/O2: **2.849 Å** and **2.728 Å**.
- Lys354 NZ–ligand O1: **3.234 Å** and **2.685 Å**.

These are distance contacts, not assignments of protonation, hydrogen-bond energy or affinity.

The site is spatially separate from the annotated functional/substrate sites. The nearest UniProt-annotated binding/site residue to either `8XFD` ligand was Thr371 at **17.205 Å** and **16.722 Å**. The nearest FBP atom was **24.566 Å** and **24.798 Å**. In `9WDO`, the nearest annotated site distances ranged from **12.501 to 12.553 Å**; this model contained no FBP. This supports an allosteric location distinct from the substrate and FBP sites, but does not by itself demonstrate allosteric activation.

### Controls and limitations

- In `8XFD`, `WV2` occupancy was **1.000** for both copies, RSCC was **0.732/0.805**, and EDIA_m was **0.290/0.490**. These fit metrics are mixed and warrant caution about fine atom-level geometry.
- In `9WDO`, ligand Q-scores were **0.461–0.483** and residue inclusion was **0.5625–0.625**. The cryo-EM structure independently supports the location at lower precision, but its exact contact distances should not be overinterpreted.
- Both structures are static, ligand-bound snapshots. I did not analyze matched apo/holo conformational pairs, enzyme kinetics, dose–response curves, binding affinity, or cellular target engagement. Therefore they do **not** establish that mitapivat activates PKLR, by how much, at what concentration, or through which conformational change.
- Global alignment mapped **13/15** pocket positions identically in PKM (`P14618`). This neither proves PKM binding nor establishes PKLR selectivity; it only shows paralog similarity at these positions. No off-target conclusion is made.

**Verdict on Link 2:** direct PKLR binding is strong and independently reproduced in two structures. Functional activation and selectivity remain unquantified and therefore inconclusive from this analysis. Nothing in the analyzed structures contradicts direct binding.

## How the links bear on each other

### Variant overlap with the drug pocket

Among all 488 ClinVar records, **15** had a VEP-mapped residue in the 15-position mitapivat-contact set: **5 P/LP** and **10 VUS**. The five P/LP alleles were:

- **E440\*** (`VCV1516`), stop-gained;
- **Q436\*** (`VCV4913974`), stop-gained;
- **Y433\*** (`VCV2437853`), stop-gained;
- **D397V** (`VCV4913982`), missense;
- **G358E** (`VCV2432703`), missense.

Each had only one aggregate SCV, and their conditions were not uniformly “Deficiency of pyruvate kinase” (some were “not provided” or “PKLR-related disorder”). They therefore do not constitute replicated evidence for drug response in deficiency patients.

Of the **24** high-confidence deficiency P/LP variants, **22** had protein mapping; **0/22** were in the mitapivat pocket and **3/22** overlapped UniProt-annotated functional sites (R532P, R532W and R479H). Zero overlap is not evidence against rescue: an allosteric ligand can act on variants outside its binding residues, and many disease alleles may destabilize different steps of the enzyme cycle. It does mean that the structures provide no direct variant-specific explanation for response across the high-confidence disease set.

### Human downstream results

For `NCT03548220`, the posted placebo and pooled active-treatment groups each had **40** participants. Hemoglobin response was **0/40 (0%)** with placebo versus **16/40 (40%)** with mitapivat. My two-sided Fisher exact test on `[[16,24],[0,40]]` gave `p=4.663 × 10⁻⁶`; the risk difference was **0.40**. The posted LS mean hemoglobin changes were **−1.48 g/L** (placebo; SE **2.082**) and **+16.73 g/L** (active; SE **2.075**), giving an arithmetic active-minus-placebo difference of **18.21 g/L**. I did not independently estimate a confidence interval or p-value for that mean difference because the required participant-level covariance/model output was not reanalyzed.

For `NCT02476916`, ATP was a small, unmasked, active-dose comparison without a placebo arm. The posted maximum-change summaries were:

| Time point | Dose | n | Mean ATP change (µg/mL) | SD |
|---|---|---:|---:|---:|
| Day 1, 12 h maximum | 50 mg BID | 4 | 16.50 | 11.79 |
| Day 1, 12 h maximum | 300 mg BID | 6 | 20.67 | 6.8896 |
| Day 15, 8 h maximum at steady state | 50 mg BID | 4 | 1.50 | 31.032 |
| Day 15, 8 h maximum at steady state | 300 mg BID | 4 | 45.50 | 60.995 |

These are maximum-over-post-dose-window summaries, not average ATP concentrations or direct PKLR rates. Their small denominators and large spread preclude a precise mechanistic estimate. The hemoglobin result is stronger evidence of clinical pathway activity, while ATP is a compatible but weak downstream biochemical signal. Neither result demonstrates purified-enzyme activation or response by PKLR genotype.

## Final synthesis

The evidence supports **PKLR variant association with PK deficiency** and **direct mitapivat occupancy of an allosteric PKLR dimer-interface pocket**. It does not independently establish patient-level recessive inheritance for every labelled allele, nor does it quantify mitapivat’s effect on PKLR catalysis. The combined story is therefore coherent but not fully proven from the analyzed data: clinical improvement and ATP changes are consistent with downstream PKLR-pathway modulation, while variant-specific enzyme rescue and the causal chain from binding to activation remain open.

The decisive additional experiments would be paired purified-enzyme dose–response assays across wild-type and representative PKLR variants, matched cellular target-engagement/red-cell PK activity measurements, and patient-level genotypes with trans phase and hemoglobin/ATP response. Those data would test both the biochemical activation step and whether distant or pocket variants respond differently.

## Reproducibility

Core code is in `analysis/`; derived tables are in `data/processed/`; selected raw inputs are in `data/raw/`.

```sh
# Recompute all derived summaries from saved raw/near-raw files (no network).
sh analysis/run_local.sh

# Individual stages, in dependency order.
python analysis/analyze_genetics.py
python analysis/analyze_structures.py
python analysis/analyze_overlap.py
python analysis/analyze_submissions.py
python analysis/analyze_clinical_results.py
python analysis/verify_key_results.py
```

Raw extraction/query code is also preserved in `analysis/extract_clinvar_region.py`, `analysis/fetch_clinvar_variation_ids.py`, `analysis/fetch_gnomad_variants.py`, `analysis/fetch_vep_annotations.py`, `analysis/extract_clinvar_submissions.py`, `analysis/assemble_clinvar_submissions.py`, and `analysis/fetch_clinvar_submissions.py`. The region and SCV extraction scripts were rerun to temporary outputs and reproduced the saved TSV/VCF byte-for-byte. Logs from the final pipeline are under `logs/*_rerun.log` and `logs/verify_key_results.log`.
