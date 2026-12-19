# BUB1 in malignant pleural mesothelioma and BAY-1816032 engagement

**Date:** 2026-12-17  
**Compound status:** BAY-1816032 is a **preclinical** compound. No clinical efficacy or approval is inferred here.

## Bottom line

The full published chain is **not established by the public raw data analyzed here**. The strongest result is direct structural engagement: BAY-1816032 is present in an experimental co-crystal with the human BUB1 kinase domain. In contrast, BUB1 knockout effects are broad across cancer cell lines, and the available data do **not** show an MPM-selective dependency or a matched dependency advantage over normal mesothelial cells. Direct SAC dysfunction and aneuploidy causation were not measured.

| Link | Evidence obtained | Strongest level reached | Assessment |
|---|---|---|---|
| BUB1 dependency in MPM | Two DepMap CRISPR releases, 18 and 21 screened MPM models | Perturbation with normalization and positive/negative controls | BUB1 is broadly depleted, but not selectively stronger in MPM; matched normal mesothelial dependency is absent |
| Dependency versus normal mesothelium | Model audit and nonmesothelial noncancerous comparators | Indirect comparison only | **Unresolved**: no normal/immortalized mesothelial model with a BUB1 effect score was available |
| SAC and aneuploidy link | Expression, copy-number burden, co-dependency, and controlled BUB1-knockout RNA-seq | Association plus a perturbation/control transcriptome | No robust MPM association; no direct SAC-function or chromosome-count measurement |
| BAY-1816032 binding BUB1 | 2.0 Å X-ray co-crystal and contact analysis | **Direct structural measurement** | Yes: CVQ/BAY-1816032 occupies the BUB1 ATP-pocket region |
| BAY-1816032 inhibition | Pose comparison with ADP-bound BUB1 | Structural inference | Inhibition is plausible, but no IC50, Ki, affinity, kinetics, or substrate-phosphorylation measurement was obtained |

All quantitative statements below come from commands and saved outputs under `analysis/`. I did not use article-reported hit lists, effect sizes, IC50s, or pathway answer sets as evidence.

## Data and processing

- **DepMap 22Q2:** `CRISPR_gene_effect.csv` (1,086 models × 17,386 gene columns), `sample_info.csv`, `CCLE_expression.csv`, `CCLE_segment_cn.csv`, and control lists. Chronos scores are copy-number-corrected and scaled so nonessential genes center near 0 and common essentials near -1, according to the release README.
- **DepMap 24Q4:** `CRISPRGeneEffect.csv` (1,178 × 17,916) and `Model.csv` (2,105 annotated models). This is a current-release sensitivity analysis, not an independent cell-line collection.
- **Perturbation RNA-seq:** ENA project `PRJNA1240315`, 12 paired-end libraries: H2052, H2452, and H28, each with two BUB1-knockout and two Renilla-knockout samples. I streamed the first **2,000,000 read pairs per library**, rather than downloading approximately 80 GB of complete FASTQs. This fixed-prefix sampling is a limitation because it is not random sampling across each flow cell. The GEO series linked to these runs, `GSE292620`, listed only three per-line RNA-seq count files in its public supplemental directory, not a CRISPR-screen count matrix (`analysis/results/gse292620_supplemental_listing.md`).
- **RNA quantification:** GENCODE 44 transcript FASTA, Salmon 1.10.3 with selective alignment and automatic library-type detection, transcript-to-gene-symbol aggregation, and rounding of estimated gene counts. Twelve samples had 251,955 transcript rows and finite `NumReads`; mapping rates were **72.69–84.76%**.
- **Structure and chemical identity:** RCSB `6F7B` for the BAY-1816032 co-crystal, `5DMZ` for ADP-bound BUB1, UniProt `O43683` for domain mapping, and PubChem CID `118958833` for an independent BAY-1816032 identity record.
- Source URLs, byte sizes, and SHA-256 hashes for major raw files are in `analysis/results/data_manifest.json` and `analysis/results/sources.json`.

## 1. Disease-target link

### BUB1 is broadly required, but not MPM-selective in DepMap

MPM models were identified by `lineage=lung` and `lineage_subtype=mesothelioma` in 22Q2, and by `OncotreePrimaryDisease=Pleural Mesothelioma` in 24Q4. Bootstrap intervals are 10,000-resample percentile intervals for the mean difference.

| Comparison | n group / reference | BUB1 mean, group | BUB1 mean, reference | Mean difference (95% CI) | Welch p |
|---|---:|---:|---:|---:|---:|
| 22Q2 MPM vs all other models | 18 / 1,068 | -0.822 | -0.812 | -0.009 (-0.086 to 0.073) | 0.829 |
| 22Q2 MPM vs noncancerous models | 18 / 8 | -0.822 | -0.834 | +0.012 (-0.207 to 0.236) | 0.921 |
| 24Q4 MPM vs all other models | 21 / 1,157 | -0.831 | -0.834 | +0.003 (-0.050 to 0.054) | 0.913 |
| 24Q4 MPM vs noncancerous models | 21 / 14 | -0.831 | -0.837 | +0.005 (-0.108 to 0.116) | 0.928 |

A negative score means stronger depletion after knockout. Using **-0.5 only as a descriptive cutoff**, all 18 22Q2 MPM models and all 21 24Q4 MPM models scored below -0.5; four and two, respectively, scored below -1. These are not dependency probabilities. The 22Q2 MPM median was -0.854, while the median common-essential and nonessential control scores in those same MPM models were -1.036 and -0.007, respectively.

The genome-wide Welch scan also gave no evidence that BUB1 was selectively different in MPM: BUB1 BH-adjusted q = **0.948** among 17,386 tested genes in 22Q2 and q = **0.981** among 17,787 in 24Q4. In 22Q2 growth/global-essentiality adjustment, the MPM coefficient for BUB1 effect was -0.0077 (p = 0.844; n = 957 with growth data), whereas the per-model common-essential median was strongly associated with BUB1 effect. Thus the near-zero MPM difference is not explained by a simple growth-rate adjustment.

The eight and fourteen noncancerous comparators were diverse, predominantly nonmesothelial immortalized/fibroblast models. Their similar means do **not** establish normal-mesothelial sparing, and their wide intervals leave room for a moderate difference. The model audit found **zero** normal or immortalized mesothelial models with BUB1 effect scores in 22Q2 and zero annotated noncancerous mesothelial models in 24Q4. A separate Sanger Cell Model Passports audit of 1,984 models found no known normal mesothelial line and only one pleural-mesothelioma model with CRISPR data availability (`analysis/results/sanger_mesothelial_control_audit.json`). Two 22Q2 lung-fibroblast entries carry a mesothelioma term only in `Cellosaurus_NCIt_disease`; they have no CRISPR effect row and were not treated as mesothelial controls.

**Conclusion:** there is perturbation evidence of broad BUB1 dependency in MPM cells, but not of selective MPM dependency. The specific claim “MPM > normal mesothelial selectivity” remains untested in these data. A matched normal-mesothelial observation is required, not another cancer-cell-line comparison.

### SAC and aneuploidy: associations are weak or absent in MPM

I constructed an a priori SAC expression score from `BUB1B`, `BUB3`, `MAD1L1`, `MAD2L1`, and `CDC20`, excluding BUB1 itself, and a proliferation score from `MKI67`, `CCNB1`, `CDK1`, `AURKB`, `PLK1`, `TOP2A`, and `BIRC5`. Across the 18 expression- and CRISPR-matched MPM lines:

- BUB1 effect versus SAC expression: Spearman rho = **-0.228**, p = **0.363**; after proliferation-rank adjustment rho = **+0.041**, p = **0.871**.
- BUB1 effect versus BUB1 mRNA: rho = **-0.346**, p = **0.160**; proliferation-adjusted rho = **-0.220**, p = **0.381**.
- BUB1 effect versus proliferation expression: rho = **-0.276**, p = **0.268**.

Copy-number burden was calculated from autosomal segments with at least 10 probes. For each model I normalized segment log-ratios to the length-weighted modal ratio and calculated both genome-wide absolute deviation and the number of chromosomes whose length-weighted mean deviated by more than 0.2 log2 units. These are copy-number instability proxies, not direct chromosome counts. In MPM:

- Genome-wide CN burden versus BUB1 effect: rho = **+0.106**, p = **0.675**, bootstrap 95% CI **-0.325 to 0.523**.
- Altered-chromosome count versus BUB1 effect: rho = **+0.305**, p = **0.218**, bootstrap 95% CI **-0.162 to 0.689**.

The intervals are wide and do not establish either absence or presence of a moderate MPM association.

Across 1,000 expression/CN-matched all-cancer models, higher CN burden had a weak association with more negative BUB1 effect: rho = **-0.147**, p = **2.88 × 10^-6**, bootstrap 95% CI **-0.206 to -0.089**. The direction was similar within Broad WES (rho = -0.100, n = 527), Broad WGS (-0.168, n = 303), and Sanger WES (-0.177, n = 166), arguing against a single sequencing-source artifact. This is a **weak pan-cancer association**, not an MPM-specific or causal aneuploidy result.

Among five SAC-gene CRISPR co-dependencies in MPM, only MAD2L1 was nominally correlated with BUB1 effect (rho = -0.509, p = 0.031), and it did not survive five-test BH correction (q = **0.155**). Other SAC correlations were also non-significant. Co-essentiality is not a direct assay of SAC function.

### Controlled BUB1-knockout RNA-seq confirms perturbation, not a specific SAC defect

The DESeq2 model was `~ cell_line + replicate + condition`, with the contrast BUB1 knockout versus Renilla knockout. It tested 15,513 genes. BUB1 mRNA decreased by log2FC = **-1.387** (padj = **1.35 × 10^-5**), with negative line-specific effects in H2052 (-2.554), H2452 (-0.849), and H28 (-0.867). Within-line KO/control Spearman correlations were 0.935–0.962, indicating broadly similar transcriptomes despite perturbation.

There were **159** genes with padj < 0.05 and absolute log2FC ≥ 1: 115 up and 44 down. CDKN1A increased by log2FC = **+1.354** (padj = **7.0 × 10^-5**) in the combined model and was positive in all three lines.

The five downstream SAC genes had a median log2FC of **-0.637**, versus +0.041 for other genes (Mann–Whitney p = **0.0168**). However, the proliferation set was also down (median -0.586 versus +0.042; p = **0.000349**), and H2052 showed the strongest responses. In the sensitivity model excluding H2052, BUB1 remained reduced (log2FC = -0.865, padj = 0.00313) and CDKN1A remained induced (+1.445, padj = 0.00502), but the downstream SAC-set signal weakened (median -0.198, p = **0.139**) and the proliferation-set signal disappeared (p = **0.372**). No individual downstream SAC gene remained significant in that sensitivity model.

Therefore, the RNA-seq provides **perturbation with matched controls** and evidence of BUB1 transcript reduction plus a stress/cell-cycle response. It does not establish a durable, line-independent SAC transcriptional signature, and transcription is not a functional checkpoint assay. It also does not distinguish direct BUB1 effects from secondary arrest, adaptation, or cell-composition changes.

**What is missing for the mechanism claim:** direct measurements of mitotic arrest and checkpoint maintenance after nocodazole/monastrol or kinetochore challenge, MAD2/BUBR1 localization, mitotic duration, chromosome segregation errors, micronuclei, and chromosome counts or single-cell karyotypes before and after BUB1 perturbation. Wild-type versus kinase-dead BUB1 rescue would be needed to separate kinase inhibition from BUB1’s protein-interaction/scaffold functions.

## 2. Target-drug link

### Direct binding is supported by an experimental structure

`6F7B` is an X-ray structure at **2.0 Å** of human BUB1 residues **726–1085** aligned to UniProt `O43683`; this includes the annotated kinase domain at residues **787–1085**. Refinement metadata include Rwork = **0.1983**, Rfree = **0.2537**, zero Ramachandran outliers in the deposited summary, and clashscore **1.57**. The bound component `CVQ` has formula **C27H24F2N6O4**; its InChIKey `QVOGVAVHOLLLAZ-UHFFFAOYSA-N` exactly matches PubChem CID `118958833` for BAY-1816032, so the assignment does not rely solely on the structure title. Its mean atomic B-factor was 27.2 Å² and deposited occupancy was 1.0; these are descriptive, not affinity measurements.

My coordinate analysis found **20 residues with at least one ligand atom within 4 Å**. Close N/O contacts included:

- MET850 backbone O to CVQ O27: **2.55 Å**;
- TYR869 backbone N to CVQ N33: **2.94 Å**;
- ATP-binding residue LYS821 NZ to CVQ N1: **3.10 Å**.

These distances are compatible with polar interactions; hydrogen-bond assignment was not separately refined. UniProt annotates LYS821 and the 793–801 region as ATP-binding. Superposition with ADP-bound `5DMZ` used **337 Cα atoms** with **1.20 Å RMSD**. The transformed ADP and CVQ volumes overlapped substantially (minimum inter-ligand atom distance **0.49 Å**; median nearest-atom distance **1.70 Å**), consistent with occupancy of the same nucleotide-binding pocket after superposition.

This is **direct structural evidence of binding**, substantially stronger than docking. It is not a measured Kd, residence time, or kinetic competition experiment, and the ADP comparison alone does not prove ATP-competitive inhibition.

### Inhibition remains to be measured

No raw purified-kinase dose–response or cellular BUB1-phosphorylation assay was analyzed. Consequently, this report does **not** assign an IC50/Ki or claim pathway inhibition at a particular concentration. Needed observations are:

1. purified BUB1 kinase-domain activity over a BAY-1816032 concentration series with defined ATP and substrate, yielding a reproducible IC50 and mechanism-of-inhibition test;
2. direct affinity/kinetics if “binding affinity” is to be stated (SPR, ITC, MST, or equivalent);
3. cellular target engagement and proximal inhibition, such as BUB1-dependent substrate phosphorylation, NanoBRET/CETSA, or a validated mitotic checkpoint readout;
4. kinase-selectivity controls and rescue with wild-type versus inhibitor-resistant or kinase-dead BUB1;
5. BAY-1816032 phenocopy of the relevant BUB1-depletion phenotype in MPM and comparison with nonmalignant mesothelial cells.

The last two are essential because CRISPR removal of BUB1 does not by itself show that pharmacological inhibition of its kinase domain will reproduce the knockout phenotype.

## Reproduce and inspect

```sh
cd /app
python analysis/depmap_analysis.py
python analysis/control_coverage_audit.py
python analysis/structural_analysis.py
python analysis/verify_ligand_identity.py
python analysis/quantify_ena.py --reads 2000000 --threads 6
python analysis/bub1_rna_deseq.py
python analysis/bub1_rna_sensitivity.py
```

Key outputs:

- `analysis/results/depmap_summary.json`
- `analysis/results/depmap_control_medians.json`
- `analysis/tables/mpm_vs_other_genome_wide_24q4.csv`
- `analysis/tables/bub1_sac_aneuploidy_correlations.csv`
- `analysis/results/association_bootstrap.json`
- `analysis/results/normal_mesothelial_control_audit.json`
- `analysis/results/sanger_mesothelial_control_audit.json`
- `analysis/tables/bub1_ko_deseq2_all_genes.csv`
- `analysis/results/bub1_rna_deseq_summary.json`
- `analysis/results/bub1_rna_without_H2052_summary.json`
- `analysis/results/structural_summary.json`
- `analysis/results/ligand_identity.json`
- `analysis/results/adp_cvq_structural_comparison.json`
- `analysis/tables/rna_all_sample_qc.csv`
- `analysis/results/data_manifest.json`
