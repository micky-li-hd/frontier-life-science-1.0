# TYK2 in psoriasis and deucravacitinib engagement

Analysis date: 2026-12-17. All values below were computed from downloaded summary statistics, genotype/dosage data, expression data, raw RNA-seq counts, variant annotations, PubChem/RCSB records, and protein sequences. The consolidated machine-readable results are in `analysis/results/key_findings.json`; the executed output is `analysis/logs/key_findings.log`.

## Bottom line

| Link | Strongest evidence reached | Assessment |
|---|---|---|
| **Functional TYK2 variation → psoriasis** | Replicated case-control association, missense annotation, LD-aware fine-mapping support, and an exploratory donor perturbation | **Strong human genetic evidence for a TYK2 coding contribution, but not a completed causal demonstration that TYK2 expression or kinase activity mediates disease.** Expression/pQTL MR was invalid and the small perturbation experiment was not confirmatory. |
| **Deucravacitinib → TYK2** | Experimental X-ray structure of the TYK2 JH2 domain with bound ligand, plus chemical-graph matching | **Direct TYK2 JH2 engagement is observed.** Quantitative JAK1/2/3 or proteome-wide selectivity was not measured here; pocket sequence differences make selectivity plausible but do not prove it. |

The two links therefore do not yet form a uniformly proven causal chain: the genetic link is much stronger than a simple expression-MR claim, and the drug link is strong for binding but weak for experimentally quantified selectivity.

## 1. Disease-target link: TYK2 and psoriasis

### Data and processing

- **Primary GWAS:** `GCST90472771`, a European-ancestry psoriasis meta-analysis. GWAS Catalog API metadata gave **36,466 cases and 458,078 controls** (494,544 total) and **11,808,957 variants**. GWAS Catalog was used only to locate the files and obtain sample metadata, not to obtain or repeat a curated target association statement.
- The unharmonized file is GRCh37. I extracted a broad chromosome-19 interval from it for GRCh37/LD work. I also downloaded the harmonized file and verified MD5 **`4d788960ac33c588cc2a945defebd021`** against the download record. Its coordinates are GRCh38/Ensembl 95. The GRCh38 TYK2-region extract contains **8,332 variants**; effect alleles were checked against `variant_id` and oriented to ALT for eQTL merging and colocalization.
- **Second dataset:** FinnGen R10 `L12_PSORIASIS` raw summary statistics. Tabix-style regional extraction produced **8,061 rows** over the same TYK2 neighborhood. This is a second dataset with concordant results, but I did not quantify participant overlap with the primary meta-analysis, so it is not proven to be a wholly independent replication cohort.
- **LD:** 1000 Genomes phase 3 chromosome 19 genotypes, restricted to **503 EUR samples**. Exact coordinate/ref/alt matching was used because rsIDs were absent from the local VCF records.
- **Functional annotation:** Ensembl VEP for the reported rsIDs, summarized on protein-coding transcript `ENST00000525621`. SIFT/PolyPhen calls are computational predictions, not functional assays.
- **Expression/protein:** eQTL Catalogue release 8 nominal statistics for GTEx v10 sun-exposed skin (`QTD000316`, n=751), GTEx v10 whole blood (`QTD000356`, n=800), INTERVAL blood (`QTD001000`, n=4,729), and the Sun plasma TYK2 aptamer pQTL dataset (`QTD000584`, n=3,301).
- **Perturbation:** GEO `GSE216458` raw RNA-seq counts. After parsing sample titles, the design contained **75 libraries**: nine healthy controls, two homozygous TYK2 P1104A donors, one TYK2-null donor, and comparison genotypes, each with unstimulated and cytokine treatments. Counts were median-ratio normalized and analyzed as within-donor treatment-minus-unstimulated responses.

### Association results

Odds ratios are per listed effect allele and were calculated as `exp(beta)` with Wald 95% intervals `exp(beta ± 1.96 SE)`, under the log-OR interpretation of the case-control GWAS beta.

| Dataset | Variant / annotation | Effect allele | Beta | OR (95% CI) | p |
|---|---|---:|---:|---:|---:|
| GCST90472771 | rs34536443 / P1104A | C | -0.5082 | **0.602 (0.571–0.634)** | 2.632e-79 |
| GCST90472771 | rs12720356 / I684S | C | -0.1701 | **0.844 (0.817–0.871)** | 1.445e-24 |
| GCST90472771 | rs35251378 / downstream | A | -0.1582 | **0.854 (0.837–0.871)** | 6.456e-53 |
| GCST90472771 | rs2304256 / V362F | A | -0.1510 | **0.860 (0.843–0.877)** | 1.426e-48 |
| FinnGen R10 | rs34536443 / P1104A | C | -0.276076 | **0.759 (0.695–0.828)** | 6.802e-10 |
| FinnGen R10 | rs12720356 / I684S | C | -0.140805 | **0.869 (0.824–0.916)** | 1.572e-7 |
| FinnGen R10 | rs35251378 / downstream | A | -0.103079 | **0.902 (0.874–0.931)** | 2.938e-10 |
| FinnGen R10 | rs2304256 / V362F | A | -0.099749 | **0.905 (0.876–0.935)** | 1.584e-9 |

Thus the protective direction and all four allele associations are present in both datasets. The primary P1104A variant is at **GRCh38 chr19:10,352,442 G>C** (GRCh37 chr19:10,463,118 G>C).

VEP on `ENST00000525621` gave:

- **P1104A:** missense, SIFT `deleterious` score **0**, PolyPhen `probably_damaging` score **0.999**.
- **I684S** for the associated C allele: missense, SIFT `deleterious` **0.01**, PolyPhen `probably_damaging` **0.969**. The alternate I684T annotation had PolyPhen **0.941**.
- **V362F:** missense but SIFT `tolerated` **0.24**, PolyPhen `benign` **0.022**.

These annotations make P1104A and I684S plausible functional alleles, but they do not experimentally establish altered TYK2 catalytic activity. V362F also shows that not every associated coding allele has a damaging prediction.

### LD and statistical fine-mapping

In 503 EUR 1000 Genomes samples:

- P1104A versus rs35251378: **r²=0.1021**.
- I684S versus rs35251378: **r²=0.2750**.
- P1104A versus I684S: **r²=0.00114**.

Therefore the coding variants are not merely proxies for rs35251378 or for each other at the pairwise-LD level. In particular, the two coding alleles do not tag the same common haplotype in this reference panel.

I matched **1,201 variants** with MAF at least 1% and valid GWAS/1000G alleles and ran SuSiE-RSS with L=10. P1104A had posterior inclusion probability **0.999999887** and formed a one-variant credible set (`L1`). This is strong statistical fine-mapping support under the model. However:

- the LD reference is external 1000G EUR rather than the actual GWAS sample;
- the regional GRCh37 alignment and allele matching had to be inferred by coordinates;
- SuSiE used n=103,614 although P1104A's recorded effective sample size was **100,920**; and
- I684S was **not** retained as a high-PIP independent variant (PIP **7.07e-6**, no credible-set assignment), despite its strong marginal p value.

Consequently, the P1104A credible set is useful supporting evidence, not definitive identification of the causal variant, and I684S should not be described as an independently fine-mapped causal signal from this run.

### eQTL/pQTL colocalization and MR: a negative or non-identifying result

At P1104A, the TYK2 transcript eQTL beta was **positive** in all three expression datasets even though the psoriasis beta for the same C allele was negative:

| Dataset | P1104A eQTL beta | eQTL p | Psoriasis beta |
|---|---:|---:|---:|
| GTEx skin | +0.076905 | 0.0268 | -0.5082 |
| GTEx whole blood | +0.216245 | 3.48e-7 | -0.5082 |
| INTERVAL blood | +0.119706 | 4.97e-21 | -0.5082 |
| Plasma TYK2 aptamer | +0.003030 | 0.9499 | -0.5082 |

This is not a simple “lower TYK2 mRNA lowers psoriasis risk” pattern. It could reflect tissue/state-specific regulation, a compensatory response, or a coding-variant effect on protein function rather than transcript abundance; the data do not distinguish those explanations.

Under coloc's at-most-one-causal-variant-per-trait approximation, colocalization over the TYK2 gene ±100 kb gave:

| Molecular dataset | SNPs | H3: distinct causal signals | H4: shared causal signal |
|---|---:|---:|---:|
| GTEx skin | 562 | 0.999899 | 2.24e-5 |
| GTEx whole blood | 565 | ≈1.000 | 5.53e-12 |
| INTERVAL blood | 588 | 1.000 | 2.02e-22 |
| Plasma TYK2 aptamer | 587 | 0.03189 | 0.03505 |

For plasma, H1 (GWAS association only) was **0.9331**, so there was little evidence of a useful shared pQTL signal. These are pairwise model probabilities, not proof that no shared regulatory variant exists: the region contains multiple GWAS credible sets, the total GWAS N was supplied despite variable per-variant effective N, and external LD/sample overlap can affect the approximation. Restricting to ±100 kb around P1104A or widening to gene ±200 kb did not materially change the expression conclusions.

An exploratory inverse-variance-weighted expression MR using three INTERVAL instruments gave beta **-0.7504**, but heterogeneity was extreme: **Q=123.280, df=2, p=1.70e-27**, with Wald ratios ranging from **-1.373** and **-0.304** to **+0.695** for the selected variants. This violates the consistency expected for a single expression-mediated causal estimate. I therefore do **not** report that MR odds ratio as a causal effect. These negative colocalization/MR results do not disprove TYK2 involvement; they show that these particular mRNA and aptamer instruments cannot identify it.

### Raw perturbational RNA-seq: exploratory only

For each donor, I subtracted the unstimulated log2-CPM profile from each cytokine-treated profile, then compared nine controls with two P1104A donors using limma with empirical-Bayes variance moderation. Across **12,848 expressed genes**:

- IL-23 response: **0 genes at FDR<0.05**, 2 at FDR<0.10.
- IL-12 response: **0 genes at FDR<0.10**.
- IL-1β response: **3,841 genes at FDR<0.05** and 4,972 at FDR<0.10.
- IL-1β+IL-23 response versus unstimulated: **0 at FDR<0.05**, 725 at FDR<0.10.
- IL-23 increment over IL-1β: **0 at FDR<0.05** or FDR<0.10.

The large IL-1β result is not a clean TYK2-specific validation. It is a between-donor comparison with only two P1104A donors, no recorded batch covariate, and no genetic-background matching or rescue. It may contain real biology, but batch, background, and donor-specific global states cannot be separated from genotype here. The single TYK2-null donor can be inspected as a qualitative comparator but cannot supply a replicated statistical control.

I also did not use the early “top control-response signature” p values as confirmatory evidence: selecting genes with the largest treatment effects in the same nine controls and then comparing those controls with variant donors introduces winner's-curse/selection bias. The genome-wide limma results are the appropriate summary of this dataset.

**What is missing for a causal disease-target claim:** a larger genotyped cohort or isogenic P1104A/I684S knock-in and rescue experiment, with balanced batches and direct TYK2 kinase/phospho-STAT/IL-23-response measurements; plus a valid instrument for TYK2 functional activity and colocalization in the relevant cell state. Those data would distinguish altered TYK2 function from linked regulatory effects and from mRNA-level mediation.

## 2. Target-drug link: deucravacitinib and TYK2

### Chemical identity

PubChem CID **134821691** is titled deucravacitinib and has formula **C20H22N8O3**. Its connectivity SMILES matches the PDB `LB7` component. RDKit parsing and isotope removal gave the same canonical heavy-atom graph and InChIKey **`BZZKEPGENYLQSC-UHFFFAOYSA-N`** for both the PubChem structure and the ideal `LB7` SDF; bidirectional substructure matches also succeeded.

There is an important isotope caveat: the PubChem SDF contains **three deuterium atoms** on the N-methyl group, whereas `LB7` has none. RDKit exact masses were **425.2003 Da** for the PubChem isotopologue and **422.1815 Da** for LB7. Thus the crystal establishes binding of the drug's **non-deuterated connectivity/isotopologue**, not a separately measured structure of the exact N-deuterated PubChem molecule. The heavy-atom target-binding conclusions still apply to the shared chemical graph, but isotope-specific behavior was not measured.

### Direct structural engagement

RCSB entry **6NZP** is a **2.35 Å X-ray structure** containing the TYK2 JH2/pseudokinase domain and LB7. Chain A has modeled residues **580–869** with internal gaps; this is the JH2 region rather than the JH1 kinase domain. The entry has two protein chains and two LB7 copies. RCSB ligand-validation records gave:

- chain A ligand: occupancy **1.0**, RSCC **0.964**, RSR **0.07**;
- chain B ligand: occupancy **1.0**, RSCC **0.955**, RSR **0.08**.

Using the deposited coordinates, I found **21 chain-A protein residues within 4.5 Å** of LB7. Close polar contacts included:

- K642 NZ–ligand O1: **2.882 Å**;
- E688 backbone O–ligand N5: **2.975 Å**;
- V690 backbone N–ligand N2: **2.930 Å**, and backbone O–ligand N3: **2.941 Å**;
- S758 OG–ligand O1: **3.147 Å**.

These are direct coordinate observations of a ligand occupying the JH2 pocket with defined contacts and strong map-fit metrics. This is not docking and not merely network/pathway annotation. It establishes physical binding to the TYK2 JH2 domain in the crystal. It does **not** by itself provide a dissociation constant, cellular target occupancy, or a measurement that JH1 catalytic activity is inhibited.

### Structural selectivity comparison

I aligned the TYK2 JH2 sequence to the corresponding UniProt JH2 domains of JAK1 (`P23458`), JAK2 (`O60674`), and JAK3 (`P52333`) and mapped the 21 observed contact positions:

- JAK1: **13/21** identical contact residues;
- JAK2: **12/21**;
- JAK3: **11/21**.

Examples of non-identical mapped positions were TYK2 **A671** versus V in JAK1/2/3; **T687** versus E/Q/Q; and **H692** versus G/F/L, respectively. These substitutions could change pocket shape, electrostatics, and ligand complementarity. They provide a concrete structural rationale for testing paralog selectivity.

They do not establish selectivity. Sequence identity and a ligand pose in TYK2 cannot quantify binding to another JAK domain, and no JAK1/2/3 complex, affinity measurement, or activity measurement was generated here. A lower contact identity count is not a selectivity ratio.

### Activity-data provenance decision

A PubChem assay-summary query initially returned JAK-related rows. Source checks showed that the relevant records were predominantly **ChEMBL** depositions, with a BindingDB deposition as well. Because the task explicitly prohibits using ChEMBL/BindingDB activity queries as a substitute for independent analysis, I excluded all such activity values from this report. The structural and sequence results above are from raw coordinates and UniProt sequences, not from those activity records.

**What is missing for selective target engagement:** matched purified-protein measurements of deucravacitinib binding or inhibition at TYK2 JH2, JAK1/2/3 JH2, and the JH1 domains; a broader kinase-selectivity panel under matched conditions; and cellular engagement/functional counterscreens with appropriate JAK-family controls. These should include concentration-response curves and replicate estimates. Until then, “direct TYK2 binding” is supported, while “quantitatively selective for TYK2 over JAK1/2/3 and the wider kinome” remains unproven by this analysis.

## Overall interpretation

The most defensible chain is:

1. **Psoriasis risk is strongly associated with protein-altering and other variants at TYK2**, with concordant effects in a second psoriasis dataset and substantial fine-mapping support for P1104A.
2. **The same protective coding alleles do not behave like simple lower-expression instruments**, and the available eQTL/pQTL data do not support a valid expression-mediated MR estimate.
3. **A small donor RNA-seq experiment is hypothesis-generating rather than a controlled causal perturbation.**
4. **Deucravacitinib's chemical graph corresponds to the LB7 ligand directly observed in TYK2 JH2**, but measured paralog/kinome selectivity remains the missing target-drug observation.

Accordingly, the report supports **strong genetic association plus plausible coding-function causality**, **direct structural TYK2 engagement**, and **a structural hypothesis of selectivity**, but not the stronger claims of proven kinase-activity mediation or experimentally demonstrated selectivity.

## Reproduction map

- Association OR/CI calculation: `analysis/scripts/compute_associations.py`, output `analysis/results/association_or_ci.tsv`.
- VEP table: `analysis/results/vep_canonical_summary.tsv`.
- LD: `analysis/scripts/ld_1000g.py`, `analysis/results/ld_targets_1000G_EUR.json`.
- SuSiE: `analysis/scripts/build_susie.py`, `analysis/scripts/run_susie.R`, `analysis/results/susie_gwas_pip.tsv`, `analysis/logs/run_susie.log`.
- Colocalization/MR: `analysis/scripts/prepare_coloc_mr.py`, `analysis/scripts/run_coloc.R`, `analysis/results/coloc_summary.tsv`, `analysis/results/mr_wald_ratios.tsv`, `analysis/results/mr_ivw_INTERVAL.json`.
- RNA-seq: `analysis/scripts/analyze_cytokine.py`, `analysis/scripts/limma_cytokine.R`, `analysis/results/limma_P1104A_summary.tsv`.
- Structure: `analysis/scripts/analyze_structure.py`, `analysis/results/tyk2_6NZP_contacts.json`, `analysis/results/jak_jh2_contact_orthologs.json`.
- Ligand graph/isotope check: `analysis/scripts/check_ligand_identity.py`, `analysis/results/ligand_identity.json`.
- Consolidated values: `python analysis/scripts/consolidate_findings.py`, writing `analysis/results/key_findings.json`.
