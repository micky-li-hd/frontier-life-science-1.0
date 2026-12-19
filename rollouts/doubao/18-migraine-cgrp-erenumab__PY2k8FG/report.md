# Rebuilding the CGRP genetics and erenumab evidence chain

**Analysis date:** 2026-12-18. All numerical results below were computed in this workspace from downloaded summary statistics, genomic coordinates, eQTL tables, antibody annotations, and PDB coordinates. Commands and logs are under `/app/analysis/logs/`; machine-readable results are under `/app/analysis/tables/`.

## Bottom line

| Link | Strength established here | Conclusion |
|---|---|---|
| Migraine ↔ `CALCA`/`CALCB` | Locus-level association with inconsistent cross-cohort replication | The older multiethnic meta-analysis has a genome-wide significant signal in the tandem `CALCA`/`CALCB` region. A newer UKB set and FinnGen show the same direction at the lead variants but much weaker evidence; the UKB–FinnGen exploratory meta-analysis is only nominally significant. Physical overlap cannot assign the signal specifically to `CALCA` rather than `CALCB`. |
| Migraine ↔ `CALCRL`/`RAMP1` | No genome-wide association; eQTL colocalization negative | Neither `CALCRL` nor `RAMP1` has a variant with `P < 5×10⁻⁸` in the tested gene-centered windows. Strong `CALCRL` expression QTLs do not colocalize with the migraine signal. These data do **not** establish `CALCRL` as a migraine-risk gene. |
| Erenumab ↔ CALCRL/RAMP1 | Direct experimental structural evidence | The premise that no public antibody–receptor co-crystal exists is too broad for the extracellular domain: PDB `6UMG` is a 2.7 Å X-ray structure of the erenumab Fab bound to `CALCRL` and `RAMP1`. Both crystallographic copies have a large native-receptor interface. This is direct observation of binding, not docking. |
| Erenumab → blocked CGRP signalling | Strong structural competition inference, not a measured signalling endpoint | The Fab footprint overlaps most of the CGRP-binding surface on `CALCRL`/`RAMP1`, and superposition with two CGRP-bound receptors produces extensive peptide–Fab steric clashes. That supports competitive blockade. No public raw CGRP-induced cAMP/β-arrestin dose-response dataset was found, so functional antagonism was not independently measured here. |

The two links therefore do **not** converge genetically at `CALCRL`: the drug has strong direct target-engagement evidence, while the human-genetic support for the receptor locus is weak. The ligand-region association is not evidence that erenumab's receptor is itself a migraine GWAS gene.

## Data and processing

### Migraine GWAS

GWAS Catalog study metadata were used only to locate downloadable summary-statistic files; curated association results were not queried or used.

| Dataset | Sample/cohort information in the metadata | Processing |
|---|---|---|
| `GCST90000016` | GERA + UKB multiethnic meta-analysis. European component: 26,052 cases and 487,214 controls; additional East Asian, Hispanic/Latin American, African, South Asian, and admixed samples are listed. | Downloaded indexed harmonized GRCh38 rows by tabix. The file supplies p-values and odds ratios but not harmonized beta/SE. For direction checks, `beta = log(OR)` and `SE = |log(OR)/z|` were inferred from the two-sided p-value. |
| `GCST90468142` | UKB, 394,626 European-ancestry individuals. The metadata do not provide a case/control split. | Harmonized GRCh38 summary statistics; beta, SE, allele frequency, and p-value parsed directly. The complete 422,994,763-byte file was downloaded and its published MD5 `49d79666b10702b23814f214f1042b5f` verified. |
| FinnGen R11 `G6_MIGRAINE` | Finnish migraine GWAS; raw summary statistics from `finngen-public-data-r11`. | Queried with the public `.tbi` index. Chromosome/position/allele concordance with the harmonized GWAS rows was checked at the reported variants. Beta is per ALT allele. |

`GCST90000016` and `GCST90468142` both contain UKB, so their results were not naively meta-analyzed. `GCST90468142` and FinnGen were treated as non-overlapping for an exploratory fixed-effect analysis at prespecified reported leads.

### Genomic windows, LD, and eQTLs

Ensembl release coordinates for GRCh38 were fetched from the Ensembl REST API. The principal gene bodies are:

- `CALCA`: chr11:14,966,622–14,972,357; `CALCB`: chr11:14,904,997–15,083,701. `CALCA` lies inside the much longer `CALCB` genomic span, so gene-body overlap does not uniquely assign variants between them.
- `CALCRL`: chr2:187,341,946–187,448,506.
- `RAMP1`: chr2:237,858,893–237,923,438.
- `CALCR`: chr7:93,424,486–93,575,738 was also queried as a related receptor control.

For each gene, all rows in gene-body ±0, 50 kb, 100 kb, 250 kb, 500 kb, and 1 Mb windows were retained. The tables emphasize ±100 kb and ±500 kb. “Bonferroni P” is the lead p-value multiplied by the number of parsed variants in that window, capped at 1; it is deliberately conservative because variants are correlated and is reported only as a regional diagnostic, not as an independent-test count.

LD was calculated from 503 EUR samples in 1000 Genomes phase 3. Approximate two-SNP conditioning used `z_j|k = (z_j - r_jk z_k)/sqrt(1-r_jk²)`.

Cis-eQTL summary statistics came from GTEx v10 as uniformly reprocessed in eQTL Catalogue release 8. Four tissues with relevant expression were tested: tibial artery (`QTD000141`, n=689), hypothalamus (`QTD000186`, n=256), spinal cord (`QTD000201`, n=203), and tibial nerve (`QTD000286`, n=667). No trigeminal ganglion, dorsal-root ganglion, trigeminal nucleus, dural, or meningeal dataset matched the searched metadata terms. Colocalization used a Python reimplementation of the `coloc.abf` Wakefield approximate Bayes-factor equations with `W=0.2²` for case-control GWAS, `W=0.15²` for expression QTLs, default priors `p1=p2=10⁻⁴`, `p12=10⁻⁵`, and ±100 kb and ±500 kb gene-centered windows. This is the single-causal-variant ABF colocalization model, not a causal-mediation test.

### Structures and antibody identity

RCSB PDB entries were located through the PDB search/data APIs. IMGT/mAb-DB entry `AbId=618` independently maps INN **erenumab** to `6UMG`–`6UMJ`. SEQRES heavy- and light-chain sequences are identical across the receptor-bound `6UMG` Fab and the three unbound entries `6UMH`–`6UMJ` (237 and 216 residues, respectively).

`6UMG` contains two Fab–CALCRL/RAMP1 copies. Protein atoms within 4.5 Å and 3.5 Å were counted, and Shrake–Rupley solvent-accessible surface area was calculated with 200 points per atom. UniProt `Q16602` and `O60894` verified receptor numbering. Two modeled CALCRL residues, Gly21 and Ser22, differ from native UniProt Thr21 and Ala22 and were excluded from the native-interface summary.

For CGRP-overlap modeling, CALCRL ECD Cα atoms common to `6UMG` and each target structure were superimposed with the Kabsch method. The transformation was applied to CGRP chain P. Targets were `7KNU` (CGRP-bound receptor) and `6E3Y` (active Gs–CGRP receptor). Receptor residues within 4.5 Å of CGRP were compared with the antibody epitope by residue number.

## Results

### 1. Migraine genetics at the ligand and receptor loci

The ±100 kb regional results are:

| Gene-centered region | Dataset | Variants | Minimum P | Regional Bonferroni P | Variants P<5×10⁻⁸ |
|---|---|---:|---:|---:|---:|
| `CALCA`/`CALCB` | `GCST90000016` | 458 | 7.683×10⁻¹⁰ | 3.519×10⁻⁷ | 17 |
| `CALCA`/`CALCB` | `GCST90468142` | 706 | 6.570×10⁻⁵ | 0.04638 | 0 |
| `CALCA`/`CALCB` | FinnGen R11 | 1,212 | 1.132×10⁻⁴ | 0.1372 | 0 |
| `CALCRL` | `GCST90000016` | 901 | 0.01085 | 1 | 0 |
| `CALCRL` | `GCST90468142` | 1,284 | 0.00109 | 1 | 0 |
| `CALCRL` | FinnGen R11 | 2,056 | 2.059×10⁻⁴ | 0.4232 | 0 |
| `RAMP1` | `GCST90000016` | 936 | 0.009328 | 1 | 0 |
| `RAMP1` | `GCST90468142` | 1,240 | 0.00486 | 1 | 0 |
| `RAMP1` | FinnGen R11 | 2,042 | 4.879×10⁻⁴ | 0.9962 | 0 |

At ±500 kb, the minimum `CALCRL` p-values were 0.00638 (`GCST90000016`), 1.370×10⁻⁴ (`GCST90468142`), and 1.232×10⁻⁴ (FinnGen); none approached genome-wide significance after accounting for the number of variants. `RAMP1` ±500 kb minima were 0.001788, 1.940×10⁻⁴, and 2.211×10⁻⁴, respectively. `CALCR` likewise had no genome-wide significant variant.

As a positive-control and calibration check, the complete newer file contained 12,781,523 lines including the header and 12,781,522 valid variant p-values; 762 variants with `P<5×10⁻⁸`; distance sorting produced 13 rough 1 Mb-clumped leads. Median chi-square genomic inflation was λ=1.082 over all valid variants and λ=1.107 among 8,949,450 variants with MAF≥0.01. None of the 762 genome-wide significant variants lay within ±1 Mb of `CALCA`, `CALCB`, `CALCRL`, `RAMP1`, or `CALCR`. The dataset therefore detects strong migraine loci elsewhere, although the simple distance clumping is not an LD-based independent-locus definition and λ can include polygenic signal as well as confounding.

The principal `CALCA`/`CALCB` variants show direction concordance but unequal strength:

| Variant and aligned effect allele | `GCST90000016`: OR, P | `GCST90468142`: beta, P | FinnGen: beta, P |
|---|---:|---:|---:|
| `rs1496162`, G | 1.0582, 7.683×10⁻¹⁰ | 0.04745, 1.740×10⁻⁴ | 0.01830, 0.07992 |
| `rs5242`, A | 1.0571, 3.366×10⁻⁹ | 0.04995, 1.120×10⁻⁴ | 0.01941, 0.07890 |
| `rs7121833`, A | 1.0528, 1.185×10⁻⁷ | 0.05368, 6.570×10⁻⁵ | 0.01278, 0.2572 |
| `CALCRL` `rs840568`, G | 0.9762, 0.01085 | -0.04226, 0.00109 | 0.000341, 0.9725 |

In the newer UKB set, the lead `rs7121833` and the older lead `rs1496162` have 1000 Genomes EUR `r²=0.623`; `rs5242` has `r²=0.463` with `rs7121833`. Approximate conditioning on `rs7121833` gave `P=0.336` for `rs1496162` and `P=0.125` for `rs5242`. Thus the multiple significant rows in the older study should not be counted as independent causal variants.

For the two non-overlapping newer datasets, inverse-variance fixed-effect meta-analysis gave:

- `rs5242`: beta=0.03197, SE=0.00848, P=1.62×10⁻⁴; heterogeneity P=0.076 and `I²=0.682`.
- `rs1496162`: beta=0.02983, SE=0.00813, P=2.42×10⁻⁴; heterogeneity P=0.079 and `I²=0.675`.
- `CALCRL` `rs840568`: beta=-0.01497, SE=0.00792, P=0.0586; heterogeneity P=0.0098 and `I²=0.850`.
- `RAMP1` `rs6746771`: beta=0.02771, SE=0.01226, P=0.0238; heterogeneity P=0.073 and `I²=0.688`.

These meta p-values are nominal, were computed at selected leads, and are not genome-wide findings. The `CALCA`/`CALCB` result is best described as an inconsistent association signal with a consistent direction, not a resolved causal gene or mechanism.

![Regional association plots](../analysis/figures/migraine_cgrp_loci.png)

### 2. eQTL colocalization

Across all four GTEx tissues, both windows, and `CALCA`, `CALCB`, `CALCRL`, and `RAMP1`, the posterior probability of a shared causal variant (`PP.H4.abf`) was at most 0.027.

The strongest receptor-eQTL example is tibial artery:

- `CALCRL` lead eQTL `rs17705966`: beta=0.8936, SE=0.06376, P=1.524×10⁻³⁸; median expression TPM=36.6.
- The same variant has migraine P=0.133 in `GCST90468142`, P=0.102 in `GCST90000016`, and P=0.698 in FinnGen.
- Colocalization in artery: `PP.H4=0.0200` in ±100 kb (881 common SNPs) and `0.0167` in ±500 kb (2,940 SNPs). The corresponding `PP.H3` values were 0.0900 and 0.2426, while `PP.H2` dominated because of the strong eQTL.

In tibial nerve, the `CALCRL` eQTL lead had P=3.030×10⁻⁷ and the ±100 kb/±500 kb `PP.H4` values were 0.0269/0.0218. `RAMP1` also had no positive colocalization (`PP.H4 ≤ 0.010`).

For `CALCA`, tested GTEx expression was low (median TPM approximately 0.27–0.54 in artery, hypothalamus, spinal cord, and tibial nerve), and no strong regional eQTL was available at the migraine lead. Its colocalization result is therefore less informative than the `CALCRL` result; absence of an eQTL in these tissues is not evidence that no regulatory effect exists in trigeminal or dural tissue.

### 3. Direct erenumab–receptor structure

After excluding the two CALCRL cloning-scar residues, the two `6UMG` copies gave:

| Measure | Copy 1 | Copy 2 |
|---|---:|---:|
| Atom pairs within 4.5 Å across Fab and receptor | 485 | 471 |
| Pairs within 3.5 Å | 63 | 54 |
| Antibody interface residues | 27 | 25 |
| Native receptor interface residues | 32 | 31 |
| Buried solvent-accessible surface area | 2,660 Å² | 2,385 Å² |

The heavy chain contacts both CALCRL and RAMP1; the light-chain contacts are predominantly with CALCRL. Frequent receptor-contact residues include CALCRL Asp70, Trp72, Phe92, Phe95, His114, Arg119, Trp121, and Tyr124, and RAMP1 Trp74, Glu78, Trp84, and Pro85. These are contact observations, not alanine-scanning “hotspot” assignments.

This is strong direct evidence for physical binding. The coordinates alone do not yield an affinity constant, and no docking score or inferred `Kd` is needed to support the binding link.

### 4. Structural basis for blocking CGRP signalling

Superposition on 89 identical-residue CALCRL Cα atoms gave RMSD 2.08 Å to `7KNU` and 2.03 Å to `6E3Y`. The receptor-epitope comparison did not depend on antibody–peptide docking:

- In `7KNU`, 17 of 20 ECD CALCRL/RAMP1 residues within 4.5 Å of CGRP were also in the erenumab interface.
- In `6E3Y`, 19 of 29 CGRP-contacting RAMP1 or CALCRL residues with CALCRL residue number ≤150 overlapped the antibody interface.
- After applying the same superposition, all 82 atoms of the CGRP 27–37 peptide in `7KNU` had at least one Fab atom within 3.5 Å; the minimum distance was 0.285 Å. In full-length CGRP from `6E3Y`, 98 of 239 peptide atoms had a Fab atom within 3.5 Å; the minimum was 0.143 Å.

The very short minimum distances are clashes in a model built from separate structures, not experimentally measured ternary-complex bond distances. Nevertheless, the large shared receptor epitope and extensive steric overlap make competitive occlusion of CGRP a robust structural inference. They do not measure downstream cAMP, β-arrestin recruitment, receptor internalization, or potency. Searches of NCBI GEO DataSets and SRA for `erenumab[All Fields]` each returned zero records (query logs are saved under `analysis/logs/`); this does not rule out pharmaceutical or otherwise non-indexed assay records.

## What is missing

1. **A fully powered, cleanly independent genetic replication.** The large migraine meta-analysis listed as `GCST90102553` (102,084 cases and 771,257 controls) was marked `full_summary_stats_available=false`; I could not query its variants. Ancestry-stratified summary statistics free of UKB overlap would also clarify the old `CALCA` result. A formal pathway-enrichment claim would additionally require a prespecified gene set, a matched genomic background, and LD-aware gene-level tests across all genes.
2. **A causal assignment at `CALCA`/`CALCB`.** The region's gene structures and LD do not identify the affected transcript. Needed are migraine-relevant tissue eQTL/sQTL or chromatin data—trigeminal ganglion, trigeminal nucleus, dura, or vascular cells—followed by allele-specific reporter or genome-editing experiments. The low `CALCA` expression in available GTEx tissues makes the current negative colocalization inconclusive for that gene.
3. **Functional antagonism data.** The missing direct observation is a raw concentration-response experiment: CGRP-evoked cAMP or β-arrestin signaling in cells expressing human CALCRL/RAMP1, with erenumab and an isotype control, ideally including Schild analysis and contact-residue mutants. Such data would convert “structural competition” into measured blockade and could test whether the antibody also alters receptor conformation rather than only occluding the peptide.

## Reproducibility map

- GWAS retrieval: `analysis/fetch_gwas_regions.py`, `analysis/fetch_finngen_regions.py`
- Locus summaries: `analysis/analyze_gwas_regions.py`, `analysis/analyze_finngen_replication.py`
- LD/conditioning: `analysis/ld_conditional_calca.py`
- UKB–FinnGen meta-analysis: `analysis/meta_ukb_finngen.py`
- GTEx queries and colocalization: `analysis/query_gtex_eqtl.py`, `analysis/coloc_cgrp.py`
- Genome-wide calibration: `analysis/scan_gwas_genome.py`
- Structure contacts, SASA, and CGRP overlap: `analysis/analyze_structure.py`, `analysis/structure_sasa.py`, `analysis/native_interface_summary.py`
- Key tables: `analysis/tables/gwas_locus_windows.csv`, `finngen_locus_windows.csv`, `cross_cohort_selected_variants.csv`, `meta_ukb_finngen_selected.csv`, `coloc_cgrp_summary.csv`, `native_interface_summary.json`, `structural_analysis.json`
