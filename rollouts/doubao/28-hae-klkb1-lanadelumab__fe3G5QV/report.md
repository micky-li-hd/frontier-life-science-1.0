# KLKB1 in HAE and lanadelumab engagement: evidence rebuild

**Analysis date:** 2026-12-18  
**Scope:** the disease–target and target–drug links were evaluated separately. No small-molecule docking, epitope prediction presented as measurement, or target-aggregator conclusion was used.

## Bottom line

The two links have different strengths:

| Claim | Assessment | Highest evidence level reached here |
|---|---|---|
| **KLKB1 germline variants cause HAE** | **Not supported by the accessible human genetic data** | Negative ClinVar searches; one common variant in a 233-person HAE VCF; no family-segregation or matched rare-variant burden test |
| **KLKB1 is part of the kininogen/protease cascade** | **Supported as downstream cascade biology** | Direct KLKB1–KNG1 and KLKB1–active-site peptide crystal structures |
| **KLKB1 activity contributes to attacks in type I/II HAE** | **Supported for this HAE subtype** | Randomized, placebo-controlled pharmacological perturbation plus direct target engagement |
| **KLKB1 is a universal, HAE-specific causal gene across all angioedema** | **Not established** | No KLKB1 HAE variant record or HAE GWAS; close homology to F11 and other proteases |
| **Lanadelumab efficacy extends to all normal-C1-INH angioedema** | **Not supported in one mixed cohort** | NCT04206605 adjusted primary RR 1.02 (95% CI 0.71–1.47); a genotype-defined KLKB1 subset cannot be excluded |
| **Lanadelumab directly engages human plasma kallikrein** | **Strongly supported** | Two experimentally determined Fab–KLKB1 crystal structures, independently analyzed atom contacts and buried surface |
| **Lanadelumab blocks the active-site/S1 region** | **Strongly supported structurally and enzymatically** | Catalytic/S1 contacts, overlap with a crystallographic peptide inhibitor, and a reported human pKal inhibition Ki |
| **Lanadelumab is selective against all closely related human serine proteases** | **Unresolved by measured data here** | Epitope conservation is only a prediction; no F11/KLK/F12a/thrombin/FXa/APC/plasmin dose–response counterscreen was obtained |

Thus, **KLKB1 should not be called an established inherited HAE disease gene on these data**. It is, however, a directly engaged and pharmacologically tractable downstream effector in type I/II HAE. Lanadelumab's physical binding and active-site blockade are strong; its broad human-protease selectivity remains unmeasured in this rebuild.

In the requested evidence vocabulary, the disease–target link is **negative/inconclusive human association plus direct cascade measurement and randomized perturbation with controls**, not demonstrated human causation. The target–drug link is **direct experimental measurement with orthogonal convergence** (two crystal entries/three antigen–Fab copies, reported enzyme inhibition, and an SPR binding control); broad protease selectivity remains **sequence-based prediction** only.

## Data and methods

### Human genetics and population variation

- Queried NCBI ClinVar ESearch/ESummary for all `KLKB1[Gene]` records (**389**) and for the exact phenotype query `"hereditary angioedema"[Disease/Phenotype]` (**447**). Parsed germline classification, review status, trait names, gene membership, and variant titles. Targeted counts were saved in `analysis/tables/clinvar_targeted_counts.json`.
- Queried the gnomAD GraphQL API for GRCh38 constraint metrics for `KLKB1`, `SERPING1`, `F12`, `F11`, and `KNG1`.
- Located a public HAE sequencing analysis through ENA project `PRJEB51008`, analysis `ERZ5253849`. Downloaded the released joint VCF and index. The VCF has **233 sample columns and 18 variant rows**, all with diploid GT calls. Counted alleles directly from GT fields and compared the KLKB1 variant with gnomAD exome frequencies retrieved through Ensembl GRCh37. Fisher's exact test, a Woolf log-odds-ratio confidence interval, and a conservative Bonferroni multiplier across all 18 VCF variant rows were computed with SciPy.
- Queried the GWAS Catalog v2 `/v2/studies` endpoint only to locate studies and summary-statistics files. Exact `disease_trait` searches for `hereditary angioedema`, `angioedema`, and related phrases returned `totalElements = 0`; `efo_trait=hereditary angioedema` also returned 0. Positive controls returned 12 celiac-disease studies and 247,789 studies overall, so the endpoint was functional.
- A broader `efo_trait=angioedema` query returned seven studies: six of ACE-inhibitor/ARB-associated angioedema and one of NSAID-associated urticaria/angioedema. A descendant-trait search under MONDO_0010481 returned the same seven studies; none was an HAE study and all seven had `full_summary_stats_available = false`. Thus no HAE GWAS summary-statistics file was located through this route, and no Mendelian-randomization or colocalization analysis was possible.

### Structures and sequences

- Downloaded RCSB PDB/mmCIF entries **4OGX**, **4OGY**, **5F8T**, and **7QOX**, and UniProt **P03952** (KLKB1), **P03951** (F11), **P01042** (KNG1), and the reviewed human S1-protease sequence set returned by `organism_id:9606 AND reviewed:true AND family:"peptidase S1 family"` (**119 sequences**).
- Used Bio.PDB and SciPy `cKDTree` to measure heavy-atom distances. Residues with an atom pair at **<=4.5 A** formed the reported contact sets; 5.0-A tables are also present. Buried solvent-accessible surface area was calculated with Bio.PDB Shrake–Rupley (200 points) on cleaned protein-only chains.
- Mapped KLKB1 PDB numbering to UniProt from the mmCIF/PDB `DBREF` and pairwise sequence alignments. The 4OGY construct has four engineered substitutions (N396E, N453E, N494E, C503S); none is in the 37-residue extended interface reported below.
- Aligned the KLKB1 catalytic domain, UniProt **391–626**, to each human S1 sequence using BLOSUM62 local alignment. Identity denominators are aligned residues, not all 236 KLKB1 residues; epitope denominators are positions aligned to the 37-residue 4OGY-A interface or 23-residue three-copy core.
- IMGT/mAb-DB ID **607** was used only to resolve the lanadelumab/DX-2930 alias and the associated structure IDs.

### Controlled human perturbation

- Retrieved ClinicalTrials.gov v2 structured records for the lanadelumab intervention studies and parsed posted outcome measurements and model analyses for `NCT02586805` (type I/II HAE) and `NCT04206605` (non-histaminergic angioedema with normal C1-INH).
- For `NCT02586805`, independently divided each posted least-squares mean attack rate by the placebo LS mean and compared the derived reductions with the posted model estimates. For `NCT04206605`, the posted adjusted rate ratio, confidence interval, and p-value were used rather than calculating a ratio from unadjusted raw means.

No docking score, homology model, or predicted epitope was used as evidence of binding.

## Link 1: KLKB1 and HAE

### 1A. Human genetic evidence does not establish KLKB1 as an HAE disease gene

**ClinVar.** Across all 389 KLKB1 records, none had an angioedema/HAE keyword in the parsed title or germline trait fields. Targeted ESearch returned **0** for both `KLKB1[Gene] AND (angioedema[All Fields] OR angio-oedema[All Fields])` and the corresponding hereditary angioedema query. The specific pathogenic/likely pathogenic small-variant KLKB1 records instead concerned **prekallikrein deficiency**, **inherited prekallikrein deficiency**, or **KLKB1-related disorder**—for example `Arg113Ter`, `Gly123Arg`, `Trp402Ter`, frameshifts, and splice variants.

By contrast, the 447-record HAE phenotype set contained the following counts. P/LP means `Pathogenic`, `Likely pathogenic`, or `Pathogenic/Likely pathogenic`; counts are variation records, not patients or independent families.

| Gene | HAE-query records | P/LP records |
|---|---:|---:|
| SERPING1 | 365 | 263 |
| F12 | 57 | 6 |
| PLG | 3 | 2 |
| KNG1 | 2 | 0 |
| PROC | 1 | 0 |
| **KLKB1** | **0** | **0** |
| F11 | 0 | 0 |

This is a positive comparator for the query and parsing: the expected HAE genes are recovered, while KLKB1 is absent. It is not proof that no unpublished or unsubmitted KLKB1 HAE family exists.

**Released HAE cohort VCF.** The 233-sample `ERZ5253849` VCF contained one KLKB1 variant, **rs3733402**, at GRCh37 `chr4:187158034 G>A`; Ensembl overlap places it in KLKB1, and ClinVar record `VCV000012037.14` annotates the corresponding `c.428G>A, p.Ser143Asn` as **Benign/Likely benign**. Genotype counts were **45 G/G, 117 G/A, and 71 A/A**; there were **259 A alleles among 466 called alleles** (frequency **0.5558**). Ensembl's gnomAD-exome frequencies for A were **0.5104 in NFE** and **0.5175 overall**. An external-control Fisher comparison gave **OR 1.20**, 95% CI **1.00–1.44**, two-sided **p = 0.0516**; multiplication by 18 gave **p = 0.929**.

This does not support rs3733402 as a meaningful HAE explanation, but the comparison is not a matched case–control association: ancestry, sequencing/batch effects, and the external-control sampling frame are not controlled. Most importantly, the released VCF has only 18 variant rows, so it **cannot test rare coding variants, structural variants, or gene-level burden** in KLKB1.

**Constraint is not decisive.** gnomAD returned:

| Gene | observed/expected LoF | pLI | LOEUF upper bound |
|---|---:|---:|---:|
| KLKB1 | 58 / 73.65 | 5.57e-16 | 0.980 |
| SERPING1 | 5 / 34.10 | 0.999964 | 0.308 |
| F12 | 70 / 74.82 | 1.10e-22 | 1.141 |
| F11 | 78 / 76.50 | 1.83e-27 | 1.231 |
| KNG1 | 23 / 47.84 | 6.69e-3 | 0.681 |

KLKB1 is not strongly LoF-constrained, unlike SERPING1. However, F12 also has essentially zero pLI and an LOEUF upper bound above 1 while having six P/LP HAE records. Therefore LoF constraint cannot exclude a **dominant gain-of-function** or a rare HAE allele in KLKB1.

### 1B. Cascade data support downstream kininogen placement, not HAE-specific causation

In **7QOX**, the KLKB1 heavy-chain/apple-domain construct forms direct contacts with the KNG1 light-chain peptide. In the more complete B/D copy, contacts span KLKB1 PDB residues approximately 11–166; in the A/C copy, 18 KLKB1 residues and six KNG1 residues are within 4.5 A. For A/C, the central contact region maps from KLKB1 PDB 101–166 to **UniProt 120–185**, and KNG1 PDB 585–590 to **UniProt 603–608** using the deposited DBREF offsets. This is direct structural evidence of kininogen recognition/recruitment. It is not, by itself, a view of the cleaved scissile bond or evidence that a KLKB1 variant causes HAE.

In **5F8T**, a 10-residue peptide inhibitor occupies the KLKB1 catalytic region. Its antigen-contact residues include the catalytic residues and overlap the antibody epitope, as detailed under Link 2. Together, the KNG1-recruitment and active-site structures place KLKB1 in the kininogen/protease cascade using coordinates rather than a pathway label.

Sequence comparison argues against claiming uniqueness among coagulation proteases. Among high-coverage pairwise alignments, the closest catalytic-domain homolog was **F11: 68.2% identity over 236 residues**. KLK13 was 44.9% identical over 207 residues, F2 42.5% over 228, PROC 42.0% over 224, KLK1 39.8% over 216, F12 38.1% over 231, and F10 36.4% over 225. KLKB1 and F11 also both have apple-domain-containing heavy chains. Thus the cascade evidence supports a distinct **kininogen-plasma kallikrein role**, but not molecular uniqueness from F11 or other S1 proteases.

### 1C. Controlled perturbation separates mediator from inherited cause

For **NCT02586805**, the flow record describes 126 randomized participants and one post-randomization screen failure; **125 treated participants** appear in the primary-outcome denominators (41 placebo and 28/29/27 lanadelumab). Posted primary-outcome LS mean attack rates per four weeks were:

| Arm | n | Attacks/4 weeks (95% CI) | Derived rate ratio vs placebo | Derived reduction |
|---|---:|---:|---:|---:|
| Placebo | 41 | 1.967 (1.640–2.358) | 1.000 | — |
| 150 mg every 4 weeks | 28 | 0.480 (0.313–0.735) | 0.244 | 75.6% |
| 300 mg every 4 weeks | 29 | 0.526 (0.358–0.771) | 0.267 | 73.3% |
| 300 mg every 2 weeks | 27 | 0.257 (0.145–0.458) | 0.131 | 86.9% |

The posted adjusted analyses reported reductions of **-75.609%**, **-73.271%**, and **-86.921%**, all **p < 0.001**, matching the independent rate-ratio arithmetic to rounding. This is strong placebo-controlled perturbation evidence that KLKB1 inhibition reduces attack frequency in type I/II HAE. Because the intervention is an antibody rather than a genetic edit, an off-target contribution cannot be logically excluded, although the direct KLKB1 interface and enzyme inhibition below make KLKB1 the parsimonious target.

The result does **not** generalize automatically to all HAE/angioedema. In **NCT04206605**, 77 participants with non-histaminergic angioedema and normal C1-INH were randomized to placebo or lanadelumab. The posted primary adjusted rate ratio was **1.02 (95% CI 0.71–1.47; p = 0.899)**; the moderate/severe attack rate ratio was **0.96 (0.62–1.48; p = 0.852)**. This was not a KLKB1-genotype-selected hereditary cohort, so it does not exclude a KLKB1-driven subset; it does fail to support universal treatment efficacy in this broad category and is not a test of HAE-specific germline causation.

### Missing observations for a stronger disease–target genetic claim

To establish KLKB1 as a causal HAE gene rather than a downstream mediator, the key missing data are:

1. Rare KLKB1 variants co-segregating with HAE in independent families, with phenotype and unaffected-carrier information.
2. A matched, sequence-wide case–control rare-variant burden test in HAE subtypes, including normal-C1-INH HAE, with ancestry and batch controls.
3. Functional evidence that candidate variants increase KLKB1 activation or catalytic output and alter kininogen cleavage, ideally with rescue/reversal controls.
4. An HAE GWAS or well-powered sequencing association with accessible summary statistics for colocalization/MR against KLKB1 expression, protein level, or activity.
5. Genotype-stratified response to KLKB1 inhibition in normal-C1-INH HAE.

## Link 2: lanadelumab and KLKB1

### 2A. Identity and measured complexes

IMGT/mAb-DB ID 607 lists **lanadelumab**, common names **DX-2930, X124-G01, lanadelumab-flyo**, and links to **4OGX** and **4OGY**. RCSB polymer metadata identify both as complexes of human plasma kallikrein with DX-2930 heavy and light chains.

- **4OGY:** 2.10 A, R-work 0.183, R-free 0.221; two antigen/Fab copies (A/H/L and B/M/N).
- **4OGX:** 2.40 A, R-work 0.185, R-free 0.236; one copy (A/H/L).

These are experimental antibody–antigen coordinates, not docked poses.

### 2B. Measured interface

At a 4.5-A heavy-atom cutoff:

| Complex | Antigen residues | Antibody residues | Antigen BSA (A²) | Antibody BSA (A²) |
|---|---:|---:|---:|---:|
| 4OGX A/H/L | 35 | 20 | 1095.3 | 1243.0 |
| 4OGY A/H/L | 37 | 21 | 1122.2 | 1300.0 |
| 4OGY B/M/N | 25 | 17 | 774.8 | 887.4 |

BSA values are the sum of per-residue SASA differences between isolated chains and complex; the two sides are reported separately rather than averaging them into one ambiguous number. They are calculated within the deposited protein chains, without symmetry expansion. The smaller B/M/N interface is partly explained by disorder of heavy-chain residues 27–30, which have no coordinates in that copy.

The **23 antigen residues shared by all three copies** were:

`434, 475, 478, 479, 480, 483, 527, 528, 554, 555, 572, 573, 574, 575, 597, 598, 599, 600, 601, 602, 604, 609, 611`

in UniProt numbering. The fuller 4OGY-A interface also included `410, 412, 414, 415, 416, 418, 419, 435, 437, 438, 439, 477, 578, 603`.

The dominant shared paratope was heavy-chain segments **27–31** and **101–108**, and light-chain segment **49–57** (PDB antibody numbering; exact peripheral contacts vary by copy). Important polar/electrostatic contacts in 4OGY A/H/L included:

- Heavy **Arg105 NH1–Asp483 OD2: 2.93 A**.
- Heavy **Arg106 NH1–Asp572 OD2: 2.74 A**, with Arg106 NH2–Asp572 OD1 at **2.81 A**.
- Heavy **His31 NE2–Asp437 O: 2.70 A**.
- Light **Tyr49 OH–Glu600 OE2: 2.40 A**.
- Light **Gly57 N–Glu527 OE1: 2.82 A**.
- Light **Lys50 NZ–Asp554 OD2/OD1: 3.56/3.58 A** in copy A and **3.13/3.16 A** in copy B.

Complete residue-pair and atom-distance tables are in `analysis/tables/interface_all_pairs.tsv` and the per-complex `interface_residue_pairs_*.tsv` files.

### 2C. Mechanism: direct obstruction of catalytic and S1 determinants

Pairwise alignment of 5F8T with 4OGY maps KLKB1 UniProt positions to standard chymotrypsin-like positions as follows:

| UniProt | Chymotrypsin-like role | Minimum antibody distance in 4OGX-A / 4OGY-A / 4OGY-B (A) |
|---:|---|---:|
| His434 | His57 | 3.42 / 3.26 / 3.40 |
| Asp483 | Asp102 | 3.33 / 2.93 / 2.91 |
| Asp572 | S1 Asp189 | 2.77 / 2.74 / 2.88 |
| Ser578 | Ser195 | 3.68 / 3.90 / 6.16 |
| Gly599 | Gly216 | 2.92 / 3.01 / 2.88 |
| Gly609 | Gly226 | 3.33 / 3.20 / 3.37 |

Thus the antibody does not merely bind a remote exosite: it directly engages the catalytic His/Asp region and the S1-pocket Asp189 equivalent, with Arg105/Arg106 forming the closest charged anchors. Ser195 itself is more peripheral, especially in copy B, so the accurate statement is **occupancy/steric and electrostatic disruption of the active-site/S1 cleft**, not a claim that the antibody makes a direct bond to Ser195.

The peptide-inhibitor comparison supports substrate competition. 5F8T has **21 KLKB1 residues within 4.5 A** of its peptide; **16 of those 21** are also in the 4OGY-A antibody epitope. Shared positions include `416, 418, 434, 477–480, 483, 555, 574, 575, 578, 597–600`. This is a separate crystallographic spatial control showing overlap with an active-site peptide ligand; it is not docking.

The FDA BLA 761090 multidisciplinary review, Table 2 (PDF page 28 / printed review page 27), summarizes a human plasma-kallikrein HMWK-cleavage/bradykinin ELISA assay with **Ki = 125 pM**. The same table reports ex vivo inhibition of HMWK cleavage at **400 nM** lanadelumab after kaolin activation and **80 nM** after dextran-sulfate activation. These are sponsor-study results reproduced in a regulatory table, not raw replicate-level assay data or an independently refitted dose–response curve. They nevertheless agree with the structural mechanism and with the randomized perturbation result. The same review's Table 3 reports an SPR experiment at **500 nM** in which DX-2930 bound active pKal but not prekallikrein. That is a sponsor-reported binding/specificity control against the zymogen, not raw sensorgrams or a measured `Kd/kon/koff`.

### 2D. Selectivity against human proteases is not experimentally settled here

Catalytic-domain sequence conservation at the measured epitope was:

| Protease | Domain identity to KLKB1 | Extended-epitope identical/aligned |
|---|---:|---:|
| KLKB1 | 100.0% (236 aa) | 37/37 |
| F11 | 68.2% (236 aa) | 24/37 |
| F2 | 42.5% (228 aa) | 23/37 |
| PROC | 42.0% (224 aa) | 24/36 |
| KLK1 | 39.8% (216 aa) | 14/31 |
| F12 | 38.1% (231 aa) | 16/35 |
| F10 | 36.4% (225 aa) | 21/34 |

Catalytic triad and S1 residues are conserved across most of these proteases, and F11 retains 16 of the 23 core epitope identities. Conversely, the 13 F11 differences within the 37-residue interface include `D437Y, S478A, E527L, D554G, Y555H, R604Q`; these could contribute to discrimination, but sequence differences alone cannot establish affinity or selectivity.

The accessible FDA binding-specificity table reports active pKal versus its zymogen prekallikrein, HMWK-complexed pKal, and cell-surface pKal, but no dose–response panel against F11, KLK1–15, F12a, thrombin, FIXa, FXa, APC, or plasmin. Therefore this report does **not** claim a numerical selectivity fold or broad serine-protease selectivity. The missing observation is a matched set of purified-human-protease inhibition curves (same substrate, buffer, enzyme activation state, and antibody concentration range), supplemented where relevant by plasma-based counterscreens and direct binding measurements. Quantitative `Kd/kon/koff` from raw sensorgrams is also absent here; the crystal structures prove direct engagement, not affinity.

## Reproducibility map

Key generated tables and logs:

- ClinVar parsing: `analysis/tables/klkb1_clinvar_parsed.tsv`, `analysis/tables/hae_trait_clinvar_parsed.tsv`, `analysis/logs/parse_clinvar.log`, `analysis/logs/parse_hae_clinvar.log`.
- Targeted genetic counts: `analysis/tables/clinvar_targeted_counts.json`; gene membership counts in the 447-record HAE set: `analysis/tables/hae_clinvar_gene_counts.tsv`.
- rs3733402 external-frequency test and interval: `analysis/tables/klkb1_rs3733402_external_comparison.tsv`, `analysis/logs/population_comparison.log`.
- GWAS query controls and returned angioedema studies: `analysis/tables/gwas_search_audit.tsv`, `analysis/tables/gwas_angioedema_efo_studies.tsv`, `data/raw/gwas_controls/`.
- HAE VCF: `analysis/tables/hae_cohort_variant_counts.tsv`, `analysis/tables/hae_vcf_gene_map.tsv`, `analysis/logs/map_vcf_genes.log`.
- Constraint and rs3733402: `analysis/tables/gnomad_constraint_selected.tsv`, `data/raw/ensembl_rs3733402.json`.
- Structures: `analysis/tables/interface_summary.tsv`, `analysis/tables/interface_all_pairs.tsv`, `analysis/tables/interface_sasa.tsv`, `analysis/tables/catalytic_residue_nearest_atoms.tsv`, `analysis/logs/analyze_interface.log`, `analysis/logs/sasa_and_consensus.log`.
- Explicit polar atom pairs and 7QOX/KNG1 contacts: `analysis/tables/lanadelumab_key_polar_atoms.tsv`, `analysis/tables/7qox_residue_contacts.tsv`, `analysis/logs/verify_structure_contacts.log`.
- Peptide overlap: `analysis/tables/5f8t_peptide_contacts_mapped.tsv`, `analysis/logs/peptide_overlap.log`.
- Protease conservation: `analysis/tables/human_s1_conservation.tsv`, `analysis/tables/epitope_residue_homolog_alignment.tsv`, `analysis/logs/protease_conservation.log`.
- Trials: `analysis/tables/trial_attack_outcomes.tsv`, `analysis/tables/trial_attack_analyses.tsv`, `analysis/tables/help_primary_derived.tsv`, `analysis/tables/trial_enrollment_audit.tsv`, `analysis/logs/parse_trial_results.log`, `analysis/logs/make_audit_tables.log`.
- Raw-file checksums: `analysis/tables/key_raw_sha256.txt`.

Representative scripts are in `analysis/scripts/` with the same names as their outputs. The principal raw downloads remain under `data/raw/`. Every quantitative statement above is present in one of these tables/logs or in the parsed ClinicalTrials.gov/FDA records; no result was taken from a docking program or a precomputed target–drug database.
