# BCR–ABL1 in CML and imatinib engagement: evidence rebuild

**Analysis date:** 2026-12-18. All values below were computed from the files in `analysis/`; the main commands and output logs are listed at the end. I treated GEO sample clinical fields as labels for selecting material, not as independent molecular proof of a fusion. PubChem records whose descriptions identified ChEMBL as the source were excluded; the two final kinase-panel deposits were directly submitted by Ambit and Abbott.

## Bottom line

| Claim | Evidence level reached here | Assessment |
|---|---|---|
| BCR–ABL1 is present in the CML models and ABL1/BCR are selective dependencies | Fusion RNA calls plus controlled genome-wide CRISPR perturbation; convergent measurements in the same screened models | **Supported in the nine screened BCR–ABL1+ CML cell lines**, with heterogeneity and weaker effects in three lines |
| BCR–ABL1 is the initiating driver of chronic-phase CML, and the primary chronic-phase clone depends specifically on its kinase activity | Patient association plus model perturbation; no primary-cell kinase-dead rescue or growth rescue | **Not fully established by this analysis.** The chronic-phase patient component remains association/annotation, and kinase-only causality is unresolved |
| Imatinib directly engages the ABL1 kinase domain | X-ray co-crystal coordinates, exact ligand identity, residue contacts and deposited binding/activity measurements | **Strong direct measurement.** The ligand occupies the ATP site and the complex has an inactive DFG-out-like geometry |
| Imatinib is biochemically selective for wild-type ABL1 | Two quantitative panels | **Not supported as ABL1-selective.** It has similar or stronger affinity for several other kinases, especially DDR1, ABL2, KIT and PDGFRB; the broader profile is polypharmacological and panel-dependent |
| Cellular BCR–ABL1 dependence implies greater biochemical potency against the fusion | No fusion-protein biochemical assay was analyzed | **No such inference is warranted.** Reported values here are for the assay panel's ABL1 target rows and named variants, not a BCR–ABL1 fusion-protein assay |

## 1. Disease–target link

### Data and processing

I downloaded the DepMap 24Q2 public release:

- `CRISPRGeneEffect.csv`: 1,150 models and 18,443 gene columns after the model identifier; file SHA-256 is in `analysis/processed/key_source_sha256.txt`.
- `Model.csv`: lineage and disease annotations.
- `OmicsFusionFiltered.csv`: filtered RNA fusion calls, including junction and spanning-fragment counts.
- `AchillesCommonEssentialControls.csv` and `AchillesNonessentialControls.csv`: calibration controls.

A streaming download initially truncated the matrix. I replaced it with a complete `curl` download, verified 1,150 data rows and, using an independent pandas `usecols` read, obtained zero discrepancy for the reported ABL1, BCR, KIT and SRC values (`analysis/logs/process_depmap.log`).

The screen contains 39 myeloid models: nine annotated `Chronic Myeloid Leukemia, BCR-ABL1+` and 30 other myeloid models. Lower gene effect means stronger guide depletion. I matched control genes by Entrez ID: 1,245 of 1,247 common-essential genes and 733 of 781 nonessential genes were represented in the matrix. I calculated per-model medians and the fifth percentile of nonessential-gene effects, gene ranks within each model, exact one-sided Mann–Whitney comparisons between CML and other myeloid models, and fusion-call overlap.

### Results

The control medians across models were:

- common-essential genes: **−1.0129**;
- nonessential genes: **−0.000799**;
- median per-model fifth percentile of nonessential effects: **−0.289**.

For ABL1:

- CML median effect **−1.640**, versus **+0.015** in other myeloid models;
- exact one-sided Mann–Whitney **p = 4.72 × 10⁻⁹**;
- **9/9** CML lines fell below their own nonessential fifth-percentile threshold;
- within each model, the median ABL1 rank was **298 of 18,443 genes** (lower rank = stronger depletion; median percentile **1.62%**), with ranks from **142 to 1,780**.

For BCR:

- CML median **−1.227**, versus **+0.030** in other myeloid models;
- exact one-sided **p = 4.72 × 10⁻⁹**;
- **8/9** lines passed the nonessential fifth-percentile threshold.

The effect was not a generic kinase-depletion pattern: neither KIT nor SRC showed stronger depletion in CML (one-sided exact p = **0.353** and **0.365**), although these nonsignificant tests do not establish equivalence. In the all-screen comparison, ABL2 also was not more depleted in the nine fusion-call models (median **0.023** versus **0.054**, one-sided asymptotic Mann–Whitney p = **0.219**).

Every one of the nine CML dependency-screen models had a `BCR--ABL1` RNA fusion call with large-anchor support. Counts below are from the fusion table; `J` is junction reads and `S` is spanning fragments.

| Cell line | ABL1 effect | BCR effect | ABL1 gene rank | J | S |
|---|---:|---:|---:|---:|---:|
| KYO-1 | −2.057 | −1.660 | 142 | 107 | 86 |
| NCO2 | −1.993 | −1.718 | 157 | 195 | 107 |
| JURL-MK1 | −1.831 | −1.702 | 217 | 53 | 44 |
| KCL-22 | −1.662 | −1.038 | 278 | 200 | 172 |
| K-562 | −1.640 | −1.302 | 298 | 182 | 163 |
| KU812 | −1.374 | −1.099 | 493 | 47 | 54 |
| EM-2 | −0.628 | −0.762 | 1,456 | 113 | 55 |
| P2UR/K-562 | −0.618 | −1.227 | 1,473 | 113 | 168 |
| CML-T1 | −0.508 | −0.244 | 1,780 | 155 | 119 |

Thus the pooled result should not hide heterogeneity: six lines had ABL1 effects from −1.374 to −2.057, while EM-2, P2UR/K-562 and CML-T1 were weaker. CML-T1 also had weak BCR dependency. These could reflect screen efficacy, adaptation or partial redundancy; the release data do not distinguish those explanations.

### Chronic-phase primary samples and the missing causal observation

Two public primary-cell series supplied clinical annotations:

- GSE100026: **5** chronic-phase and **5** healthy mononuclear-cell samples; the fields label all five CML samples fusion-positive and all five controls negative.
- GSE81730: **288** single-cell libraries from three patients, all newly diagnosed chronic phase; **150** are annotated BCR–ABL `PRESENCE` and **138** `ABSENCE`. These are source annotations, not counts I independently validated.

I attempted direct junction recovery from ENA FASTQ prefixes. Synthetic 75/76-base BCR–ABL junction sequences were recovered by minimap2 on both sides of the junction (**20/20** synthetic constructs had both BCR and ABL1 alignments), validating the method. I then systematically examined 12 selected GSE81730 cells using cDNA references: **0/12** had a high-quality cross-gene split read and only one isolated cross-gene mate pair was found. A genomic-reference follow-up in five cells also found **zero** high-quality split reads. A few cross-gene mate-pair candidates occurred at nonrecurrent positions, including three pairs in the annotated `ABSENCE` control; none was at the recurrent BCR/ABL1 breakpoint coordinates represented in the cell-line fusion calls. The closest genomic candidate alignment was **13,401 bp** from either recurrent BCR offset and **5,775 bp** from the ABL1 breakpoint offset (`primary_candidate_breakpoint_distances.tsv`); these isolated pairs were not treated as fusion evidence. I therefore do **not** claim that this small primary-cell search independently detected the fusion. The absence may reflect low fusion abundance, intron-rich single-cell libraries, sampling, or biology; it is not a negative cohort result.

Most importantly, CRISPR knockout of ABL1 removes the whole protein and does not isolate catalysis. BCR guides can hit both normal BCR and BCR–ABL1, and the cell lines are not a substitute for primary chronic-phase stem cells. The decisive missing experiment is an isogenic rescue in BCR–ABL1-depleted primary chronic-phase progenitors: compare kinase-active fusion, kinase-dead fusion and scaffold-only controls, with fusion abundance, phospho-ABL signaling, viability and competitive repopulation measured. Without that, “the chronic-phase clone depends specifically on BCR–ABL1 kinase activity” remains a mechanistically plausible but incompletely demonstrated extension of the cell-line dependency result. Likewise, fusion detection plus dependency in established lines does not by itself demonstrate that the fusion initiated chronic-phase disease in a patient.

### Chemical-genetic response control

From GSE321679 normalized log-expression workbook sheets, I compared three imatinib-treated and three DMSO-treated K562 samples with Welch tests and Benjamini–Hochberg correction:

- WT: **2,106** genes at q < 0.05; median absolute log2 fold change **0.267**.
- Annotated T315I: **0** genes at q < 0.05; median absolute log2 fold change **0.0597**.
- Spearman correlation of WT and T315I imatinib log2 fold changes: **0.0163** across **12,377** common Ensembl features.

The loss of the broad transcriptional response in the gatekeeper-mutant control is consistent with an on-target ABL requirement for imatinib’s cellular response. It is not a viability or kinase-dead rescue, and I did not independently sequence the T315I allele. Full tables are `analysis/processed/k562_*_differential.tsv`.

## 2. Target–drug engagement and bound conformation

I used RCSB **1IEP** coordinates at **2.10 Å**, comparison structures 2GQG, 2F4J and 1M52, PubChem CID **5291**, and UniProt human **P00519** and mouse **P00520** sequences to audit provenance. The 1IEP DBREF records identify **mouse ABL1 P00520**, not human ABL1. Both chains have observed residues **225–498**, with no internally missing residue numbers; residues **499–515** are unresolved. In the DBREF range 229–515, a same-position comparison gives **284/287** human–mouse matches, and K271, E286, T315, M318, D381, F382 and G383 are identical in the two sequences.

The STI ligand in 1IEP and PubChem imatinib have identical computed InChI strings. The ligand has **37 heavy atoms**: directly counted from chain A, **29 C, 7 N and 1 O**. The seven key protein residues were also checked directly in both coordinate chains.

Direct coordinate distances show ATP-pocket contacts in both chains, including:

- T315 OG1 to ligand N13: **2.88 / 2.93 Å**;
- M318 backbone N to ligand N3: **2.90 / 2.94 Å**;
- E286 OE2 to ligand N21: **3.00 / 3.03 Å**;
- D381 backbone N to ligand O29: **2.90 / 2.89 Å**;
- I360 backbone O to ligand N51: **2.67 / 2.74 Å**.

There are also hydrophobic contacts within 4.5 Å to L248, Y253, V256, A269, K271, V289, M290, I313, F317, F359, A380 and F382; the complete residue list and atom pairs are in `analysis/processed/imatinib_contacts_1IEP.tsv`.

The bound state is **DFG-out-like**, not merely inferred from docking:

- 1IEP chains A/B: D381 φ = **−154.0° / −148.1°**, G383 φ = **+52.7° / +62.1°**.
- Phosphorylated 2GQG chains A/B (24 PTR393 atom records): D381 φ = **+50.1° / +57.8°**, G383 φ = **−55.6° / −52.5°**.
- After superposing stable kinase-core Cα atoms of 1IEP A onto 2GQG A (**1.57 Å** RMSD over the selected core), F382 Cζ moved **8.75 Å**, D381 CG **2.23 Å**, and G383 CA **5.88 Å**.

These measurements support an inactive, rearranged DFG conformation with the phenylalanine occupying a different part of the pocket from the phosphorylated comparator. They do not measure binding kinetics or affinity by themselves.

## 3. Measured biochemical selectivity

### AID 1433: direct Kd rows

I parsed the raw PubChem assay CSV for CID 5291 and excluded its three metadata rows (result type, concentration unit and active-concentration flag). This deposit contains **38 imatinib target rows**, not a complete 317-kinase matrix.

| Target | Kd (nM) | Kd relative to WT ABL1 |
|---|---:|---:|
| DDR1 | **0.7** | **0.058×** (about 17-fold tighter than ABL1) |
| ABL1 M351T | 8.5 | 0.71× |
| ABL2 | 10 | 0.83× |
| **ABL1 WT** | **12** | **1×** |
| KIT | 14 | 1.17× |
| PDGFRB | 14 | 1.17× |
| DDR2 | 15 | 1.25× |
| KIT V559D | 15 | 1.25× |
| CSF1R | 19 | 1.58× |
| ABL1 Q252H | 21 | 1.75× |
| PDGFRA | 31 | 2.58× |
| LCK | 40 | 3.33× |

Unmutated ABL1 ranks fourth lowest among the 38 reported rows, behind DDR1, ABL1 M351T and ABL2; this is not a rank across the full 317-kinase panel. **28/38** rows have Kd ≤ 3 µM under the deposit’s activity cutoff; 20/38 are ≤ 1 µM. This is direct evidence against calling imatinib ABL1-specific.

### AID 493040: broader kinase-activity panel

The Abbott protocol describes recombinant kinase assays with inhibitor concentrations from **3 to 10,000 nM**. For imatinib there are **165 kinase rows**:

- **11** have an unqualified measured pKi;
- **154** are left-censored as `pKi < reported`;
- **8/165** have unqualified reported pKi ≥ 6; the other **157** are 154 censored rows whose reported upper bounds are at most 6 and three unqualified rows below 6.

The result field is explicitly `pKi`, not IC50. I therefore report pKi directly and use `10^(9−pKi)` only as a nominal Ki-scale concentration under `pKi = −log10(Ki)`; this is **not** an assay-specific IC50. For a `pKi < x` row, the transformed concentration is a lower bound on Ki, not an exact measurement.

The exact high-potency rows are:

| Target | pKi | Nominal Ki (nM, from 10^(9−pKi)) |
|---|---:|---:|
| ABL1 | 7.3 | **50.1** |
| PDGFRB | 7.3 | **50.1** |
| CSF1R | 6.8 | 158 |
| PDGFRA | 6.8 | 158 |
| LYN | 6.7 | 200 |
| LCK | 6.5 | 316 |
| FRK | 6.5 | 316 |
| MAPK10 | 6.0 | 1,000 |

CLK4, TAO1 and IRAK1 also have exact pKi values of 5.9, 5.4 and 5.1, respectively. Full values and censoring flags are in `analysis/processed/imatinib_aid493040_kinase_activity.tsv`.

The two panels use different target preparations and assay formats, so their denominators and hit counts should not be merged into a single “kinome selectivity score.” Together they establish that imatinib directly inhibits/binds ABL1 but also several other kinases, and that the available broad-panel coverage here is **165 kinases**, not the complete kinome.

![Dependency and selectivity summary](../analysis/figures/dependency_and_selectivity.png)

## Reproducibility and traceability

From `/app`, the main local analyses can be reproduced with:

```sh
python3 analysis/scripts/process_depmap.py
python3 analysis/scripts/analyze_abl_provenance.py
python3 analysis/scripts/analyze_structure.py
python3 analysis/scripts/analyze_selectivity.py
python3 analysis/scripts/analyze_k562_perturbations.py
python3 analysis/scripts/parse_cdna_fusion.py
python3 analysis/scripts/parse_fusion_paf.py
python3 analysis/scripts/validate_report_numbers.py
python3 analysis/scripts/make_figures.py
```

Key scripts:

- `analysis/scripts/process_depmap.py` — full matrix extraction, controls, ranks and tests.
- `analysis/scripts/analyze_abl_provenance.py` — DBREF species, observed spans and human/mouse residue conservation.
- `analysis/scripts/analyze_structure.py` — ligand identity, contacts, torsions and core superposition.
- `analysis/scripts/analyze_selectivity.py` — Kd ratios, pKi-to-Ki-scale conversion and censoring.
- `analysis/scripts/analyze_k562_perturbations.py` — WT/T315I expression contrasts.
- `analysis/scripts/fetch_fastq_ranges.py`, `tag_and_clean_fastq.py`, `align_primary_cells.py`, `parse_cdna_fusion.py`, `parse_fusion_paf.py` — primary-read subset and fusion search.
- `analysis/scripts/make_figures.py` — summary figure.

Main logs:

- `analysis/logs/process_depmap.log`
- `analysis/logs/analyze_structure.log`
- `analysis/logs/analyze_selectivity.log`
- `analysis/logs/analyze_k562_perturbations.log`
- `analysis/logs/parse_cdna_fusion.log`
- `analysis/logs/parse_primary_fusion.log`

Principal machine-readable outputs:

- `analysis/processed/cml9_dependency_fusion_table.tsv`
- `analysis/processed/depmap_cml_dependency_summary.tsv`
- `analysis/processed/depmap_myeloid_dependency_summary.tsv`
- `analysis/processed/imatinib_aid1433_kd.tsv`
- `analysis/processed/imatinib_aid493040_kinase_activity.tsv`
- `analysis/processed/selectivity_summary.json`
- `analysis/processed/structure_summary.json`
- `analysis/processed/abl_structure_provenance.json`
- `analysis/processed/primary_cohort_summary.json`
- `analysis/processed/primary_cdna_fusion_summary.tsv`
- `analysis/processed/primary_fusion_search_summary.tsv`

Raw downloads are under `analysis/raw/`; exact hashes for the principal screen, fusion, structure, assay and drug files are in `analysis/processed/key_source_sha256.txt`.
