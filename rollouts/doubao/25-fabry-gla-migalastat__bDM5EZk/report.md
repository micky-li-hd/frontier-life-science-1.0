# GLA in Fabry disease and migalastat engagement: evidence rebuild

**Analysis date:** 2026-12-18. All counts below come from the downloaded records and executed scripts in `analysis/`. Machine-readable summary: `../analysis/out/key_findings.json`.

## Bottom line

| Link | Evidence level reached | Verdict |
|---|---|---|
| **GLA → Fabry disease** | Independent human genetic convergence: many distinct GLA alleles, protein-truncating and splice variants, higher-review clinical assertions, and population constraint | **Yes at the gene level: strong causal human-genetic support.** This analysis did not perform a new family segregation analysis or variant-by-variant enzyme assay, so it does not prove the mechanism or pathogenicity of every indexed allele. |
| **GLA → migalastat** | Direct X-ray crystallographic observation with exact ligand identity, two GLA entries and both chains, plus biochemical inhibition measurements | **Strong direct engagement.** Migalastat occupies the galactose/substrate-site pocket and contacts W47, D92, D93, Y134, C142, K168, D170, E203, Y207, R227 and D231. |
| **Conformational effect** | Matched structural superposition, two GLA chains per entry, apo and galactose-bound comparisons | **No large resolved global or active-site backbone rearrangement.** Static crystals do not exclude changes in dynamics, folding, trafficking or thermal stabilization. |
| **Migalastat selectivity** | Direct off-target co-crystal structures plus numeric enzyme-assay rows | **Not absolutely selective.** Human NAGA, GLB1 and MYORG also contain DGJ co-complexes; GLB1 inhibition is measured at micromolar concentrations. Potency and clinical relevance at NAGA/MYORG remain unquantified. |

The disease and drug links were evaluated independently. No docking score, pathway annotation, literature conclusion or curated drug-target database was used as evidence.

## 1. Disease target: GLA and Fabry disease

### Data processing

- Downloaded the canonical human GLA sequence from UniProt **P06280** (429 residues). The UniProt feature record `../analysis/data/P06280_features.json` annotates a signal peptide at residues **1–31** and the mature chain at **32–429**; the GLA structures resolve residues **32–421** (390 Cα positions).
- Queried NCBI ClinVar with `GLA[Gene Name]`, obtaining **2,369** unique UIDs. ESummary records were fetched in batches, deduplicated by VCV accession, and retained when `genes` contained GLA. This yielded **2,369 unique VCV records**.
- Classified `Pathogenic`, `Likely pathogenic`, and `Pathogenic/Likely pathogenic` as **P/LP**; `Benign`, `Likely benign`, and their combined categories as **B/LB**. Fabry-trait status was determined only from the record's germline trait names matching `Fabry`.
- “Higher review” means multiple submitters without conflicts, expert-panel review, or practice-guideline status. In this GLA set, the observed higher-review category was `criteria provided, multiple submitters, no conflicts`.
- Parsed protein HGVS from record titles and required the reference amino acid to equal P06280 at the stated position. Across all records, **1,851** protein-HGVS strings were parseable this way and **all 1,851** matched the P06280 reference residue. Missense mapping additionally required two different canonical amino acids.
- Queried gnomAD's gene-level GraphQL constraint record for `GLA` on GRCh38. This was used as population-genetic support, not as a Fabry-specific association test.

### Clinical allelic evidence

The 2,369 records contained **2,000** with a Fabry trait. Within that Fabry group:

- **1,170** were P/LP; **423** had higher review. The remaining 747 were not in a multiple-submitter/expert/practice-guideline category.
- Exclusive consequence partitioning gave **299 frameshift**, **137 nonsense** (together **436 protein-truncating**), **62 with splice-acceptor and/or splice-donor annotations** (38 acceptor, 32 donor, 8 both), and **600 missense** P/LP records.
- **1,070 of 1,170** had a parseable first protein-affected position, distributed across **355 distinct positions**. The other 100 lacked a parseable, P06280-compatible first protein position.
- Across the full GLA ClinVar set, not every allele was pathogenic: there were **501 uncertain-significance**, **135 conflicting-classification**, and **330 B/LB** records. Multi-gene copy-number variants were not treated as gene-specific causal evidence; none of the 1,170 Fabry P/LP records was a copy-number gain/loss.

The combination of many distinct missense alleles and hundreds of frameshift/nonsense/splice alleles is an allelic-series signal. The truncating and splice records particularly support loss of functional GLA as the disease mechanism, while the broad missense distribution is compatible with catalytic, folding and trafficking effects. Those mechanisms were not separately measured here.

### Sequence and three-dimensional variant map

The 600 Fabry P/LP missense records represented **560 unique amino-acid substitutions at 233 positions**. Of 540 unique substitutions at residues resolved in 3S5Y chain A:

- **38 (7.0%)** had a residue heavy atom within **4 Å** of DGJ;
- **99 (18.3%)** were within **8 Å**;
- **441 (81.7%)** were outside the 8 Å pocket shell.

Thus pathogenic missense variation is distributed throughout the folded enzyme, not concentrated only in the catalytic pocket. Nevertheless, **10 of the 11 first-shell DGJ-contact positions** had at least one Fabry P/LP missense record; E203 was the exception. Fifteen first-shell missense records had higher review, including D92, D93, D170, D231, R227, C142, W47, Y134 and Y207 examples. This is descriptive convergence between disease alleles and the ligand site, not proof that each substitution directly disrupts migalastat binding.

![GLA variant counts and distance to DGJ](gla_variant_sequence_structure.png)

**Figure 1.** Top: Fabry P/LP missense records by precursor residue. Bottom: minimum residue-to-DGJ heavy-atom distance in 3S5Y chain A. Dashed and dotted lines mark 4 Å and 8 Å. Source data: `../analysis/out/variant_structure_map.csv` and `../analysis/out/clinvar_missense_mapped.csv`.

A formal active-site enrichment comparison against B/LB missense variants was not informative: only four resolved unique B/LB substitutions were available, giving Fisher exact two-sided **p = 1.0**. I therefore do **not** claim statistically significant pocket enrichment.

### Independent population-genetic support

gnomAD reported for GLA:

- LoF: **4 observed / 28.178 expected**, `oe = 0.1420`, `oe_lof_lower = 0.0699`, `oe_lof_upper = 0.3248`;
- missense: **203 observed / 323.684 expected**, `oe = 0.6272`;
- `pLI = 0.99980`.

This supports strong purifying selection against GLA LoF variation. It does not by itself establish Fabry disease for a particular carrier or distinguish Fabry from other GLA-related phenotypes.

### What remains uncertain for the disease link

ClinVar is a curated aggregate of submitter assertions, not the underlying case-level genotypes. Distinct VCV accessions are not necessarily independent families, and multiple submitters can reuse the same evidence. No segregation analysis, unaffected-family control, GLA enzyme-activity measurement, protein-abundance measurement, or isogenic perturbation was rebuilt. The missing observation for variant-level causal mechanism is a controlled functional series—ideally WT, catalytic-dead/null, representative variant, and corrected/isogenic controls measuring GLA activity, abundance and localization. The gene-level causal conclusion is strong; each VUS, conflicting allele, and even some individually classified missense alleles remain unresolved.

## 2. Target-drug: direct GLA engagement by migalastat

### Ligand identity and structure selection

PubChem resolved migalastat to **CID 176077**, formula **C6H13NO4**, InChIKey **LXBIFEVIBLOUGU-DPYQTVNSSA-N**. The downloaded 3D SDF gave the same formula and InChIKey through RDKit. RCSB chemical component **DGJ** has the same stereo InChIKey. This exact match was required before treating a crystallographic ligand as migalastat.

This identity check mattered: **3GXT contains NOJ (1-deoxynojirimycin), not DGJ**, and **3S5Z/3GXP contain galactose**, so those were not counted as migalastat complexes. The principal GLA–DGJ coordinates were **3S5Y** (2.105 Å) and **3TV8** (2.639 Å). 3S5Y has no engineered substitution in `_struct_ref_seq_dif`; 3TV8 contains **D139A**, so it is not a WT-only comparison.

### Measured binding pocket and residue interactions

Using protein and ligand heavy atoms only, with a 4 Å contact cutoff and a 3.6 Å N/O polar-contact cutoff:

- In **3S5Y chain A**, 11 protein residues had at least one atom within 4 Å: **W47, D92, D93, Y134, C142, K168, D170, E203, Y207, R227, D231**. Chain B gave the same 11-residue set.
- Selected chain A/B distances were:
  - DGJ ring **N5–D170 OD2:** **2.73 / 2.75 Å**;
  - **O2–D231 OD1:** **2.73 / 2.57 Å**;
  - **O4–D92 OD1:** **2.60 / 2.67 Å**;
  - **O3–K168 NZ:** **2.68 / 2.65 Å**;
  - **O6–D93 OD2:** **2.85 / 2.86 Å**;
  - **O2–E203 OE2/OE1:** **2.56 / 2.57 Å**;
  - **O3–R227 NH1:** **3.05 / 3.02 Å**.
- **3TV8** reproduced the same dense pocket and most contacts in both chains, although D170 was beyond 4 Å in that coordinate set. Thus the conclusion does not depend on one chain or one refined structure.

These distances support a network of hydrogen-bond/electrostatic interactions and close shape complementarity. Because no hydrogen coordinates or protonation states were inferred, they are not claims about exact protonation or individual bond energies. The same residues contact galactose in 3S5Z/3GXP, placing migalastat in the active-site pocket rather than a remote allosteric site.

Raw contact lists and atom pairs: `../analysis/out/ligand_contacts.json` and `../analysis/out/ligand_contacts.txt`.

### Functional biochemical support

Numeric PubChem result rows for CID 176077 gave GLA/PBMC IC50 values of **13 nM at pH 7** (AID 1435345), **42 nM at pH 4.6** (AID 1435344), **70 nM** in AID 240937 and AID 488405, and **80 nM** in human PBMCs (AID 1440004). These rows support biochemical inhibition, but IC50 is assay-dependent and is not a dissociation constant. The co-crystal is the direct physical-binding observation; no docking was used.

### Conformational effect relative to unbound GLA

The reference was 3S5Y chain A. Cα superposition used the structured core **residues 32–415** (384 common residues) to avoid the flexible C-terminal residue 421 dominating the fit. Pocket calculations used the 35 residues within 8 Å of DGJ; first-shell side-chain calculations used the 11 contact positions and common side-chain heavy atoms.

| Comparison to 3S5Y A | Core Cα RMSD | Pocket Cα RMSD after local fit | First-shell side-chain heavy-atom RMSD |
|---|---:|---:|---:|
| 3S5Y chain B | 0.196 Å | 0.073 Å | 0.409 Å |
| 3S5Z galactose-bound A/B | 0.181–0.209 Å | 0.144–0.184 Å | 0.229–0.464 Å |
| 3HG2 empty-active-site A/B | 0.254–0.343 Å | 0.123–0.142 Å | 0.383–0.555 Å |
| 3GXN apo A/B | 0.393–0.397 Å | 0.245–0.253 Å | 0.655–0.663 Å |

The apo structures therefore showed **0.254–0.397 Å core Cα RMSD**, **0.123–0.253 Å pocket Cα RMSD**, and **0.383–0.663 Å first-shell side-chain RMSD**. These values are small and overlap the variation among chains, resolutions and other ligand-bound states. I found no consistent large backbone opening or global conformational transition upon DGJ binding.

This does **not** measure the proposed chaperone effect. Crystallographic snapshots cannot establish conformational dynamics, folding efficiency, lysosomal trafficking, thermodynamic stabilization or cellular residence time. Those require measurements such as thermal/chemical denaturation, HDX-MS, protease sensitivity, trafficking assays or pulse-chase experiments.

## 3. Selectivity against related human glycosidases

### Direct structural off-target evidence

A PDB search for non-polymer component **DGJ** returned **11 entities**. Five entries were human proteins:

| Human protein | UniProt | DGJ-bound PDB entry, resolution | Measured contacts |
|---|---|---|---|
| GLA | P06280 | 3S5Y, 2.105 Å; 3TV8, 2.639 Å | 10–11 residues per GLA chain |
| alpha-N-acetylgalactosaminidase (NAGA) | P17050 | **4DO5, 1.51 Å** | 11 residues in each chain |
| beta-galactosidase (GLB1) | P16278 | **3THD, 1.79 Å** | 14 residues in each of four chains |
| myogenesis-regulating glycosidase (MYORG) | Q6NSJ0 | **7QQG, 2.43 Å** | 10–11 residues per chain |

Thus broad GLA-only binding selectivity is contradicted by direct structural observations. A co-crystal establishes binding under crystallization conditions; it does not by itself establish affinity, inhibition, or clinically relevant occupancy at a therapeutic exposure.

For NAGA, a global sequence alignment with GLA (match 2, mismatch -1, gap open -10, gap extend -0.5) gave **49.0% identity over 408 aligned GLA positions**. **10 of the 11 GLA first-shell residues were identical in the alignment**; the exception was **GLA E203 → NAGA S188**. NAGA 4DO5 showed the corresponding active-site network: W33, D78, D79, Y119, C127, K154, D156, Y192, R213 and D217, with M128 also within 4 Å. NAGA N5–D156 distances were **2.74/2.71 Å** in chains A/B, and O2–D217 was **2.57 Å** in both. The 4DO5 construct contains N184Q, which should be considered when interpreting that entry.

### Numeric enzyme-assay evidence

The following values were parsed from the `Standard Type`, `Standard Relation`, `Standard Value` and `Standard Units` columns of PubChem assay CSV rows for CID 176077. `PUBCHEM_ACTIVITY_OUTCOME`, activity score and free-text assay interpretation were not used. “Nominal ratio” is the off-target IC50 divided by the 70 nM GLA row from AID 240937; it is **not** a matched-assay selectivity constant or a Kd ratio.

| Enzyme/assay | Raw migalastat result | AID | Nominal IC50 ratio vs 70 nM GLA |
|---|---:|---:|---:|
| GLA and PBMC alpha-galactosidase | 13, 42, 70, 70 and 80 nM across rows | 1435345, 1435344, 240937, 488405, 1440004 | reference range |
| Human beta-galactosidase/GLB1 | **90 µM** IC50; **89% inhibition at 100 µM** | 240897; 1330606 | 1,286 |
| GBA1/acid beta-glucosidase | **350 µM** IC50; **<10% inhibition at 100 µM** | 466670; 1330607 | 5,000 |
| GBA2 | **100 µM** IC50 | 466671 | 1,429 |
| Lysosomal alpha-glucosidase/GAA | **6 µM** IC50; **<10% inhibition at 100 µM** in another assay | 466672; 1330608 | 86 |
| Glycogen-debranching enzyme | **10 µM** IC50 | 466673 | 143 |
| Alpha-L-fucosidase, cytosolic beta-glucosidase/GBA3, beta-mannosidase, maltase-glucoamylase, lysosomal alpha-mannosidase | Each **<50% inhibition at 1,000 µM** | 243638, 243639, 243640, 243650, 243651 | not calculated |

The GBA1 350 µM row carries the raw comment `Outside typical range`. The GAA results are assay-dependent and not concordant in a simple concentration-response interpretation: a 6 µM IC50 and <10% inhibition at 100 µM cannot be merged without matched substrate, pH, enzyme source and curve data. I report both rather than selecting the more favorable value.

No NAGA- or MYORG-named assay or target accession appeared among the 230 CID-linked PubChem assay summaries retrieved. Consequently, their affinity and functional potency remain missing. The selectivity conclusion is therefore deliberately bounded:

- **Supported:** potent GLA inhibition; weaker micromolar activity against several other enzymes; direct physical binding to NAGA, GLB1 and MYORG; substantial assay-format dependence.
- **Not supported:** absolute specificity, a single quantitative selectivity fold across all human glycosidases, or clinical off-target relevance at therapeutic exposures.
- **Missing observations:** matched-concentration IC50/Kd measurements for GLA, NAGA, GLB1, MYORG and a broader glycosidase panel; direct cellular target-occupancy measurements; and free-drug exposure at relevant tissues.

## Reproducibility and audit trail

Key aggregated values: `../analysis/out/key_findings.json`.

Important executed analysis paths:

- ClinVar acquisition and parsing: `../analysis/fetch_clinvar_summary.py`, `../analysis/fetch_clinvar_tail.py`, `../analysis/parse_clinvar.py`.
- Protein mapping and structure distances: `../analysis/map_variants.py`; outputs `clinvar_gla_flat.csv`, `clinvar_missense_mapped.csv`, `variant_structure_map.csv`, and `variant_final_counts.json`.
- gnomAD query: `../analysis/out/gnomad_gene_constraint.json`.
- Ligand contacts: `../analysis/analyze_contacts.py`, `../analysis/analyze_naga.py`; outputs `ligand_contacts.txt`, `naga_dgj_contacts.txt`.
- Conformational superposition: `../analysis/compare_conformations.py`, `../analysis/conformation_detailed.py`; output `conformation_detailed.txt`.
- PDB-wide DGJ identity check: `../analysis/inspect_dgj_entries.py`; output `dgj_entry_identity.json`.
- PubChem numeric extraction and assay table: raw CSVs in `../analysis/data/pubchem_assays/`, `../analysis/out/pubchem_migalastat_numeric_rows.json`, and `../analysis/out/selectivity_numeric_summary.csv`. Only numeric measurement columns and assay/target identity were used.
- Final aggregation and figure: `python ../analysis/build_report_data.py` from `/app`, producing `key_findings.json`, `selectivity_numeric_summary.csv`, and `gla_variant_sequence_structure.png`.

No claim depends on a docking pose or docking score. Structural contacts are measured from deposited coordinates; predictions are limited to the explicitly labeled sequence alignment and unresolved mechanistic interpretations.
