# Influenza PA endonuclease and baloxavir engagement: evidence rebuild

**Analysis date:** 2026-12-18 (UTC)  
**Scope:** influenza A and B PA N-terminal endonuclease domain (approximately residues 1–198), and baloxavir acid binding and variant sensitivity. No mechanistic database, published abstract, or conclusion-bearing source was used to infer the findings below.

## Bottom line

| Question | Evidence obtained | Strongest defensible level | Conclusion and limitation |
|---|---|---|---|
| Is PA-Nter conserved across influenza A and B? | 189,400 A and 24,584 B PA protein records; A/B structural superposition | Direct sequence and coordinate measurement | The catalytic/polar core and three-dimensional pocket are highly conserved within each type and structurally similar between types. Whole-domain A/B sequence identity is only moderate, and several lining residues differ. |
| Is PA-Nter essential? | Controlled A/CA04 viral-passage mutant pool, WT-plasmid error control, mutant-plasmid input, matched no-drug passages and replicates | Perturbation with controls, plus sequence/structural convergence | Nonsense alleles and missense alleles at E80/D108/E119/K134 are strongly depleted after passage in A. This supports a substantial viral-fitness requirement, especially for the catalytic pocket. It is not an isogenic PA-Nter knockout, does not isolate endonuclease catalysis from all full-PA functions, and no equivalent B perturbation was performed. |
| Does baloxavir acid directly engage PA-Nter? | Analysis of raw coordinates from nine liganded A/B crystal structures, with an apo control | Direct structural measurement, not docking | Yes. BXA occupies the same metal-adjacent pocket in A and B and makes recurrent oxygen–metal and polar/backbone contacts. No Kd, kinetics, enzyme IC50, or cellular EC50 was measured here. |
| Do variants alter engagement? | WT/mutant coordinate comparisons, natural sequence counts, and drug-passage selection | Direct structural comparison plus controlled viral selection | I38T preserves the overall pose and metal contacts; E119D removes the measured short Glu119 contact; A36V is indirect/second-shell. Drug passage strongly selects I38T or I38M depending on replicate. These observations do **not** quantify affinity loss or clinical fold-resistance. |

## Data and processing

### Public data

- **NCBI Protein:** `txid197911[Organism:exp] AND PA[Gene]` returned **189,400** A records; `txid11520[Organism:exp] AND PA[Gene]` returned **24,584** B records. All IDs and FASTA batches are under `analysis/data/ncbi_pa/`.
- **UniProt:** 2,620 PA records were retrieved for accession-based reference sequences and A/B alignment mapping: 2,557 A and 63 B. Retrieval metadata reports release **2026_04**, dated 2026-11-04. References used here were P03433 (A/PR/8/1934), O36432 (B), and the CA04 sequence translated from `FJ966081_PA_CDS.fasta`.
- **RCSB PDB:** analyzed `6FS6`, `6FS7`, `6FS8`, `6FS9`, `7K0W`, `7KAF`, `7KBC`, `8T5V`, and `8T5W`; `6FSB` was checked as an apo I38T control. These are A WT/I38T/A36V/E119D and B WT/I38T complexes, including independent loop-truncated constructs. Entry resolutions were **1.65–2.29 Å**. `7PLR` was excluded because its polymerase is not influenza PA. A search for additional E4Z entries found only non-influenza viral structures beyond the influenza set analyzed.
- **PubChem:** baloxavir acid CID **124081876** and baloxavir marboxil CID **124081896**, including raw SDF files.
- **SRA/ENA:** project **PRJNA1068360**, 20 passage libraries and the WT/mutant plasmid runs `SRR35949763` and `SRR35949762`. Passage aliases encode P1–P5, drug/no-drug condition, and replicate. Exact run metadata are in `analysis/data/ena_PRJNA1068360_runs.tsv`.

### Main computations

1. `analysis/scripts/download_ncbi_pa.py` and `analyze_ncbi_pa.py` collapsed identical full amino-acid sequences only for alignment efficiency, then counted both database records and unique sequences. Exact-length proteins used direct numbering; other lengths were placed by BLOSUM62 local alignment to the full-length reference. Positions **1–198** were analyzed. Ambiguous characters such as X remain in the denominator, so the reported frequencies are conservative.
2. `analyze_pa_sequences.py` performed the smaller UniProt analysis and A/B position mapping. `compare_ab_pocket.py` fitted mapped Cα atoms with SVD superposition and compared 34 common BXA heavy-atom names.
3. `analyze_structures.py` selected the E4Z copy nearest the two metal ions in each chain, calculated minimum residue–ligand distances, used **3.5 Å** for listed polar contacts and **4.0–4.5 Å** for pocket-lining contacts, and measured ligand–metal distances. `compare_structure_variants.py` fitted common Cα atoms and calculated pocket-Cα and ligand heavy-atom RMSDs.
4. For the viral library, first mates were streamed from NCBI/ENA; all samples except `SRR27709519` were represented by approximately 50,000-read subsets, while `SRR27709519` used the full downloaded first-mate file as noted below. Reads were mapped to the CA04 PA CDS with minimap2 `-c --cs -k 10 -w 3 -A 1 -B 1 -O 2 -E 1 --secondary=no`. Primary alignments with MAPQ ≥20 and span ≥60 nt were counted by `count_paf_codons.py`; codons **1–247** had adequate coverage in every passage library. The custom parser was checked by direct FASTQ k-mer counting at codon 38.
5. `analyze_dms_selection.py` defined input-enriched alleles against the WT plasmid and calculated class-specific recovery after passage. Details and sensitivity thresholds are below.

## 1. Disease–target link

### 1A. Within-type conservation is strong, especially at the catalytic core

The NCBI analysis produced:

| Measure | Influenza A | Influenza B |
|---|---:|---:|
| Input PA records | 189,400 | 24,584 |
| Exact unique amino-acid sequences | 57,225 | 5,240 |
| Median record-weighted consensus frequency, positions 1–198 | 0.998517 | 0.999205 |
| Positions with consensus frequency ≥95%, record-weighted | 181/198 | 197/198 |
| Positions with consensus frequency ≥99%, record-weighted | 161/198 | 195/198 |
| Median consensus frequency after unique-sequence weighting | 0.996039 | 0.996509 |
| Positions ≥95% after unique-sequence weighting | 177/198 | 197/198 |
| Positions ≥99% after unique-sequence weighting | 153/198 | 184/198 |

Record weighting reflects database abundance and is vulnerable to redundant sequencing of the same strain; unique-sequence weighting reduces that redundancy but is not a population-genetic sample. Both analyses nevertheless show high within-type conservation.

The principal polar/metal-site residues had these record/unique consensus frequencies:

| A position | B position | Residue | A record frequency | A unique frequency | B record frequency | B unique frequency |
|---:|---:|---|---:|---:|---:|---:|
| 41 | 41 | H | 0.999525 | 0.998852 | 0.999918 | 0.999611 |
| 80 | 81 | E | 0.999579 | 0.998658 | 0.999388 | 0.997297 |
| 108 | 109 | D | 0.999408 | 0.998088 | 0.999429 | 0.997304 |
| 119 | 120 | E | 0.999414 | 0.998052 | 0.999266 | 0.996534 |
| 134 | 135 | K | 0.999243 | 0.997552 | 0.999185 | 0.996160 |

Position 38 was also highly conserved: A I38 frequency **0.996366** by records and **0.992264** by unique sequences; B I38 frequency **0.999959** and **0.999806**, respectively. In A, I38T occurred in **62/187,410** mapped records and I38V in **493/187,410**. In B, the only recorded non-I38 residue at the mapped site was V in **1/24,462**. These are database counts, not clinical prevalence estimates, and treatment history is not attached to them.

**Counterevidence to a blanket “highly conserved across A and B” statement:** the CA04 A versus B O36432 alignment gave **68 identical residues among 184 aligned N-terminal positions (0.369565)**. Only **9/15** aligned pocket-lining positions were identical for CA04; differences included A20/B20, Y24/F24, K34/M34, A36/F36, A37/N37, and I120/V121. Thus the defensible claim is conservation of the catalytic/polar core and pocket architecture, not high whole-domain A/B sequence identity or invariance of every lining residue.

### 1B. A/B structures support pocket-level, not merely sequence-level, conservation

After fitting **62 pocket Cα atoms**, the A `6FS6:A` and B `6FS8:A` pockets had Cα RMSD **0.619 Å**; the 34 common BXA heavy atoms had RMSD **0.734 Å** after that pocket fit, with centroid displacement **0.599 Å**. For context, the global fit over 163 mapped Cα atoms was **1.324 Å**. The bound pose and catalytic geometry are therefore similar despite the moderate sequence identity. This is structural conservation evidence, not a measurement that every mutant has identical activity.

### 1C. Controlled A viral passage supports a fitness requirement

The WT plasmid was essential as a sequencing-error control: it contained the same low-frequency codon hotspots later visible in passage libraries. For the primary analysis, an input codon allele was retained when it had at least **8 reads**, input frequency at least **0.001**, and input frequency at least both **3× its WT-plasmid frequency** and **0.0005**. This selected **529 alleles**:

- 144 synonymous;
- 344 missense outside the predefined core;
- 12 missense at E80, D108, E119, or K134 (the core side-chain contacts with qualifying input alleles; H41 had none);
- 29 nonsense.

For each class, recovery was `(passage counts for selected alleles / passage coverage exposure) / (input counts / input coverage exposure)`. During the first two no-drug passages, two replicates per passage gave:

| Class | Recovery range across four early no-drug libraries | Interpretation |
|---|---:|---|
| Synonymous | **0.764–0.859** | Least depleted reference class |
| Other missense | **0.392–0.417** | Moderately depleted |
| Core-contact missense | **0.148–0.166** | Strongly depleted |
| Nonsense | **0.101–0.107** | Strongly depleted |

The core class therefore recovered only about 15–17% of its input frequency, while synonymous alleles recovered about 76–86%. Results were not an artifact of one threshold: across strict, base, and loose definitions, early no-drug recovery ranges were **0.654–0.898** for synonymous alleles and **0.047–0.180** for nonsense alleles; core missense recovery remained **0.107–0.172**. Exact per-run values and thresholds are in `analysis/results/dms_selection_summary.json`, `dms_allele_recovery.csv`, and `dms_selected_alleles.csv`.

Nearly all selected input alleles were detectable after passage (**524/529** and **527/529** in the two P1 no-drug replicates), supporting pool continuity rather than a completely unrelated plasmid library. Direct raw-read k-mer counting independently confirmed the codon-38 calls: the ACA/ATA k-mer fraction for SRR27709517 was **0.907679**, versus **0.001037** in its matched no-drug control, consistent with the alignment-based frequencies despite different denominators.

Later passages, especially under drug, showed selective sweeps and increasing hitchhiking of some missense alleles; they should not be interpreted as naive essentiality estimates. The early no-drug comparison is the cleanest fitness signal.

### 1D. What the disease–target evidence does not establish

- The perturbation is pooled competition over codons **1–247** in one A/CA04 system, not an individual isogenic knockout with complementation.
- Nonsense mutations truncate the whole PA protein and can affect functions beyond endonuclease catalysis; they do not by themselves prove that endonuclease activity is the only essential PA function.
- Core missense depletion is consistent with catalytic-pocket importance, but individual alleles were not reconstructed and tested for polymerase activity, viral replication, or rescue. Short reads also do not resolve full viral haplotypes, so linked mutations, population bottlenecks, and hitchhiking can contribute to individual allele trajectories.
- No analogous B mutant pool was analyzed. B essentiality therefore rests on conservation and structure plus extrapolation from A, not on a B-specific perturbation.
- Conservation alone would not establish essentiality; the A passage result is the direct functional evidence.

## 2. Target–drug link

### 2A. The deposited ligand is baloxavir acid, not the prodrug

RDKit reading the raw PubChem SDF gave:

- CID 124081876: **34 heavy atoms**, formula `C24H19F2N3O4S`, InChIKey `FIDLLEYNNRGVFR-CTNGQTDRSA-N`.
- CID 124081896: **40 heavy atoms**, formula `C27H23F2N3O7S`, InChIKey `RZVPBGBYGMDSBG-GGAORHGYSA-N`.

The PDB `E4Z` chemical component has the acid formula and the **same InChIKey** as CID 124081876; the exact comparison returned `acid_matches_E4Z_InChIKey True`. Thus the analyzed complexes contain active baloxavir acid (BXA), while the marboxil prodrug is chemically distinct.

### 2B. Direct binding pocket and interaction mode

In every catalytic chain, the E4Z copy nearest the two Mn ions occupied the same pocket. Across **20 liganded chains/sites**, the two shortest BXA-oxygen-to-metal distances per site ranged from **1.910 to 2.343 Å** (40 contacts). The nearest ligand atoms were O1, O2, or O3. These are direct coordinate-derived metal contacts; the deposited metals are **Mn²⁺**, not a direct measurement of the physiological Mg²⁺ state.

Representative short polar contacts in WT chain A were:

| A residue | A atom–BXA atom | A distance (Å), 6FS6:A | B residue | B atom–BXA atom | B distance (Å), 6FS8:A |
|---|---|---:|---|---|---:|
| H41 | NE2–O2 | 3.487 | H41 | NE2–O1 | 3.138 |
| E80 | OE1–O3 | 2.554 | E81 | OE1–O3 | 2.963 |
| D108 | OD1–O2 | 3.132 | D109 | OD1–O2 | 3.076 |
| E119 | OE2–O1 | 2.930 | E120 | OE2–O1 | 2.922 |
| I120 | O–O1 | 3.089 | V121 | O–O1 | 2.969 |
| K134 | NZ–O1 | 2.766 | K135 | NZ–O1 | 3.016 |

These are distances below 3.5 Å, not assignments of protonation or proof that every contact is a strong hydrogen bond. The E80/E81, D108/D109, E119/E120, backbone-O, and K134/K135 contacts recurred in all six chains of WT `6FS6`; H41 was below the cutoff in **5/6** chains. Both WT B chains had all six listed contacts.

Additional residues with ligand contacts around 4 Å or less included A **20, 21, 24, 26, 34, 37, 38, and 130**, and B **20, 21, 24, 26, 34, 37, 38, 85, and 131**. Together these form a compact pocket combining metal chelation, polar contacts, backbone contact, and hydrophobic/aromatic packing. Detailed values are in `ligand_residue_contacts.csv`, `polar_contacts.csv`, and `metal_contacts.csv`.

`8T5W` contained a second E4Z copy **13.745 Å** from the metal cluster, near D50/I13/N10/E43/F46. It was excluded as a remote/noncatalytic copy rather than averaged into the principal site.

### 2C. Structural sensitivity to variants

| Variant | Own coordinate observations | What can and cannot be concluded |
|---|---|---|
| **I38T, A** | Minimum I38/T38 residue–ligand distance was **3.604 Å** in `6FS6:A` and **3.697 Å** in `6FS7:A`; the short polar/metal network remained. Ligand RMSDs were **0.166 Å** (`6FS6` vs `6FS7`), **0.233 Å** (`7K0W` vs `7KAF`), and **0.302 Å** (`6FS6` vs `8T5W`); corresponding pocket-Cα RMSDs were **0.182**, **0.242**, and **0.221 Å**. | No gross pose loss or collapse is visible in these crystals. The values are close to among-chain coordinate variation and do not establish unchanged affinity, weaker binding, or a resistance fold-change. |
| **I38T, B** | Ligand RMSD **0.355 Å**, pocket-Cα RMSD **0.372 Å** (`6FS8:A` vs `6FS9:A`); direct polar contacts and metal coordination remained. | Same qualitative conclusion as A; no B affinity measurement. |
| **E119D, A** | In `7K0W`, E119 OE1–O1 was **2.707 Å**. In `7KBC`, D119's minimum residue–ligand distance was **4.106 Å** and no ≤3.5 Å E/D119 polar contact remained. Overall ligand RMSD was **0.265 Å** and pocket-Cα RMSD **0.268 Å** versus `7K0W`; metal contacts were retained. | The local direct Glu119 interaction is structurally sensitive, although the global pose is similar. This does not distinguish lost hydrogen bonding, rotamer/construct effects, water-mediated compensation, or quantify affinity. E119D occurred in **8/187,622** mapped A records. |
| **A36V, A** | A36 minimum distance to BXA was **6.664 Å** in `6FS6:A`; V36 was **6.682 Å** in `8T5V:A`. Ligand RMSD was **0.598 Å**, pocket-Cα RMSD **0.416 Å**, and maximum ligand-atom displacement **1.470 Å**. | A36 is second-shell/remote rather than a direct ligand contact. The larger but still modest coordinate shift could reflect indirect effects or crystal/construct differences; no affinity conclusion follows. A36V occurred in **37/187,408** mapped A records. |

The natural-count data therefore show that these variants are rare in the retrieved database but do not establish their treatment origin or clinical frequency. Conversely, database absence would not prove clinical absence.

### 2D. Drug-passage genetics independently converges on residue 38

The mutant-library experiment also provides controlled drug-selection evidence:

- P4 replicate 2 (`SRR27709517`, alias `5-4nM`) had I38T in **15,901/18,151 = 0.876040** codon observations, versus **16/18,260 = 0.000876** in matched no-drug `SRR27709508`.
- P5 replicate 2 (`SRR27709519`, alias `16-2nM`) had I38T in **256,695/264,850 = 0.969209**, versus **21/17,818 = 0.001179** in matched no-drug `SRR27709506`.
- The other replicate took a different route: I38M frequency was **0.900974** in P4 `SRR27709518` and **0.912009** in P5 `SRR27709520`. I38V and I38M also appeared transiently at earlier passages in some replicates.

This is strong evidence that residue-38 substitutions confer a reproducible drug-condition advantage in this experimental passage system. It is not, by itself, proof of direct binding or of clinical resistance: drug selection can act through replication, polymerase activity, epistasis, or other fitness effects. Combined with the co-crystal structures, it is orthogonal convergence on the same pocket residue. No I38M structure or affinity measurement was available in this analysis, so its structural mechanism remains unresolved. No clinical paired-sample claim is made because treatment timing and provenance were not resolved from the available metadata.

### 2E. Missing observations for quantitative target–drug sensitivity

To claim a resistance magnitude, the following would be required for WT and each isogenic variant under matched metal and construct conditions:

- direct affinity measurements such as Kd, kon, and koff;
- purified endonuclease inhibition constants (IC50/Ki);
- viral replication EC50 or fold-resistance with matched controls;
- for clinical statements, sampling time relative to baloxavir treatment and paired pre/post-treatment sequences.

RMSD, contact loss, evolutionary rarity, and drug-passage enrichment are not substitutes for those measurements. Crystallographic constructs also omit variable loops and the rest of the polymerase, and Mn²⁺ coordination may not reproduce the physiological metal environment exactly.

## Final assessment

- **Disease–target:** The strongest supported statement is that the influenza PA catalytic core is conserved across A and B at sequence and three-dimensional pocket levels, and that A viral passage strongly depletes truncating and core-contact missense alleles. This is **controlled perturbation evidence for an A viral-fitness requirement plus direct cross-type conservation**, not definitive proof that PA-Nter endonuclease activity alone is essential in both A and B.
- **Target–drug:** Baloxavir acid **directly occupies the metal-containing PA-Nter pocket in both A and B crystal structures**, with resolved residue-level contacts. This is direct structural engagement. I38T leaves the overall binding geometry largely intact; E119D alters the local Glu119 contact; A36V is indirect. Experimental drug passage strongly selects I38T/I38M, but the public data analyzed here do **not** support numeric affinity losses, IC50/EC50 fold-resistance, or clinical prevalence claims.

## Key reproducibility artifacts

- Sequence summaries: `analysis/results/ncbi_A_sequence_summary.json`, `ncbi_B_sequence_summary.json`, `ncbi_report_facts.json`, `pa_sequence_summary.json`.
- Pocket contacts and geometry: `structure_analysis.txt`, `metal_contacts.csv`, `polar_contacts.csv`, `ligand_residue_contacts.csv`, `variant_site_geometry.csv`.
- Variant superposition: `structure_variant_comparisons.json`, `structure_variant_comparisons.txt`, `ab_pocket_comparison.json`, `ab_ca04_identity.txt`.
- Viral perturbation: `dms_selection_summary.json`, `dms_allele_recovery.csv`, `dms_selected_alleles.csv`, `dms_i38_substitutions.csv`, `kmer_i38t_validation.txt`.
- Drug identity: `drug_identity_check.txt` and raw PubChem/PDB component files under `analysis/data/`.
