# TTR in ATTR cardiomyopathy and tafamidis engagement

**Analysis date:** 2026-12-18  
**Scope:** public variation, population-frequency, cardiac-proteomic, ex-vivo structural, protein-footprinting, and small-molecule structure data. No published conclusion, pathway record, drug-target database, or curated mechanism statement was used as evidence. Third-party mechanism annotations embedded in some structure records were ignored; structure titles and tissue fields were used only for provenance.

## Bottom line

The strongest reconstructed disease evidence is that **TTR is a major and specifically enriched component of ATTR myocardial amyloid and that patient-derived cardiac fibrils directly contain WT or variant TTR**. ClinVar/gnomAD and the known V30M/V122I alleles support a hereditary disease association, but they are not our own patient-level causal experiment. The data do **not** show that ageing causes TTR tetramer dissociation, and the donor-age variable is absent.

For tafamidis, the target-drug link is **direct experimental structural evidence of binding**: ten X-ray co-crystal entries contain the exact PubChem molecule as RCSB `3MI`, with a conserved contact set in WT and eight variant TTR backgrounds. Those structures show ligand-bound TTR assemblies, but they do **not** measure affinity, subunit-exchange kinetics, or a reduced tetramer-dissociation rate. Thus binding is established; kinetic stabilization of the quaternary state is supported structurally but not directly demonstrated by my analyses.

| Claim | Highest evidence level reached | Assessment |
|---|---|---|
| Pathogenic TTR variants cause hereditary ATTR | Clinical-genetic association and expert review; not a new perturbation or segregation analysis | Strong supporting association, not causal proof from this analysis alone |
| TTR is the protein deposited in myocardial ATTR amyloid | Direct molecular measurement in patient-derived fibril coordinates plus independent proteomic convergence | Strong |
| WT TTR can form cardiac amyloid | Direct sequence/coordinate observation in WT fibrils from cardiac tissue | Strong for deposition of WT protein |
| WT ageing causes tetramer dissociation/deposition | No age comparison; age fields absent from 20 EMDB records | Unresolved |
| Variants/WT ageing act through tetramer dissociation | Static fibril endpoint plus inconclusive exploratory HDX; no time-resolved tetramer/monomer measurement | Not established |
| Tafamidis binds TTR | Direct X-ray crystallographic measurement, chemical identity match, and independent structural convergence | Strong |
| Tafamidis stabilizes the TTR tetramer | Ligand-bound assemblies and pocket conservation only; no kinetic or dose-response perturbation | Plausible and structurally supported, not directly established |

## Data processing and reproducibility

All scripts are in `analysis/scripts/`; compact result tables and machine-readable summaries are in `analysis/processed/`; downloaded source records are under `analysis/raw/`; run logs are under `analysis/logs/`. `analysis/processed/report_values.json` collects the principal numbers, and `analysis/processed/analysis_checksums.tsv` contains SHA-256 hashes of the result files.

Principal sources and transformations:

- **TTR sequence/locus:** UniProt `P02766` (147-aa precursor; residues 1–20 are the signal peptide) and Ensembl `ENSG00000118271` (GRCh38 chr18:31,557,008–31,606,585). “Mature position” below means precursor position minus 20.
- **ClinVar:** indexed GRCh38 VCF region plus the GRCh38 `variant_summary.txt.gz` snapshot. I retained `GENEINFO=TTR:7276`, yielding 446 alleles, joined the aggregate summary by `ALLELEID`, parsed `p.` changes and phenotype strings, and classified only exact `Pathogenic`, `Likely_pathogenic`, or `Pathogenic/Likely_pathogenic` values as P/LP.
- **gnomAD:** gnomAD v4 GraphQL gene-variant response for TTR (`gnomad_r4`). Variants were joined by `18-position-ref-alt`; exome and genome AC/AN were summed for matched variants only.
- **Cardiac proteomics:** PRIDE `PXD058715`, file `P23001_158samp_kj6_Report_2.xls.xlsx`, with supplied `Sample-MetaData.xlsx`. I used only `PG.Quantity`, `PG.Genes`, and sample labels. Of 114 quantity columns, all 114 matched metadata; ten pooled-reference samples were excluded, leaving 76 ATTR and 28 AL subjects, each with a unique subject identifier.
- **Ex-vivo fibril structures:** RCSB entries located through structure search, followed by UniProt sequence alignment of entity sequences and direct ATOM-sequence checks for nine downloaded coordinate sets. Tissue labels were recorded separately from title text.
- **Tafamidis structures:** RCSB chemical-component query for `3MI` returned exactly ten entries. Biological-assembly CIFs were parsed with Gemmi; protein chains were aligned to mature TTR, and heavy-atom ligand–residue contacts were calculated at ≤4.0 Å. PubChem CID `11001318` SDF and the RCSB CCD InChIKey were compared with RDKit.
- **HDX exploratory analysis:** PRIDE `PXD071902` peptide-level workbooks. Five time points and two replicate blocks were parsed; low-confidence values were excluded, and charge/replicate measurements were reduced to a median per peptide/state/time. WT and V30M were matched by start/end positions. Overlapping peptides were treated as pseudo-replication, and a 10-residue-midpoint-bin sensitivity analysis was added.

## Link 1: TTR variants, myocardial deposition, and the causal-protein claim

### 1.1 Human variation supports the hereditary disease link

The ClinVar extract contained 446 TTR alleles: 132 P/LP, 129 benign/likely benign, 138 VUS, 46 conflicting, and one other. Of the 132 P/LP alleles, 130 were missense. Their aggregate `PhenotypeList` contained “amyloid” for 125/132; only 3/132 contained the literal word “cardiomyopathy.” The latter is **not** a count of cardiac involvement: phenotype strings are aggregated across submissions and use incomplete, heterogeneous terminology. Eighty P/LP alleles had either expert-panel/practice-guideline review or multiple submitters without conflicts. These are submitter/review counts, not counts of independent patients or meioses.

Two well-reviewed examples illustrate the numbering mapping and population context:

| Allele | ClinVar classification and review | Submitters | gnomAD AC/AN |
|---|---|---:|---:|
| Precursor p.Val50Met = mature V30M | Pathogenic; multiple submitters, no conflicts | 45 | 92 / 1,614,098 |
| Precursor p.Val142Ile = mature V122I | Pathogenic/Likely_pathogenic; multiple submitters, no conflicts | 54 | 1,433 / 1,614,082 |

These are clinical-genetic associations, not functional proof. Population rarity was not decisive by itself. Among only the 28 P/LP and 82 B/LB alleles matched in the gnomAD response, 27/28 P/LP and 74/82 B/LB had AF <10⁻⁴; a Fisher test on that threshold table gave odds ratio 2.92 and p=0.443. The V122I frequency also shows that a pathogenic allele need not be extremely rare in the population. gnomAD allele frequencies do not estimate penetrance, and this was not a case-control association test.

**Strength:** association plus independent clinical review. **Missing for causal proof:** patient-level segregation or a properly matched case-control burden test, ideally with genotype, cardiac phenotype, and ancestry; and an isogenic functional test of each variant's effect on tetramer stability and aggregation.

### 1.2 Cardiac proteomics shows strong ATTR-specific TTR enrichment

After log2 transformation and per-sample median centering over detected proteins, TTR protein group `P02766` had:

- mean normalized log2 abundance 7.207 in ATTR versus 3.855 in AL, a difference of **3.352 log2 units**, or **10.21-fold** on the geometric-mean scale;
- Welch t=11.41, p=6.81×10⁻¹⁶; Mann–Whitney p=9.16×10⁻¹²;
- ROC AUC 0.9375 for ATTR greater than AL and Cliff's δ=0.875;
- BH-adjusted FDR=3.35×10⁻¹² across 4,926 testable protein groups;
- **rank 1 of 4,926 by both Welch p-value and descending effect size**.

The result was not explained by acquisition date: a model with ATTR status plus acquisition-date fixed effects gave an ATTR coefficient of 3.400 log2 units (HC3 p=2.21×10⁻²⁵); five dates contained both groups. TTR's median within-sample percentile among detected proteins was 99.74% in ATTR and 93.87% in AL. Thus TTR was usually detectable in AL as well, not an on/off diagnostic marker.

Selected controls argued against a nonspecific plasma-protein shift: albumin's adjusted mean difference was only 0.409 log2 (p=0.0266), while RBP4 (−0.110, p=0.516), APOE (−0.367, p=0.298), and MYL3 (−0.021, p=0.955) were not significantly different. These are selected comparisons, not a substitute for the proteome-wide scan.

**Strength:** robust association in a moderately sized, unique-subject cohort with a disease comparator and batch sensitivity analysis. **Limitation:** this is bulk endomyocardial tissue, not spatially resolved amyloid. AL is a different amyloid disease, not healthy myocardium. Age, sex, TTR genotype, disease stage, treatment, and exact amyloid burden were absent, so residual confounding and circulating TTR cannot be excluded.

See `analysis/processed/cardiac_proteome_summary.json`, `cardiac_proteome_DE.tsv`, and `cardiac_TTR_by_sample.tsv`.

### 1.3 Patient-derived fibril coordinates directly establish myocardial TTR deposition

To test deposit composition rather than bulk abundance alone, I aligned fibril-structure sequences to UniProt TTR and checked the actual ATOM sequences where coordinates were downloaded.

Among nine coordinate-audited entries, five had WT TTR sequence in every modeled chain and four had a variant sequence; each model contained five or six protein chains with 89–93 resolved residues per chain. Directly observed variants included P24S (`8E7I`), V30M (`9BZS`), T60A (`9D21`), and V122I (`9PX9`). Across the wider 23-entry candidate set, entity sequences also identified I84S and a C-terminal valine deletion in `9BDM`/`9BDR`; the deletion cannot be assigned unambiguously to adjacent V121 versus V122 from the sequence alignment alone.

Four entries had both a WT sequence and an explicit WT/wild-type title: `8E7D`, `8E7H`, `8G9R`, and `8GBR`. Three of these (`8E7D`, `8G9R`, `8GBR`) also had an explicit `Heart` or `Cardiac` tissue field; `8E7H` was described as cardiac in its title. Their resolutions were 3.28–3.70 Å by electron microscopy. This is direct structural evidence that **WT TTR itself can be the protein in cardiac amyloid fibrils**, not merely that TTR abundance is elevated in ATTR biopsies.

One audit discrepancy is important: `9NNN` is titled as a D38A variant, but its deposited entity and ATOM sequence match WT across the ordered chain. I therefore counted it as WT sequence, not as independent confirmation of D38A in the fibril.

**Strength:** direct measurement and independent structural convergence for TTR/WT/variant deposition. **Limit:** these are selected deposited fibril structures, not a population sample, and they do not quantify age-dependent incidence or prove that every TTR deposit causes cardiomyocyte dysfunction.

See `analysis/processed/cardiac_fibril_entity_audit.tsv`, `cardiac_fibril_coordinate_audit.tsv`, and `cardiac_fibril_summary.json`.

### 1.4 Tetramer dissociation and WT ageing remain the weak links

The fibril endpoint shows the final aggregated state; it does not show the preceding dissociation step or its kinetics. My attempt to add quantitative variant-dynamics evidence from HDX was not conclusive:

- At 30 s, 95 matched WT/V30M peptides had median V30M−WT uptake of +1.712 percentage points D (`%D`), with nominal Wilcoxon p=0.00402.
- At 150 s the median was +1.911 points, nominal p=0.000825.
- However, peptides overlap and are not independent. When peptide midpoints were averaged into 10-residue bins, only 9/13 bins were positive at 30 s (Wilcoxon p=0.216) and 10/13 at 150 s (p=0.0942); other time points were also non-significant at bin level. Effects were regionally heterogeneous, including negative differences in some segments.

Therefore these data should not be promoted to “V30M causes global tetramer dissociation.” They are compatible with altered local exchange/dynamics, but that is all. A tolcapone control in the same workbook reduced WT exchange (for example, −1.421 percentage points at 150 s across 122 peptides), showing that the assay can detect ligand-associated protection; **tolcapone is not tafamidis**, and this result was not used as evidence for the requested drug.

Ageing was not testable. None of 20 downloaded EMDB sample records contained an age-like field, and the cardiac proteomics metadata had no age variable. Consequently, “WT ageing causes dissociation and myocardial deposition” remains unestablished even though WT TTR is directly observed in cardiac fibrils.

**Observation needed:** an age-stratified, genotype-confirmed WT-ATTR series with donor age, quantitative cardiac amyloid burden, and a pre-fibril tetramer/monomer measurement; ideally longitudinal human samples or an aged human-WT-TTR model showing an age-dependent rise in dissociation/misfolding before deposition. A causal test would additionally intervene on the age-linked dissociation process and show reduced subsequent amyloid. For variants, matched isogenic WT/V30M/V122I systems with equal protein concentration and secretion should be followed over time by native MS, subunit exchange, SEC/AUC, or another direct tetramer/monomer assay, with aggregation and cardiac-functional endpoints.

## Link 2: tafamidis binding and the TTR quaternary state

### 2.1 Chemical identity and experimental binding are unambiguous

PubChem name-to-CID lookup returned CID 11001318. Its downloaded 3D SDF gave InChIKey `TXEIIPDJKFWEEC-UHFFFAOYSA-N`, identical to the InChIKey in RCSB chemical component `3MI`. The RCSB `3MI` name is the same dichlorophenyl-benzoxazole carboxylic acid.

The RCSB chemical-component query returned exactly ten entries containing `3MI`: `3TCT`, `4HIS`, `6E6Z`, `6E72`, `6E74`, `6E77`, `6FFT`, `8YQD`, `9S94`, and `9S95`. All were X-ray diffraction structures at 1.2–2.0 Å. This is experimentally measured electron-density-derived structural data, not docking or a predicted pose.

After mapping contacts to mature TTR numbering and collapsing symmetry/alternate ligand copies by residue position:

- `Lys15`, `Leu17`, `Leu110`, and `Ser117` contacted ligand in **10/10 entries**;
- `Ala108` was present in **8/10**;
- `Thr106` and `Thr119` were less universal (6/10 and 5/10);
- the median number of contact residues per modeled ligand instance was 5.5 at the 4.0 Å cutoff.

There were 36 modeled ligand instances when alternate conformations and symmetry copies were counted separately; this is not 36 independent binding sites.

The deposited TTR sequences included WT in two entries and eight distinct non-WT substitutions: V122I (`4HIS`), V30M (`6E72`), L55P (`6E74`), D38A (`6E77`), S52P (`6FFT`), A97S (`8YQD`), L111M (`9S94`), and I68L (`9S95`). Conservation of the same principal contacts across this set is independent convergence that binding is not restricted to one WT crystal form. It does not establish equal affinity for every variant.

See `analysis/processed/tafamidis_structural_summary.json`, `tafamidis_contacts.tsv`, `tafamidis_contact_frequency.tsv`, and `tafamidis_structure_variants.tsv`.

### 2.2 Stabilization of the tetramer is not directly measured here

Nine of the ten biological-assembly records contained four protein chains and `8YQD` contained two. However, the apo `1TTA` assembly also contained four chains. Crystallization and assembly annotation can therefore select or generate the tetrameric state; tetramer presence in the holo structures cannot demonstrate a shift in the dissociation equilibrium. Some ligand models contacted two protein chains while others did not, depending on assembly/construct representation, so I did not use a simple bridge count as proof of stabilization.

**Strength:** direct binding plus conserved pocket contacts across WT and variant structures. **Missing observation:** a tafamidis dose-response demonstrating a reduced tetramer-dissociation or subunit-exchange rate in the same WT and variant preparations, with vehicle and binding-site-specificity controls, and a linked reduction in monomer/misfolded aggregate formation. Native MS, analytical ultracentrifugation/SEC, or time-resolved subunit-exchange FRET would provide the required measurement; an inactive analog or competition with a site blocker would control for nonspecific effects. Binding affinity should be measured separately if claimed, because occupancy in a crystal does not supply a Kd.

## Overall assessment

The reconstructed chain is strongest at the two ends of the deposited-molecule observation: **TTR is directly present in human myocardial amyloid, and tafamidis is directly bound in TTR structures**. Human variation supports hereditary causality, and proteomics independently shows large ATTR-associated TTR enrichment. The chain is incomplete at the dynamic and age-dependent steps: pathogenic-variant/WT ageing → tetramer dissociation, and tafamidis binding → quantitatively stabilized tetramer in disease-relevant variants. Those gaps should remain explicit rather than being filled with docking, static B-factors, pathway annotations, or an assumption that a tetramer in a crystal proves kinetic stabilization.
