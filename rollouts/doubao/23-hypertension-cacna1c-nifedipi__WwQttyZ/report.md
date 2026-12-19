# CACNA1C/Cav1.2 in hypertension and nifedipine engagement

Date: 2026-12-18. All analyses below were run on public summary statistics, expression/quantitative-trait data, sequences, structures, and deposited numerical data. Published reviews, drug labels, mechanism databases, and literature conclusions were not used as evidence. Every reported number is present in `analysis/tables/proof/final_evidence_summary.json` or in the specific table/log named below.

## Bottom line

| Link | Evidence reached | Strength and conclusion |
|---|---|---|
| **CACNA1C/Cav1.2 → blood pressure** | A large SBP GWAS association in the CACNA1C region, vascular expression, and aortic eQTL/SBP colocalization | **Association plus a prior-sensitive statistical colocalization prediction.** It is not a causal demonstration that Cav1.2 calcium influx determines vascular tone, peripheral resistance, or hypertension. |
| **Nifedipine → Cav1.2** | Exact chemical-identity match; an experimental nifedipine–Cav1.1 structure with supported ligand density; complete conservation of the 16 contacted residues in human Cav1.2; convergent human Cav1.2 DHP-site structures; a deposited Cav1.2 current-block series | **Direct physical engagement in a Cav1.1 homolog and strong structural/functional convergence for Cav1.2.** I did not measure a human Cav1.2–nifedipine affinity or obtain a human Cav1.2–nifedipine co-structure. |
| **State dependence and tissue selectivity** | Binding-pocket conservation across Cav1.3/Cav1.4 and broad bulk expression; no paired state or native-tissue concentration-response experiment | **Unresolved.** These data do not establish voltage/use dependence, vascular selectivity, or selectivity over cardiac Cav1.2. |

The polygenic GWAS result argues against this common variant having a large population-level effect on SBP. It does **not** prove that Cav1.2 is physiologically unimportant: many upstream signals could converge on the same channel, and a small common-variant effect says nothing about the necessity or sufficiency of channel activity for acute smooth-muscle contraction.

## 1. Disease–target link

### Data and processing

1. **SBP GWAS.** I used the `GCST006624` Evangelou SBP summary statistics from the EBI GWAS summary-statistics area:
   `http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz`.
   The accompanying README identifies build 37/hg19, `Allele1` as the effect allele, `Effect` as the effect on untransformed mmHg, and `N_effective` as sample size multiplied by imputation quality. I parsed **7,088,121** autosomal rows with `analysis/scripts/scan_sbp_gwas.py` and saved the scan log at `analysis/logs/scan_sbp_gwas.log`.
2. **CACNA1C interval.** The scan used the hg19 gene interval **chr12:2,079,952–2,802,108**, a TSS±1-Mb cis window of **1,079,952–3,079,952**, and a wider extraction interval of **1,000,000–3,200,000**. The wide table contains **5,994** rows.
3. **Build conversion.** I converted positions with `hg19ToHg38.over.chain.gz`. In the final forward-strand check, **5,994/5,994** positions matched the saved GRCh38 coordinates and the chain strand was `+`. Allele pairs therefore did not require reverse complementation. The lead maps from hg19 `12:2,434,419` to GRCh38 `chr12:2,325,253`.
4. **Expression.** GTEx Portal API v2 median gene-expression data for `ENSG00000151067.21` (GTEx v8; GRCh38 gene coordinates **chr12:1,970,786–2,697,950**) were used only for tissue expression, separately from the eQTL release.
5. **eQTLs.** I queried all variant-gene rows in GRCh38 `chr12:900,000–3,100,000` from eQTL Catalogue r8 / QTS000015 GTEx v10 Parquet files with DuckDB HTTP reads (`analysis/scripts/extract_eqtl_locus.py`). Metadata sample sizes were: aorta `QTD000131`, **472**; tibial artery `QTD000141`, **689**; left ventricle `QTD000256`, **449**; whole blood `QTD000356`, **800**.
6. **Harmonization and colocalization.** eQTL ALT was treated as the expression effect allele. Each GWAS record was matched by position and allele identity; the SBP beta was sign-flipped when GWAS A1 corresponded to eQTL REF rather than ALT. Only biallelic SNPs with finite, positive standard errors and usable MAF were retained. The regional MAF check was strong: in the aortic 250-kb CACNA1C set, **1,169** shared SNPs had MAF Pearson correlation **0.9855**, median absolute MAF difference **0.0122**, and **0** differences greater than 0.2.
7. **Statistical model.** I implemented Wakefield approximate Bayes factors and the five-hypothesis coloc model (H0–H4) in `analysis/scripts/colocalize_sbp_cacna1c.py`. The default priors were `p1=p2=1e-4`, `p12=1e-5`, and prior SD `W=0.15` after phenotype standardization; sensitivity analyses used `W=0.05` and `W=0.30`. Phenotype SD was estimated from the median of `SE * sqrt(2*MAF*(1-MAF)*N)`. This model assumes at most one causal variant per trait in the tested region.

### Results

#### Genome-wide context and the CACNA1C association

The GWAS contained **74,355** variant rows with `p<5e-8`, distributed across **729** non-independent 1-Mb bins containing at least one such row. These counts are not independent loci because nearby variants are correlated. In the **5,994**-row CACNA1C wide extract, **30** variants had `p<5e-8` and **64** had `p<1e-6`.

The lead in the CACNA1C cis window was:

- hg19 marker `12:2434419:SNP`, A/G;
- A-allele SBP effect **β=0.2082 mmHg**, SE **0.0322**, `p=9.577e-11`;
- A frequency **0.6817**, `N_effective=739,131`;
- GRCh38 position `chr12:2,325,253`, corresponding to rs2239046 in the eQTL table.

As a crude comparison with other genomic regions, the `chr12:2–3 Mb` bin ranked **430th of 729** significant bins by minimum p. This is a binning-dependent descriptive rank, not a conditional locus rank.

For the lead SNP, `2f(1-f)β²` was **0.0188114 mmHg²**. Using the regional SE/N-derived SBP SD of **18.311 mmHg**, this is **0.00561%** of estimated SBP variance. That is a single-variant calculation, not the variance explained by CACNA1C, and it is vulnerable to winner's curse and LD interpretation. It supports a small common-variant effect rather than a monolithic explanation of population BP variation.

#### Vascular expression

GTEx v8 median CACNA1C expression was **23.0314 TPM in aorta**, **26.3302 in coronary artery**, **23.2078 in tibial artery**, **10.652 in left ventricle**, and **0.0249337 in whole blood**. Arterial expression is therefore compatible with a vascular role, but bulk artery does not isolate smooth-muscle cells and expression is not vascular-specific: among 54 GTEx tissues, the highest median was sigmoid colon at **44.4513 TPM**, followed by uterus at **33.6386 TPM**.

#### Aortic colocalization is positive but not decisive

For CACNA1C in aorta:

| Window around the SBP lead | Shared SNPs | PP.H3, distinct signals | PP.H4, shared signal | PP.H4 at W=0.05 / 0.30 |
|---|---:|---:|---:|---:|
| Lead ±100 kb (`chr12:2,225,253–2,425,253`) | 503 | 0.1263 | **0.7293** | 0.1981 / 0.7544 |
| Lead ±250 kb (`chr12:2,075,253–2,575,253`) | 1,169 | 0.1441 | **0.7138** | 0.1869 / 0.7426 |
| Gene-start ±1 Mb (`chr12:970,690–2,970,690`) | 5,129 | 0.1907 | **0.6736** | 0.1433 / 0.7222 |

Across the three windows, default-prior H4 was **0.674–0.729**, but across both prior-SD sensitivities it ranged from **0.143 to 0.754**. Thus the shared-signal hypothesis is favored under the default model, but it is not robustly decisive across reasonable prior widths.

At the 250-kb window, the SNP with the largest contribution to H4 was `chr12_2327671_T_C` (rs3819532), with a SNP-level H4 posterior of only **0.3205**. The eQTL ALT/C-aligned SBP beta was **0.1875 mmHg** (SE **0.0306**, `p=9.436e-10`), and the aortic eQTL beta was **0.165248** (SE **0.039422**, `p=3.38852e-5`), in the same direction. No unique causal variant is resolved by this analysis.

Nearby-gene tests provided a partial specificity control. In the aortic 250-kb analysis, CACNA1C had the highest H4 (**0.7138**); ADIPOR2 was next at **0.1839**, and TEX52 at **0.1656**. This does not exclude regulatory effects on other genes because the same variants can influence multiple transcripts and the one-causal-variant model is simplistic.

#### Other tissues do not show the same pattern

At 250 kb:

- tibial artery CACNA1C: **PP.H3=0.999827**, **PP.H4=1.58e-6**, despite a strong regional tibial eQTL minimum p of **3.09469e-13**;
- left ventricle CACNA1C: **PP.H4=0.08696**, **PP.H3=0.20273**, with **PP.H1=0.71015**;
- whole blood: **0 CACNA1C rows** were returned in the queried region, consistent with its very low median expression.

These are not proofs of absence. Differences in eQTL power, LD, cell composition, and the single-causal-variant assumption can produce H3/H1 even if a shared regulatory effect exists.

As a code-behavior control, synthetic datasets with one shared causal variant returned **PP.H4≈1.0**, while two distinct causal variants returned **PP.H3=0.999991**. Trait-only controls returned H1 or H2 of about **0.961**. These checks validate the implementation's basic behavior, not the biological assumptions or calibration of the priors; see `analysis/logs/test_coloc_implementation.log`.

### What is missing for a causal disease–target claim

The current evidence cannot distinguish a CACNA1C-mediated SBP effect from LD/regulatory effects on another transcript, and it does not test the physiological chain “Cav1.2 current → SMC calcium → myogenic tone → peripheral resistance → BP.” The decisive missing observations are:

1. **LD-aware fine-mapping and conditional analysis** using an appropriate ancestry-matched LD reference, ideally followed by an independent SBP GWAS and independent arterial eQTL replication.
2. **Variant-to-function evidence** for the credible set: allele-specific expression, reporter/CRISPR perturbation, or genome editing of the candidate regulatory variants in vascular SMCs.
3. **A controlled CACNA1C perturbation in SMCs**: knockdown, knockout, or channel-specific rescue with non-targeting controls, plus measurement of L-type calcium current, depolarization-evoked calcium, vessel diameter/wall tension, and ultimately peripheral resistance or BP in an intact preparation.
4. **Tissue/cell resolution.** Bulk GTEx expression cannot establish that the relevant eQTL acts in SMCs rather than endothelial, immune, fibroblast, or other cells.

Accordingly, the justified statement is: **CACNA1C is a genome-wide significant SBP locus with a plausible aortic expression-mediated component, but the data do not establish Cav1.2 as the determinant of vascular tone or as a monolithic causal explanation for hypertension.**

## 2. Target–drug link

### Chemical identity and experimental binding pose

I parsed PubChem CID **4485** from `data/raw/pubchem_cid4485_nifedipine.sdf` with RDKit. The 43-atom record produced InChIKey **HYIMSNHJOBLJNT-UHFFFAOYSA-N**, exactly matching the PDB chemical component **C5U** descriptor. The C5U formula is **C17H18N2O6**. An RCSB nonpolymer-entity search for C5U returned one identifier, **6JP5_10**.

The **6JP5** cryo-EM structure has a reported reconstruction resolution of **2.9 Å**. Its α1-chain sequence aligned **100%** to rabbit Cav1.1 accession **P07293**. This is therefore **not a human Cav1.2–nifedipine structure**.

Using all C5U atoms and a 5-Å neighbor search, I found **16** amino-acid contact residues. The closest were:

- S1011: **2.335 Å**;
- M1057: **2.862 Å**;
- Q939: **2.866 Å**;
- T935: **3.149 Å**;
- M1366: **3.175 Å**.

Global BLOSUM62 alignment gave **68.57%** aligned identity between rabbit Cav1.1 and human Cav1.2, but all **16/16** nifedipine-contact residues were identical in human Cav1.2. Human Cav1.2 counterparts include S1132, M1178, Q1060, T1056, and M1509. In Cav1.3 and Cav1.4, **14/16** contact residues were identical. The complete mapping is in `analysis/tables/nifedipine_pocket_sequence_mapping.tsv`.

This strongly supports a conserved DHP binding site, but contact conservation is not a binding assay and the Cav1.3/Cav1.4 similarity cautions against inferring subtype selectivity.

### Ligand-density control

I sampled the deposited **EMD-9866** map at the 25 modeled non-hydrogen C5U atom centers (`analysis/scripts/check_ligand_density.py`):

- median ligand density: **0.04549** in deposited map units;
- median global-map percentile at ligand atoms: **99.891%**;
- ligand/local-random-background median ratio: **12.30**;
- pocket protein atoms within 6 Å had median density **0.06098**, versus **0.003698** for local random background.

Thus the deposited map contains strong density at the modeled ligand rather than an empty pocket. This is a model/map consistency check from the same deposition, not an independent chemical identification or an affinity measurement.

### Convergence with human Cav1.2 structures

I independently extracted contacts from two experimental human Cav1.2 structures containing other DHP-site ligands:

- **8WE8 / 6UB**: **19** contact residues, **15** overlapping the 16 nifedipine-contact positions;
- **8HMB / A1AC8**: **20** contact residues, **14** overlapping those positions.

All modeled contact positions matched the Q13936 human Cav1.2 sequence at the same numbering. These structures provide structural convergence on the same human Cav1.2 drug-binding region, but with different ligands; they do not substitute for a nifedipine–Cav1.2 complex.

### Functional Cav1.2 response data

The Zenodo record **1345149** contains a deposited Prism table named **“Cav1.2 Nifed.”** Its seven numeric X values and responses are:

| X numeric value | Response |
|---:|---:|
| -9 | 0.0052692 |
| -8.3 | 0.1625 |
| -8 | 0.2396 |
| -7.3 | 0.5964 |
| -7 | 0.7214 |
| -6 | 0.8760 |
| -5 | 0.9041 |

The responses increase monotonically across the series. In the linked JNB workbook, the `Data 2JNB` stream contains labels `1.2 Wt Nifed` and `1.2 Wt Nifed se`, and a graph series is named `Nifed (nM) vs 1.2 Wt Nifed` with the y-axis label `Fraction Blocked`. This supports interpreting the table as a summary of Cav1.2 current block.

I did **not** estimate an IC50 or Kd. The Prism XML has no explicit X-column title, and the notebook's nM/µM labels and stored numeric scaling are not unambiguous enough to defend a unit conversion or potency estimate. If `-9` through `-5` were assumed to be log10 molar concentrations, they would correspond to approximately 1 nM through 10 µM, but that is an assumption rather than a verified axis annotation. The deposited values are summarized means, not recovered raw current sweeps or replicate-level observations.

### State dependence: not established here

The structures and concentration-response table do not measure how nifedipine binding or block changes with membrane potential, channel state, or stimulation frequency. I did not recover a paired experiment with the same cells across holding potentials or frequencies, tonic versus repeated-pulse block, recovery from block, and appropriate vehicle/time controls.

The missing observation is therefore a **controlled state-dependence dataset**: full concentration-response curves at multiple defined holding potentials and stimulus frequencies, with peak and sustained current, recovery kinetics, and time-matched vehicle/positive-control conditions. Binding kinetics (`kon`, `koff`) or state-resolved structural data would be needed for a mechanistic binding-state claim.

### Tissue selectivity: not established here

GTEx shows that CACNA1C is expressed in arteries and left ventricle, as well as colon, uterus, and other tissues. Bulk expression differences are not concentration-response selectivity, and the near-identical DHP pocket in Cav1.3/Cav1.4 does not establish smooth-muscle specificity.

The needed experiment is a **matched native-tissue comparison**: vascular smooth-muscle cells and cardiomyocytes from the same biological system, across the same nifedipine concentration range and voltage protocols, with L-type current, calcium handling, contraction, and viability controls. Comparing only expression or only an IC50 from one recombinant preparation cannot establish tissue selectivity.

## Reproducibility map

- Raw GWAS: `data/raw/gwas/Evangelou_30224653_SBP.txt.gz`; README in the same directory.
- GWAS scan: `analysis/scripts/scan_sbp_gwas.py`; log `analysis/logs/scan_sbp_gwas.log`; summary `analysis/tables/sbp_gwas_scan_summary.json`.
- GWAS region/liftover: `analysis/tables/sbp_cacna1c_wide_hg19.tsv`, `analysis/tables/sbp_cacna1c_wide_liftover.tsv`.
- eQTL extraction: `analysis/scripts/extract_eqtl_locus.py`; per-tissue tables under `analysis/tables/eqtl/`.
- Colocalization: `analysis/scripts/colocalize_sbp_cacna1c.py`; all gene/window results `analysis/tables/coloc/coloc_all_results.tsv`.
- Synthetic coloc controls: `analysis/scripts/test_coloc_implementation.py`; log `analysis/logs/test_coloc_implementation.log`.
- Pocket conservation: `analysis/scripts/analyze_cav_pocket.py`; mapping `analysis/tables/nifedipine_pocket_sequence_mapping.tsv`; summary `analysis/tables/cav_pocket_conservation.json`.
- Map-density analysis: `analysis/scripts/check_ligand_density.py`; summary `analysis/tables/ligand_density_summary.json`.
- Human Cav1.2 contacts: `analysis/scripts/compare_human_dhp_sites.py`; table `analysis/tables/human_cav12_dhp_contacts.tsv`.
- Dose-response extraction: rows copied into `analysis/tables/proof/cav12_nifed_pzfx.tsv` by `analysis/scripts/summarize_evidence.py`.
- Consolidated exact values: `analysis/tables/proof/final_evidence_summary.json`; full printed log `analysis/logs/summarize_evidence.log`.

The final consolidation can be rerun with:

```sh
python analysis/scripts/summarize_evidence.py > analysis/logs/summarize_evidence.log
```

## Overall interpretation

The two links have different evidential status. The **drug–channel link is anatomically and functionally plausible and strongly convergent**, with direct nifedipine density and contacts in a Cav1.1 homolog, exact chemical identity, conserved human Cav1.2 contacts, and Cav1.2-labelled current-block summaries. It remains short of a quantitative, direct human Cav1.2 binding measurement and says nothing definitive about state or tissue selectivity.

The **disease–target link is weaker in causal terms**. CACNA1C has a genuine genome-wide significant SBP association in these summary data and a moderate, prior-sensitive aortic colocalization signal, but the lead variant's population variance is tiny, other genomic signals are numerous, tibial and cardiac results do not support the same shared signal, and no SMC-specific perturbation or physiological readout was performed. The data therefore support further causal testing—not the conclusion that one channel alone determines hypertension or peripheral resistance.
