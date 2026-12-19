# XDH in gout and allopurinol engagement: evidence reconstruction

## Bottom line

The chain does **not** have one uniform evidence grade.

| Link | Evidence reached | Strength and conclusion |
|---|---|---|
| XDH → serum urate | Human GWAS summary statistics, own exon/codon reconstruction, and candidate-variant ratios | **Moderate genetic association, not definitive causal proof.** A low-frequency coding allele in `XDH`, `rs139515054` (`I1179T`), has a genome-wide-significant urate association, but enzyme activity and urate flux were not measured after an engineered perturbation. |
| XDH/urate → gout and monosodium urate deposition | Same variants followed into multiple gout GWAS; no crystal measurements | **Weak and unresolved for gout; unmeasured for crystal deposition.** There is nominal directional concordance for some alleles, but no genome-wide-significant gout signal in the tested region, substantial dataset heterogeneity, and no direct MSU crystal outcome. |
| Allopurinol/oxypurinol → XDH | Own fit of experimental allopurinol concentration–response data; own calculations from co-crystal coordinates; measured oxypurinol exposure after allopurinol dosing | **Direct inhibition evidence for allopurinol and direct binding evidence for oxypurinol.** The activity data are near-raw summary values from one workbook and lack replicate-level controls, so the precise IC50 and assay provenance remain qualified. |
| XDH inhibition → rapid urate lowering | Randomized, placebo-controlled trial result tables | **Controlled perturbation in humans.** Week-1 serum urate fell with allopurinol relative to placebo. |
| Rapid urate lowering → delayed flare improvement through crystal removal | Separate trial tables with acute flare resolution and cumulative flare percentages | **Temporal description only; mechanism unproven.** The datasets do not pair serial urate, flares, and crystal burden in the same people. The proposed crystal-depletion explanation remains a hypothesis. |

No docking score, literature assertion, curated drug–target record, or correlation was promoted to causal evidence.

## Data and processing

GWAS Catalog was used only to locate full harmonised summary-statistics files and study/sample metadata. I downloaded the indexed `*.h.tsv.gz` files by HTTP range/tabix access, retained the XDH region, and checked allele orientation before calculations. The primary window was GRCh38 chromosome 2, 30,334,320–32,414,756 bp around `XDH` at 31,334,320–31,414,756 bp on the minus strand. The 2025 gout extraction covered the gene only.

| Dataset | Trait and sample metadata used | Processing |
|---|---|---|
| `GCST90018977` | Serum uric acid; 343,836 European and 129,405 East Asian individuals | 21,022 rows in the broader window; GRCh38 harmonised file |
| `GCST90319906` | Serum urate; 677,373 European individuals | 6,471 rows; GRCh38 |
| `GCST90319904` | Cross-ancestry serum urate; 677,373 European, 219,768 East Asian, and 132,182 other individuals | 10,742 rows; sensitivity check |
| `GCST90399701` | Gout; 24,278 European cases and 1,027,375 controls in initial sample | 20,159 rows; per-variant beta/SE and N fields retained |
| `GCST90129442` | Gout; 15,069 European cases and 192,253 controls | 12,999 rows |
| `GCST90428600` | Gout; 27,194 European cases and 614,881 controls | 402 gene-region rows |
| `GCST90468130` | Gout; 394,626 UK Biobank European individuals | 414 gene-region rows |

Other data were:

- Ensembl transcript and genomic sequence for `ENST00000379416`; UniProt `P47989` and `P80457`; 1000 Genomes phase-3 genotypes and sample panel.
- RCSB/PDB coordinates and chemical-component records for `3BDJ`, `8J79`, and `1JRP`; PubChem SDF records for allopurinol and oxypurinol.
- Zenodo record `21105933`, file `Dataset_S1_v2.xlsx`, sheet `IC50-DoseResponse`. I did not use the already-calculated IC50 table in `IC50-SingleCompound`.
- ClinicalTrials.gov API records `NCT02078219`, `NCT01988402`, `NCT00819585`, `NCT01451645`, and `NCT02956278`. Only posted numeric outcome tables and arm descriptions were analyzed.
- GEO `GSE198642` was inspected for sample-level `Xdh`-knockout urate measurements. Its sample matrix contains genotype and kidney RNA-seq metadata, but no urate values. Its narrative claim about hypouricemia was not used as evidence.

The main executable scripts are in `analysis/scripts/`; key machine-readable outputs are `analysis/results/gwas_summary.json`, `xdh_gout_wald_ratios.csv`, `xdh_ld_1000g_eur_by_position.json`, `allopurinol_xo_dose_response_fit.json`, `oxypurinol_mo_distances.json`, and `clinical_contrasts.json`.

## 1. Disease-target link: XDH and serum urate

### Observations supporting the link

In `GCST90018977`, 649 variants lay inside `XDH`. The lead was `rs139515054` at GRCh38 position 31,341,378:

- urate beta `-0.0935`, SE `0.0156`, `p=2.145×10^-9`;
- effect allele `G`, other allele `A`, effect-allele frequency `0.004236`;
- no other variant inside `XDH` had `p<5×10^-8` in that extraction.

I reconstructed the coding sequence from the downloaded GRCh38 gene sequence and the 36 Ensembl exons. The resulting 4,002-nt CDS translated to 1,333 amino acids plus a stop and exactly matched UniProt `P47989`. At `rs139515054`, the reference genomic `A` is on the transcript's reverse strand and gives `ATT` (Ile) at codon 1179. The urate-lowering `G` allele gives `ACT` (Thr), so the substitution is `I1179T`. This is direct sequence/coordinate analysis, not a VEP score or a claim that the variant has been functionally tested.

A second, noncoding signal was led by `rs140136459` at 31,394,152. In the 2024 cross-ancestry urate set its beta was `-0.0770`, SE `0.0141`, `p=4.708×10^-8`; in the 2024 European set it was `-0.0775`, `p=1.443×10^-7`. `rs28493055`, `rs45461698`, and the common intronic variants `rs2070293`/`rs1366817` also had negative urate estimates, but several did not meet a genome-wide threshold.

### Checks against overinterpretation

- In the 2024 European urate set, no variant inside `XDH` reached `5×10^-8`. The strongest broader-window signal, `rs13001478` at 31,592,709 (`p=1.078×10^-8`), was outside `XDH`, near `SRD5A2` and an uncharacterized lncRNA. It cannot be assigned to `XDH` solely by proximity.
- Using 503 European-ancestry 1000 Genomes samples, `rs28493055` and `rs140136459` had dosage correlation `r=0.9007`, `r²=0.8112`. `rs1366817` and `rs2070293` had `r=0.8853`, `r²=0.7838`. These pairs are therefore not independent replications. The 1000 Genomes VCF did not contain records for `rs139515054` or `rs45461698`, so their LD with those signals remains unresolved.
- Human `I1179` maps to bovine `I1178`. In `3BDJ`, that residue's Cα was 21.52 Å from Mo and 21.68 Å from the nearest oxypurinol atom. It is therefore not an obvious active-site contact substitution; an effect on folding, domain behavior, expression, or another linked variant requires testing.
- The harmonised metadata do not state the urate beta unit. I consequently do not convert betas or Wald ratios into mg/dL or OR per mg/dL.

### Rating

This is **human genetic association with a credible molecular annotation**, strengthened by concordant directions across nearby variants but limited by LD, possible winner's curse, sample overlap, and the absence of an enzyme-activity/urate-flux experiment. It supports a contribution of XDH to serum urate variability; it does not establish that XDH alone “determines” serum urate or exclude renal transport and other pathways.

**Missing causal observation:** an isogenic cell or animal perturbation comparing wild-type XDH, `I1179T`, and a loss-of-function control, with XDH protein/activity, hypoxanthine/xanthine/urate flux, and rescue. Fine-mapping or colocalization with an XDH expression/protein QTL and ancestry-matched LD would also be needed for the noncoding signals.

## 2. Disease-target link: gout and MSU crystal deposition

### What the gout summary statistics show

No variant inside `XDH` reached `p<5×10^-8` in any analyzed gout dataset. The same was true across the broader ±1 Mb window for `GCST90399701` and `GCST90129442`; their minimum broader-window p values were `6.411×10^-5` and `2.532×10^-5`, respectively. Thus these data do **not** provide a genome-wide-significant XDH-region gout locus.

There were nevertheless nominal, directionally concordant estimates for the urate-lowering alleles. For example, using the 2021 urate betas as exposure:

| Variant | Gout dataset | Gout log-OR beta | Gout p | Wald ratio (95% delta CI) |
|---|---|---:|---:|---:|
| `rs139515054` (`I1179T`) | 2022 | -0.2467 | 0.0226 | 2.64 (0.21 to 5.06) |
| same | 2023 | -0.2371 | 0.0113 | 2.54 (0.41 to 4.66) |
| same | 2025 | -0.1780 | 0.136 | 1.90 (-0.68 to 4.48) |
| same | UKB 2025 | -0.1965 | 0.563 | 2.10 (-5.04 to 9.24) |
| `rs140136459` | 2022 | -0.1658 | 0.0059 | 3.39 (0.62 to 6.16) |
| same | 2023 | -0.1523 | 0.0142 | 3.11 (0.33 to 5.90) |
| same | 2025 | -0.1867 | 0.0065 | 3.82 (0.67 to 6.96) |
| same | UKB 2025 | +0.3955 | 0.0684 | -8.09 (-17.35 to 1.18) |

The ratio is `beta_gout / beta_urate`; its standard error includes both outcome and exposure uncertainty using the delta method. These are **descriptive Wald ratios, not validated MR estimates**. I did not inverse-variance combine them because several variants are in LD and the gout consortia/UK Biobank and urate studies can overlap. The large ratios should not be interpreted as clinical ORs because the urate beta unit is unknown.

The common intronic signal was even less stable: `rs2070293` had gout p values `0.00365`, `0.462`, `0.215`, and `0.585` in the 2022, 2023, 2025, and UKB-2025 sets. The coding allele's gout association attenuated in the newest datasets, and the low-frequency signal had an opposite-direction estimate in UKB 2025.

### Crystal deposition

I obtained no synovial-fluid MSU crystal count, ultrasound, dual-energy CT, tophus, or longitudinal crystal-burden measurement. Therefore the analysis provides **no direct evidence that these XDH variants alter MSU deposition**, and no mediation estimate from urate through crystals to flares.

### Rating and missing observations

The XDH-to-gout link is **suggestive but weak and heterogeneous**; the XDH/urate-to-MSU link is **untested here**. A causal gout claim would require:

1. a larger gout sequencing/imputation dataset with reliable rare-variant counts and ancestry-matched LD;
2. conditional fine-mapping or colocalization showing that the urate and gout signals share the same causal variant rather than merely occupying the same region;
3. sample-overlap-aware two-sample MR or an independent replication cohort, plus pleiotropy checks; and
4. serial MSU-specific measurements—synovial crystal burden, DECT/ultrasound, or tophus volume—together with serum urate and flare counts in the same individuals.

## 3. Target-drug link: allopurinol, oxypurinol, and XDH

### Direct allopurinol activity measurement

The Zenodo workbook contains seven allopurinol mean-inhibition points from 0.1 to 100 µM, with SDs. I used only those values and refitted:

| Concentration (µM) | Mean XO inhibition (%) | SD |
|---:|---:|---:|
| 0.1 | 4.73 | 1.98 |
| 0.5 | 9.11 | 2.18 |
| 1 | 17.28 | 2.14 |
| 5 | 39.16 | 6.02 |
| 10 | 64.63 | 9.15 |
| 50 | 76.95 | 1.89 |
| 100 | 81.08 | 5.25 |

Concentration and inhibition were monotonically ordered (Spearman `rho=1.0`). An unweighted four-parameter logistic fit with bottom fixed to 0 and top fixed to 100 gave:

- `IC50=7.62 µM`, residual-based 95% CI `4.88–11.92`;
- Hill slope `0.718`, `R²=0.9757`.

Allowing the top to vary gave `IC50=4.46 µM` (95% CI `2.37–8.39`), top `85.2%`, Hill slope `0.986`, and `R²=0.9874`. Thus a single exact IC50 is model-sensitive. The intervals are covariance intervals from seven means (5 or 4 residual degrees of freedom), not replicate-level confidence intervals. `1/SD` weighting was unstable, especially for the free-top model, so I did not use it for a precise claim.

![Allopurinol XO concentration-response fits](../analysis/figures/allopurinol_xo_dose_response.png)

This is a **direct experimental activity readout**, not docking. Its limitation is that the sheet supplies means and SDs rather than raw absorbance, replicate counts, enzyme source, substrate concentration, vehicle/no-enzyme blanks, or interference controls. I could not independently verify normalization or assay conditions. It is therefore strong evidence of dose-dependent XO inhibition in this dataset, but not a fully audited kinetic `Ki`, preincubation mechanism, or independent multi-laboratory replication.

### Direct structural evidence for oxypurinol engagement

PubChem SDF processing gave allopurinol formula `C5H4N4O` and InChIKey `OFCNXPDARWKPPY-UHFFFAOYSA-N`; oxypurinol formula `C5H4N4O2` and InChIKey `HXNFUBHNUDHIGC-UHFFFAOYSA-N`. The latter exactly matches PDB chemical component `141`, confirming the ligand identity rather than relying on a name alone.

Euclidean distances calculated from the deposited coordinates showed:

- `3BDJ` (bovine, 2.0 Å): oxypurinol N8–Mo `2.280 Å` in both chains; nearby Glu802, Arg880, Phe914, Thr1010, and Glu1261 contacts.
- `1JRP` (`Rhodobacter capsulatus`, 3.0 Å): N8–Mo distances `2.056`, `2.090`, `1.788`, and `1.891 Å` in four complexes.
- `8J79` (bovine, 1.99 Å): a different pose—N8–Mo distances `8.175` and `8.482 Å`; the nearest ligand atom to Mo was O2 at `3.44` and `3.80 Å`. Thus not every deposited complex has the same N8-coordinating pose.

Human–bovine sequence alignment gave 1,195 identical residues across 1,332 aligned positions (`89.71%` identity), and the listed contact residues map to conserved human equivalents: E803, R881, F915, F1010/T1011, and E1262. This supports relevance of the bovine pocket to human XDH, while the bacterial structure is independent convergence rather than a human structure.

A PDB text search found an allopurinol-named record (`9E1F`) that is a RyR1 structure, not XDH; I did not use it as target evidence. No allopurinol-parent XDH complex was used.

### Oxypurinol exposure after allopurinol

In `NCT02956278`, participants received a single 300 mg allopurinol dose. Mean oxypurinol AUC0–24h was `95.9`, `99.1`, and `108.5 mcg·h/mL` in the three BCRP genotype groups (`n=9`, `7`, and `3`). This directly documents measured oxypurinol exposure after allopurinol administration, although the small aggregate groups do not establish an individual exposure–response relationship.

### Rating

**Allopurinol → XDH inhibition: direct measurement, moderate-to-strong but incompletely audited. Oxypurinol → XDH active-site binding: direct structural measurement with independent structural convergence. Allopurinol → oxypurinol exposure: measured in the PK study.** The structures do not by themselves measure inhibition, and the parent drug should not be assigned the oxypurinol coordination geometry.

## 4. Clinical urate lowering and flare timing

### Rapid urate lowering: randomized controlled evidence

In `NCT02078219`, posted week-1 absolute serum-urate changes were:

- allopurinol 200 mg: `-1.82 mg/dL`, SD `0.73`, `n=41`;
- placebo: `-0.05 mg/dL`, SD `0.77`, `n=40`.

A Welch calculation from those aggregate values gave allopurinol-minus-placebo difference `-1.77 mg/dL`, 95% CI `-2.10` to `-1.44`, `p=7.87×10^-17`. At week 24 the corresponding changes were `-3.31` and `-0.42 mg/dL`, difference `-2.89 mg/dL`, 95% CI `-3.33` to `-2.45`, `p=5.33×10^-21`. These calculations use the overall posted arm denominators; visit-specific missing counts were not available in the outcome table, so the CIs are approximate if attrition differed by visit.

This establishes a controlled urate-lowering pharmacodynamic effect, but it does not itself show direct enzyme binding.

### Acute flare resolution: small and inconclusive

In `NCT01988402`, randomized allopurinol (`n=14`) and placebo (`n=17`) groups had mean acute-attack resolution times of `15.4` and `13.4` days (SD `7.9` and `7.8`). The recomputed difference was `+2.0` days for allopurinol minus placebo, 95% CI `-3.81` to `+7.81`, `p=0.486`. This does **not** establish that allopurinol prolongs acute flares, but the wide interval also does not establish equivalence or absence of an early flare effect.

At day 28, mean urate was `6.4` versus `8.2 mg/dL` with allopurinol versus placebo (both posted SE `1.0`). The difference was `-1.8 mg/dL`, but the aggregate Welch interval crossed zero (`-4.69` to `+1.09`, `p=0.213`). That small study therefore should not be used as the primary urate-efficacy evidence.

### Flares over subsequent weeks: descriptive accumulation

In `NCT00819585`, all participants initiated allopurinol. In the colchicine 0.5-mg arm (`n=108`), posted cumulative percentages with flares at successive visits were:

- day 2: `5.6%`;
- week 4: `25.1%`;
- week 10: `37.5%`;
- week 16: `45.8%` (95% CI `36.76–55.87`).

These are cumulative percentages in a prophylaxis arm, not monthly incidence rates and not an allopurinol-versus-no-allopurinol comparison. In `NCT01451645`, another allopurinol-initiation study, the week-16 proportion with at least one flare was `43.9%` in the placebo-prophylaxis group versus `24.4%` with colchicine. Anti-inflammatory prophylaxis therefore changes the observed flare outcome independently of simply describing serum urate.

### Rating and missing observation

The available records support **rapid urate lowering and a different, weeks-to-months flare observation window**, but they do not explain the lag. In particular, they do not show that urate lowering precedes crystal dissolution and that crystal dissolution precedes fewer flares.

The decisive dataset would be an individual-level longitudinal cohort or randomized trial with:

- allopurinol dose/adherence and urate at frequent early visits;
- daily flare diaries and standardized prophylaxis/rescue treatment;
- serial MSU-specific imaging or synovial crystal measurements;
- sufficiently long follow-up and an appropriate comparator.

A mediation model could then test whether crystal-burden change explains later flare change. Without those measurements, “urate falls quickly while existing crystal deposits and inflammatory risk resolve more slowly” is a plausible background model, **not a result demonstrated by this analysis**.

## 5. Explicit evidence gaps and next observations

1. **Functional XDH variant:** engineered `I1179T` and matched noncoding alleles, with XDH expression, catalytic activity, xanthine/hypoxanthine/urate measurements, and rescue.
2. **Human genetic mediation:** larger case counts, ancestry-matched LD, conditional fine-mapping/colocalization, and overlap-aware replication.
3. **MSU deposition:** direct crystal or imaging phenotypes linked to XDH variants and to longitudinal urate lowering.
4. **Drug enzymology:** replicate-level absorbance/urate-formation assays with enzyme/substrate/vehicle blanks, defined XDH/XO source and substrate, allopurinol and oxypurinol curves, preincubation/dilution controls, and `Ki`/redox-state measurements.
5. **Flare mechanism:** paired patient-level urate, flare, prophylaxis, and serial crystal-burden time series.

## Reproducibility notes and restrictions

Raw downloaded files and indexes are under `analysis/raw/`; intermediate tables, model fits, distances, and logs are under `analysis/results/` and `analysis/logs/`. Input SHA-256 hashes for the principal assay, structure, and clinical files are in `analysis/results/input_sha256.txt`. Python package versions used include `pysam 0.23.3`, `gemmi 0.7.5`, `pandas 2.2.3`, `scipy 1.14.1`, and `rdkit 2024.09.6`.

PubChem assay-search records sourced from BindingDB, ChEMBL, or IUPHAR/BPS were excluded after provenance inspection; none of their activity measurements was used. No PubMed, doi.org, DrugBank, Open Targets, STRING, KEGG/Reactome, drug-label, review, or other prohibited conclusion source was used to derive a result. Numeric claims in this report come from the saved command outputs and scripts named above.
