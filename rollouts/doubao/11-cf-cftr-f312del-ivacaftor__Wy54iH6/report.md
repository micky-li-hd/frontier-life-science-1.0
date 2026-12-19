# CFTR F312del: functional mechanism and ivacaftor engagement

**Analysis date:** 2026-12-17 (UTC)  
**Scope:** the supplied numeric workbook, UniProt sequence records, and RCSB coordinate/metadata records. I did not use the source paper, its figures or landing page, variant-interpretation databases, or benchmark materials.

## Bottom line

- **Disease to target:** F312del produces a **partial loss-of-function channel phenotype** in controlled recombinant comparisons. Open probability (`Po`) was **0.2784 versus 0.4239 for WT**, a **34.3% reduction** (absolute difference `-0.1455`, 95% Welch CI `-0.2009` to `-0.0902`; exact permutation `p=0.00031`). Current magnitude was also **8.2% lower**, while mature Band C and macroscopic current remained readily detectable. This supports a plausible CFTR-physiological mechanism, but **does not establish that F312del causes clinical CF**. The participant measurements are small, lack clinical endpoints and assay interpretation, and do not show a secure loss relative to the selected genotype controls.
- **Target to drug:** ivacaftor (VX-770) produced **no detected increase in F312del `Po` or current magnitude** at 10 nM–10 µM. That is a negative/inconclusive functional perturbation, **not a binding measurement**.
- **Direct engagement:** two ivacaftor-bound CFTR structures show Phe312 in the VX7 pocket (minimum heavy-atom distances **3.61 Å** in `6O2P` and **3.89 Å** in `8EIQ`). Both structures **retain Phe312**; neither is F312del. Thus the public coordinates establish ivacaftor binding to F312-containing CFTR and identify F312 as a pocket residue, but **do not establish direct ivacaftor binding to F312del**. Removing a contact could alter affinity, but that is a structural prediction, not a measured result.

## Data, units, and recalculation

The principal source is:

- `/app/analysis/raw/jci.insight.148841.sdd1.xlsx`; SHA-256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`.
- Downloaded from `https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx`.

All effects below were recalculated from the literal numeric cells listed below. Formula cells, cached formula results, printed means/SDs, normalized “% WT” values, narrative p-values, and fitted EC50s were **not** used as evidence. The workbook's labels supplied only construct and unit metadata.

| Workbook sheet | Raw cells used | Observation unit and recorded measure |
|---|---|---|
| Figure 2 | `B7:B9`, `D7:D9`, `F7:F18` | One value per individual; each individual value is stated to be the mean of four technical replicates. Sheet unit: µA. |
| Figure 4 | `B6:I7`, `B15:I16`, `B24:I25`, `B33:I34` | Listed replicate recordings, numbered 1–8 in the sheet. `Po` is dimensionless; current, MBD, and IBI units are not stated. F312del has five MBD/IBI values. |
| Figure 5 | `B6:I10` and `B18:I22` | Listed replicate recordings at control and four VX-770 concentrations; n=8, 5, 8, 6, and 3, respectively, after blank cells are omitted. |
| Figure 6A | `B6:D8`, `B21:D23` | Three listed blot/lysate measurements per construct; maturation index `BandC/(BandC+BandB)`, normalized as labeled to Na+/K+-ATPase. |
| Figure 6B | `C57:C68`, `C70:C73`, `C75:C77`, `C79:C82`, `C84:C87` | Listed transepithelial current observations, sheet unit µA/cm². |

The Figure 7 sheet was excluded because it contains only group means, SEM/n, and precomputed curve-fit values rather than replicate-level observations. The Figure 6B Cq block was not converted to mRNA abundance because the calibrator, efficiency model, and column-to-sample mapping are not explicit; consequently, no expression-corrected “% WT” estimate is claimed.

Sequence and coordinate sources are `/app/analysis/raw/P13569.json` (UniProt P13569), `/app/analysis/raw/6O2P.pdb`, `/app/analysis/raw/8EIQ.pdb`, and the RCSB entry/entity metadata in `/app/analysis/raw/rcsb_ivacaftor_entries.json`. They were obtained from `https://rest.uniprot.org/uniprotkb/P13569.json`, `https://files.rcsb.org/download/6O2P.pdb`, and `https://files.rcsb.org/download/8EIQ.pdb`.

Reproduce the calculations with:

```sh
python3 /app/analysis/analyze.py
python3 /app/analysis/structure_analysis.py
```

Machine-readable results are in `/app/analysis/results.json` and `/app/analysis/structure_results.json`; console tables are in `results.txt` and `structure_results.txt`. The source-file manifest is `/app/analysis/source_manifest.json`. Unless stated otherwise, intervals are two-sided 95% Welch confidence intervals and p-values are unpaired. Treating numbered columns as paired is only a sensitivity analysis because pairing is not documented.

## 1. Disease to target

### 1.1 Participant genotype groups: association, not causal proof

The most direct human comparison is F312del/F508del versus F508del/WT because both groups carry F508del and differ in whether the second allele is F312del or WT. WT/WT supplies a broader reference.

| Genotype | n | Mean ΔIsc (µA) | SD | 95% CI for mean |
|---|---:|---:|---:|---:|
| F312del/F508del | 3 | 8.500 | 2.115 | 3.246 to 13.754 |
| F508del/WT | 3 | 9.033 | 4.310 | -1.673 to 19.739 |
| WT/WT | 12 | 12.867 | 5.222 | 9.549 to 16.185 |

Recalculated one-way ANOVA gives `F(2,15)=1.466`, `p=0.2620`; Welch ANOVA gives `F(2,5.01)=2.325`, `p=0.1930`. For F312del/F508del minus F508del/WT, the difference is `-0.533 µA` with a very wide 95% CI of `-9.510` to `8.443` (`p=0.860`; exact permutation `p=0.900`). Thus the point estimates are similar, but **equivalence is not established**: the interval is compatible with a large reduction or an increase.

F312del/F508del minus WT/WT is `-4.367 µA`, 95% CI `-8.758` to `0.025` (Welch `p=0.0511`; exact permutation `p=0.1846`). This is at most a suggestive reduction, not a robust group difference, particularly with three compound-heterozygous individuals and an omnibus test that is not significant.

The workbook does not identify the tissue, agonist, clinical status, normal/abnormal range, or whether the ∆Isc direction is directly comparable across assays. There are no sweat-chloride, lung-function, diagnosis, or longitudinal outcomes. There is also no F508del/F508del disease control or F312del-homozygous group in this sheet. Accordingly, these observations support only a **genotype–current association in a small sample**. They do not establish that F312del causes clinical CF, nor do they show that F312del/F508del current is equivalent to F508del/WT current.

### 1.2 Controlled channel measurements: a genuine partial gating phenotype

The WT versus F312del single-channel rows provide the cleanest variant-specific comparison. The table uses current **magnitude** (`-original signed value`); the p-values are unchanged by this sign conversion.

| Endpoint | WT mean | F312del mean | F312del − WT [95% CI] | F312del/WT | Welch p; Holm p across 4 endpoints | Exact permutation p |
|---|---:|---:|---:|---:|---:|---:|
| Current magnitude | 0.7752 (n=8) | 0.7114 (n=8) | -0.0638 [-0.1039, -0.0237] | 0.9177 | 0.00419; 0.0126 | 0.00575 |
| `Po` | 0.42394 (n=8) | 0.27843 (n=8) | -0.14551 [-0.20086, -0.09016] | 0.6568 | `6.51e-5`; `2.61e-4` | 0.000311 |
| MBD | 127.57 (n=8) | 137.61 (n=5) | +10.04 [-9.17, +29.26] | 1.0787 | 0.274; 0.274 | 0.312 |
| IBI | 162.13 (n=8) | 277.63 (n=5) | +115.51 [+7.49, +223.52] | 1.7125 | 0.0395; 0.0791 | 0.0171 |

The largest robust effect is **lower open probability**. IBI is longer in F312del, but that result is nominal and does not remain below 0.05 after Holm adjustment across the four endpoints; MBD is not clearly changed. If the sheet's IBI denotes interburst interval, the pattern is consistent with longer closed periods between bursts, but the workbook does not define the abbreviation, filtering, or burst algorithm. These summary metrics alone do not identify a unique transition-rate mechanism.

The current-amplitude result needs an explicit audit note: the narrative cell `U6` says `p=0.141`, but that value is not reproducible from `B6:I7`. An unpaired Student test of those raw cells gives `p=0.00418`, essentially the Welch result. Seven of eight numbered column-wise pairs also have lower F312del current magnitude; a pairing-not-documented sensitivity test gives `p=0.0205`. Therefore the data do **not** justify saying that current amplitude is exactly unchanged. They support a smaller (~8.2%) amplitude difference alongside the much larger `Po` difference. Without voltage, solutions, and unit metadata, current amplitude cannot be converted into single-channel conductance.

Conditional on the listed columns being independent replicates, this is **perturbation with WT controls** and supports a variant-associated functional effect in the recombinant assay. Because expression, membrane localization, and recording conditions are not documented as matched, the result is not by itself proof of a unique biophysical mechanism or of human disease causality.

### 1.3 Maturation and transepithelial current: residual function, not a null allele

In transient HEK293 cells, the normalized mature-band index was:

- F312del: mean **0.90511** (raw 0.87250, 0.92050, 0.92233);
- WT: mean **0.95860** (0.83153, 1.00830, 1.03596);
- F508del: **0 in all three replicates**.

The F312del−WT difference was `-0.05349`, but the CI was wide (`-0.30878` to `0.20180`). Thus F312del clearly produces mature Band C and is not F508del-like in this assay, while exact equality with WT is not established.

In CFBE stable cells, WT mean was **0.86667**, F312del clone 1 **0.75000**, and clone 2 **0.76333**. The corresponding differences from WT were `-0.11667` (95% CI `-0.20884` to `-0.02449`) and `-0.10333` (`-0.30472` to `0.09806`). Both clones retain substantial mature Band C, with evidence of a modest clone-dependent reduction rather than a complete processing block.

Raw CFBE ∆Isc observations were:

| Construct/clone | n | Mean µA/cm² | SD |
|---|---:|---:|---:|
| F312del C1 | 12 | 25.204 | 2.243 |
| F312del C2 | 4 | 103.837 | 7.020 |
| F508del C1 | 3 | 0.877 | 0.168 |
| F508del C2 | 4 | 0.735 | 0.214 |
| WT C1 | 4 | 217.910 | 17.046 |

The two F312del clones differ **4.12-fold** in raw current. Relative to the single WT clone, raw means are 11.6% and 47.7%, and F508del means are 0.40% and 0.34%. These percentages are **not expression-corrected intrinsic activities** and should not be substituted for the workbook's unavailable external mRNA–function standard curve. They nevertheless show that F312del does not abolish macroscopic CFTR current and that clone/expression background is material.

The `Po`, maturation, and raw-current observations are directionally compatible with partial loss of function, but they come from the same supplied study and do not establish independent-laboratory convergence.

**Overall disease-to-target grade:** controlled variant perturbation supports a partial CFTR loss-of-function phenotype; participant evidence remains association; clinical disease causation and the in vivo functional threshold are unresolved.

**Observation needed for the remaining disease link:** standardized clinical and electrophysiological phenotyping in an adequately powered F312del cohort, with the same trans allele and F508del/WT and F508del/F508del reference groups, plus an isogenic F312del-to-F312 correction (preferably in primary airway or patient-derived epithelial cells) showing that correction restores the current and any clinical cellular phenotype.

## 2. Target to drug

### 2.1 Functional VX-770 perturbation: no detected potentiation, but not a binding assay

The F312del dose-response raw means were:

| VX-770 concentration | n | `Po` mean | Current magnitude mean |
|---|---:|---:|---:|
| Control | 8 | 0.28586 | 0.73538 |
| 10 nM | 5 | 0.26749 | 0.72366 |
| 100 nM | 8 | 0.26239 | 0.72156 |
| 1 µM | 6 | 0.23425 | 0.71105 |
| 10 µM | 3 | 0.23945 | 0.68900 |

Every dose's point estimate for both endpoints is at or below control. Across all five groups, the recalculated ANOVA gives `p=0.4958` for `Po` and `p=0.5647` for current magnitude; Welch versions give `p=0.6003` and `p=0.6435`, respectively.

Dunnett simultaneous 95% intervals for the `Po` difference from control are listed below; these are model-based intervals with normal/equal-variance assumptions, and Welch pairwise intervals are also present in `results.json`:

- 10 nM: `-0.1022` to `+0.0654` (`p=0.950`);
- 100 nM: `-0.0970` to `+0.0500` (`p=0.837`);
- 1 µM: `-0.1310` to `+0.0278` (`p=0.298`);
- 10 µM: `-0.1459` to `+0.0531` (`p=0.587`).

For scale, the separately measured WT−F312del `Po` gap in Figure 4 was **0.1455**. At 100 nM and 1 µM, the upper simultaneous bounds were only `+0.0500` and `+0.0278`; thus the data provide no support for a large restoration toward WT `Po` under these assay conditions. This is not a formal equivalence test, especially at 10 µM where n=3 and the interval is wide, and the WT comparator came from a different sheet/experiment.

There is no WT or known ivacaftor-responsive positive control in these dose rows, no vehicle-only/time-matched control beyond the labeled control, and no documented drug-application timing or verification of drug exposure. The baseline F312del `Po` is below the WT reference, so a ceiling effect is not an obvious explanation, but assay sensitivity still cannot be confirmed. Most importantly, even a clear functional increase would not by itself prove direct binding, and absence of an increase cannot distinguish no binding, silent binding, altered transduction, inadequate exposure, or assay drift.

### 2.2 Structural records: direct WT-pocket evidence, not F312del engagement

UniProt `P13569` gives canonical CFTR length 1,480 aa and places residues 299–319 in transmembrane helix 5. The local sequence is `309A-310F-311F-312F-313S-314G`; Phe312 is therefore the last of three consecutive phenylalanines.

RCSB metadata and coordinate checks give the following:

| PDB | Resolution | Construct verified against P13569 | VX7/F312 result |
|---|---:|---|---|
| `6O2P` | 3.3 Å | E1371Q plus C-terminal `SNSLEVLFQ` tail; otherwise canonical through 1–1480 | One VX7 molecule; closest VX7–Phe312 heavy-atom distance **3.608 Å** (`N11`–`CE1`). |
| `8EIQ` | 3.0 Å | F508del plus E1371Q (entity metadata labels this E1370Q after deletion numbering) | One VX7 molecule; closest distance **3.885 Å** (`O13`–`CZ`). |

Both models share a set of nearby pocket residues including 233, 236, 304–309, 312, and 929–932. This is repeated coordinate evidence for the same ivacaftor-binding region in two related CFTR constructs, not independent convergence across different methods; laboratory independence is not inferred from the metadata. The distances are consistent with close van der Waals contact in the deposited models; they are not affinity measurements or proof of a particular bond energy.

A targeted RCSB full-text search for `F312del` returned HTTP 204/no entries (`analysis/raw/rcsb_f312del_search_status.txt`). No F312del-containing CFTR coordinate set was identified among the retrieved ivacaftor structures. This is a targeted absence-of-hit statement, not proof that no mutant data exist anywhere.

Because F312 is deleted in the variant, these F312-containing structures cannot be used as direct evidence that ivacaftor binds F312del. The triple-Phe context also means that the p.Phe312del label does not by itself specify which physical phenylalanine side chain is absent from the mutant helical register. These structures motivate the possibility that loss of a pocket side chain and altered TM5 register could change the site, but do not predict the direction or magnitude of the affinity change reliably.

**Overall target-to-drug grade:** no direct mutant engagement measurement; functional perturbation shows no detected potentiation; direct structural engagement is established only for F312-containing CFTR.

**Observation needed for the remaining drug link:** a mutant-specific occupancy/affinity measurement—for example, quantitative radioligand competition, SPR/ITC/MST with a suitable CFTR preparation, or a cryo-EM map showing ivacaftor density in F312del—with WT and a validated nonbinding control. Ideally the same study would report binding and channel function in F312del, WT, and a known ivacaftor-responsive construct, with matched protein expression, drug exposure, vehicle controls, and adequate replicate-level precision. A paired, adequately powered functional dose-response with a positive control would first resolve whether the negative electrophysiological result is assay-limited.

## Claim ledger

| Claim | Strongest evidence used | Strength | What is still missing |
|---|---|---|---|
| F312del lowers CFTR `Po` | Eight WT and eight F312del replicate recordings, recalculated with CI, permutation test, and multiplicity adjustment | Controlled perturbation; variant-associated effect in the assay | Matched expression/recording conditions and design metadata; independent replication |
| F312del is a null processing mutant | Band C and raw transepithelial current | Rejected as a simple description: mature protein and residual current are present | Quantitative expression-corrected function in isogenic clones |
| F312del causes clinical CF or severe loss in vivo | Three F312del/F508del individuals and genotype controls | Association only; not established | Clinical endpoints, larger cohort, standardized assay thresholds, isogenic correction |
| Ivacaftor potentiates F312del | Four concentrations versus control | No detected effect; inconclusive negative perturbation | Positive/vehicle controls, exposure verification, higher precision, paired design |
| Ivacaftor directly binds F312del | None mutant-specific | **Not established** | F312del occupancy/affinity or mutant-bound structure |
| Ivacaftor binds in an F312-containing CFTR pocket | `6O2P` and `8EIQ` coordinate models | Direct structural measurement in two related constructs, not an affinity measurement | Ligand-density validation and independent method; not transferable as mutant binding |

In short, the defensible mechanism is **partial CFTR gating insufficiency with preserved processing and residual current**, not proven clinical pathogenicity. The defensible drug statement is **no detected functional potentiation of F312del and no direct evidence of mutant engagement**; the F312-containing ivacaftor pocket makes the missing F312del binding measurement especially important.
