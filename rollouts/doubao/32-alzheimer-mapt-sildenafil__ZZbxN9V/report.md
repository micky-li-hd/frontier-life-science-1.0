# MAPT/tau in Alzheimer's disease and sildenafil engagement

**Date:** 2026-12-18  
**Scope:** independent reanalysis of public transcriptomic, proteomic/phosphoproteomic, structural, and archive metadata. No literature-derived target or drug-mechanism label was used as evidence.

## Bottom line

The full proposed chain is **not established**.

- **AD–MAPT/tau:** the evidence supports a **mixed, non-AD-specific association**, not a causal or AD-unique tissue-state claim. Total `MAPT` RNA and total tau protein were not robustly increased in AD after age and neuronal-composition adjustment; one large cohort showed a strong neuronal-loss-associated decrease before adjustment. Site-specific tau phosphopeptide signals were present, but they were directionally heterogeneous and did not survive neuronal-score adjustment as a targeted family. No Braak-stage or MMSE association was detected for `MAPT` RNA. Tau structures establish tau filaments in AD, but structurally related tau pathology also occurs in other tauopathies.
- **Sildenafil–MAPT/tau:** **direct engagement is unsupported and remains inconclusive**. I found no tau–sildenafil co-structure or other direct binding measurement in the audited data. The RCSB search recovered sildenafil complexes with expected phosphodiesterase targets, showing that the drug-entity query works, but none contained human tau. This absence is not proof of no binding. No analyzed perturbation established indirect tau-pathway modulation either.
- **Required decisive observation:** direct, quantitative binding to defined human tau species, followed by cellular target engagement and a MAPT-dependent functional rescue experiment. Docking, a downstream phospho-tau change, or a transcriptional signature would not substitute.

## Evidence summary

| Link | Strongest evidence reached | Assessment |
|---|---|---|
| AD → MAPT/tau | Disease associations for individual phosphopeptides; AD tau structures; null total-RNA/protein and clinical-stage analyses | Association only, heterogeneous and not AD-specific; no causal perturbation or longitudinal pathological measurement |
| Sildenafil → MAPT/tau | Six sildenafil-containing PDB entries, none with MAPT; no tau–sildenafil complex; archive searches found no relevant AD/tau study | No direct measurement; direct engagement unproven; indirect modulation also unproven here |
| Full chain | Neither link reaches causal/direct-measurement level | Not established |

## Data and processing

### Transcriptomic cohorts

1. **GSE33000 / E-GEOD-33000:** 624 prefrontal-cortex arrays: 310 AD, 157 Huntington's disease (HD), and 157 non-demented controls. Processed reporter values were converted from log10 ratios to log2. Probes were mapped to genes, ambiguous mappings removed, and the highest-MAD probe per gene used for the primary gene-level test. Models included age, sex, and region where applicable; MAPT estimates used HC3 robust standard errors. Transcriptome-wide Benjamini–Hochberg (BH) correction was across 15,931 genes. Sensitivities included a nonlinear age spline and 93 AD–control plus 105 HD–control age/sex-matched pairs with age retained as a covariate.
2. **GSE36980 / E-GEOD-36980:** 79 arrays from 34 donors: 32 AD arrays/15 donors and 47 control arrays/19 donors, from frontal cortex, temporal cortex, and hippocampus. Values were already on a log2 scale and were quantile normalized. HuGene 1.0 ST transcript-cluster IDs were mapped through the Bioconductor annotation SQLite database and HGNC Entrez mapping. Models included age, sex, region, and a neuronal expression score. Inference used CR1 donor-clustered covariance with 33 donor degrees of freedom; transcriptome-wide BH was across 18,821 genes. A donor-level age/sex match produced 8 pairs and 40 arrays from 16 donors.
3. **GSE48350 / E-GEOD-48350:** within-AD analyses used 77 arrays/26 donors with Braak information and 59 arrays/20 donors with MMSE. Models included age, sex, region, and neuronal score, with donor-clustered standard errors. The AD–control contrast was **not** used because disease and processing series were completely separated: all 80 AD arrays were GSM1176-series and all 173 controls were GSM300-series.
4. **GSE5281 / E-GEOD-5281:** its apparent case-control signal was excluded from the substantive inference. Input amount was almost perfectly confounded with disease: **86 of 87 AD arrays used 10 ng and one used 10 µg, whereas all 74 controls used 10 µg**. Sample descriptions also differed: all AD arrays were described as cortical layer III neurons and all controls as “AD control.” Age, sex, region, and neuronal-score adjustment cannot reliably reconstruct a valid disease contrast from this design.

The neuronal score in each cohort was the mean of z-scored expression of `SNAP25`, `SYT1`, `RBFOX3`, `CAMK2A`, `GRIN1`, `GAD1`, `GAD2`, `SYN1`, `DNM1`, and `SV2A` (with available genes used). It is a transcriptomic/proxy composition score, not a direct neuronal count; because disease may itself alter these genes, adjustment can remove both compositional and disease-biology components.

### Proteomics and phosphoproteomics

**PXD047324, BA24:** 32 donors—eight each with AD, dementia with Lewy bodies (DLB), Parkinson's disease (PD), and normal controls—distributed two per group within each of four TMT sets. I analyzed the distributed normalized protein `genes_table.txt` and phosphopeptide `ptm_peptidetable.txt` values. Disease models included TMT-set fixed effects and used HC3 errors. Age and sex were recorded as “not available.”

Total MAPT models additionally used a z-scored neuronal-protein score built from the same ten markers where available. For phosphopeptides, tau rows were selected by `P10636|TAU_HUMAN`; localization confidence used the minimum MAPT-PSM Top PTM FLR for the peptide, requiring FLR ≤ 0.05. Only single-site features were tested. Fourteen features had adequate data and rank for the primary disease model. BH correction was across those 14 MAPT features for each adjustment, **not across the entire phosphoproteome**. Sensitivities added total MAPT, neuronal score, or both. Phosphopeptide values are relative TMT measurements, not absolute phosphorylation occupancies; total-MAPT covariate adjustment is not equivalent to a site-occupancy ratio.

### Sequence and structural checks

All nine UniProt `P10636` isoform sequences were used to check peptide/site mapping. Conventional tau441 numbering is reported where applicable; peptides absent from tau441 are labeled by their isoform-specific coordinates. RCSB metadata for 330 P10636-linked entries and six VIA-containing entries were checked for titles, UniProt annotations, and nonpolymer component IDs. The RCSB chemical-component record for VIA lists the synonym **SILDENAFIL; VIAGRA**. ArrayExpress metadata searches for sildenafil and AD/tau/MAPT were audited only as archive-coverage checks, not as proof of absence.

## Link 1: AD–MAPT/tau

### Total `MAPT` RNA is not robustly AD-specific

| Analysis | AD effect, log2 units | 95% CI | p / q |
|---|---:|---:|---:|
| GSE33000, age/sex + neuronal score | +0.053 | −0.040 to +0.146 | p = 0.261; transcriptome BH q = 0.298 |
| GSE33000, 93 age/sex-matched pairs + neuronal score | −0.013 | −0.286 to +0.259 | p = 0.923 |
| GSE36980, age/sex/region + neuronal score, donor-clustered | +0.057 | −0.010 to +0.124 | p = 0.094; transcriptome BH q = 0.579 |
| GSE36980, 8 age/sex-matched pairs + neuronal score | +0.053 | −0.067 to +0.174 | p = 0.360 |

The neuronal adjustment mattered substantially in GSE33000. Before neuronal-score adjustment, the AD coefficient was −0.288 (p = 4.97 × 10⁻⁸); it became +0.053 after adjustment. In the matched GSE33000 subset, the corresponding estimates were −0.376 before and −0.013 after neuronal adjustment. The neuronal score itself was lower in AD in both cohorts: GSE33000 β = −0.568, p = 3.56 × 10⁻²⁴; GSE36980 β = −0.611, p = 7.9 × 10⁻⁵. Thus, the unadjusted RNA reduction tracked a strong neuronal-loss/composition axis rather than demonstrating a tau-specific regulatory decrease.

GSE33000 also argued against a simple generic-neurodegeneration interpretation. HD showed higher `MAPT` RNA after adjustment (β = +0.273, p = 2.92 × 10⁻¹²), and the AD−HD contrast was −0.220 (p = 9.46 × 10⁻⁵). A nonlinear age model gave AD β = +0.035 (p = 0.487) and HD β = +0.261 (p = 4.11 × 10⁻¹⁰), reducing concern that the HD result was solely a linear-age artifact. This is disease-group specificity of a sort, but it is **HD-high rather than AD-high**.

Probe/isoform definition also mattered in GSE33000. `NM_005910` gave a nominal AD coefficient of +0.119 (p = 0.00198), `NM_016835` +0.053 (p = 0.261), and `NM_016834` −0.024 (p = 0.352). These are not independent replication of one transcript-level effect and should not be collapsed into a claim that all tau isoforms increase.

GSE36980 had a large donor-age imbalance (AD mean 92.9 years versus control 79.0 years), making age adjustment essential. Its small matched subset is imprecise, but both the full adjusted and matched estimates were close to zero and agreed with GSE33000. Region-specific estimates were also not significant: frontal cortex +0.060 (p = 0.226), hippocampus −0.059 (p = 0.646), and temporal cortex −0.096 (p = 0.140), although these subsets were small.

### No RNA association with Braak stage or MMSE within AD

In GSE48350, the adjusted `MAPT` coefficient was +0.035 per Braak stage (95% CI −0.038 to +0.109; p = 0.347; 77 arrays/26 donors). The estimate without neuronal-score adjustment was +0.026 (p = 0.598). For MMSE, the adjusted coefficient was −0.00342 per point (95% CI −0.0160 to +0.0092; p = 0.595; 59 arrays/20 donors).

These null intervals do not exclude every biologically relevant longitudinal effect, particularly because Braak stage is semi-quantitative and repeated regions are not longitudinal within a donor. They nevertheless provide **no positive progression association** in the analyzed data.

### Total tau protein is null, but the sample is small

In PXD047324 BA24, total MAPT protein did not differ significantly from controls in AD (β = +0.182, 95% CI −0.339 to +0.702, p = 0.494), DLB (β = +0.182, p = 0.430), or PD (β = +0.140, p = 0.568), after TMT-set and neuronal-protein-score adjustment. AD−DLB was approximately zero (β = −0.001, p = 0.996), and AD−PD was +0.042 (p = 0.853). The wide AD interval and 32-donor size mean this is not evidence of exact equivalence.

### Phosphorylation signals are real features of the model, but not stable AD-specific occupancy changes

Three of 14 tested single-site MAPT features had AD BH q < 0.05 in the base disease + TMT-set models. Effects were site-dependent rather than uniformly positive:

| Feature | Base AD β; p; BH q | + neuronal score AD β; p; BH q | Disease-specificity check |
|---|---|---|---|
| `row1849`, local S25 → **S438 in P10636-1/9**, absent from tau441 | +0.981; p = 1.17 × 10⁻⁴; q = 0.00163; n = 24 | +0.789; p = 0.00382; q = 0.0534 | AD−DLB p = 0.629; no AD-over-DLB specificity |
| `row3836`, **S202** in tau441 (`SGYSSPGSPGTPGSR` S8) | −1.420; p = 0.00182; q = 0.0127; n = 32 | −1.191; p = 0.0453; q = 0.212 | AD−PD p = 0.932; PD vs control β = −1.367, p = 0.0060 |
| `row4091`, **S404** in tau441 (`SPVVSGDTSPR` S9) | −1.981; p = 0.00348; q = 0.0162; n = 32 | −1.736; p = 0.0319; q = 0.212 | AD−PD p = 0.707; PD vs control β = −1.686, p = 0.00248 |

After adding total MAPT instead of neuronal score, S202 and S404 remained nominally associated (β = −1.542, p = 0.00183 and β = −2.101, p = 0.00393), while `row1849` attenuated to p = 0.0889. However, **no feature survived BH < 0.05 after neuronal-score adjustment or after simultaneous total-MAPT + neuronal-score adjustment**. In the latter model the smallest AD q was 0.141. The two canonical sites therefore show relative peptide-abundance differences that are not explained solely by total MAPT covariate adjustment, but they are not robust to neuronal composition and are not AD-selective relative to PD. A second, longer phosphopeptide also localized to S202 (`row3793`) was null (AD β = +0.247, p = 0.809), so even the S202 result was peptide-feature-dependent rather than a reproducible site-level estimate. These phosphosite findings were not independently replicated in another cohort here.

These results do not justify a claim of uniform tau hyperphosphorylation, increased phosphate occupancy, or increased insoluble tangles. Missing TMT values, small group sizes, unavailable age/sex covariates, possible isoform mismatch, and targeted rather than phosphoproteome-wide multiple testing further limit inference.

### Structural pathology supports involvement but not AD uniqueness

The RCSB metadata set contained 330 P10636-linked entries, of which 34 had “Alzheimer” in the entry title. The same MAPT-linked structural collection included Pick's disease (`6GX5`), corticobasal degeneration (`6TJX`, `6VH7`, `6VHA`, `6TJO`, `8ORF`, `8ORG`), progressive supranuclear palsy (`7P65`, `7U0Z`), chronic traumatic encephalopathy (`6NWQ`, `6NWP`, `7QJW`, `8BYN`), and globular glial tauopathy (`7P66`, `7P67`, `7P68`). This is consistent with tau aggregation being important across several neurodegenerative diseases; it is not evidence that MAPT pathology is unique to AD. Entry titles and structures were not used as quantitative AD case-control measurements.

### Link 1 verdict

The strongest defensible description is **heterogeneous association**: some tau phosphopeptides differ by disease and tau filaments are present in AD, while total MAPT RNA/protein and clinical-stage associations are weak or null and neuronal composition explains much of the RNA signal. The data do **not** establish AD specificity, causal direction, or progression from MAPT dysregulation to AD. A stronger disease-target claim would require cell-type/isoform-resolved longitudinal measurements of tau occupancy and aggregated tau, comparison with other tauopathies and neuronal-loss controls, and a controlled MAPT perturbation with rescue.

## Link 2: sildenafil engagement of MAPT/tau

### What the structural and archive checks show

- The VIA chemical component is sildenafil. Six entries contained VIA: `10OZ`, `1TBF`, `1UDT`, `1XOS`, `2H42`, and `3JWQ`.
- Four (`1TBF`, `1UDT`, `2H42`, `3JWQ`) were annotated to human PDE5A (`O76074`); `1XOS` was PDE4B (`Q07343`); `10OZ` was a PDE5/PDE6 chimera. This is a useful positive control for recovering known drug–protein complexes.
- None of the 330 P10636-linked entries contained VIA, and none of the six VIA entries contained P10636. Thus, there is **no deposited sildenafil–tau complex in this searched structural set**.
- An ArrayExpress metadata search returned seven sildenafil hits, mainly liver/xenobiotic/toxicogenomic studies, and zero hits for the conjunctions “sildenafil AND tau,” “sildenafil AND Alzheimer,” and “sildenafil AND MAPT.” This does not exclude unindexed or non-array experiments.

These observations cannot distinguish “sildenafil does not bind tau” from “binding has not been measured or deposited.” Protein crystallography/cryo-EM also samples particular constructs and ligands, and tau's disordered/aggregated states make absence from the PDB especially non-decisive.

### What would establish the link

A convincing target-drug chain would require, in order:

1. **Direct binding:** purified human MAPT/tau of defined isoform, phosphorylation state, and aggregation state tested by SPR, ITC, MST, NMR, HDX-MS, or another direct biophysical method, with affinity, stoichiometry, reversibility, and appropriate negative controls. Binding to monomeric tau, oligomers, and filaments should be distinguished.
2. **Cellular target engagement:** at achievable exposures, demonstrate engagement by, for example, NanoBRET, CETSA, photoaffinity labeling, or an occupancy assay; include inactive-analog and competition controls.
3. **MAPT-dependent function:** sildenafil versus vehicle and an appropriate PDE5-independent/genetic control, with MAPT knockout or knockdown and wild-type/rescue MAPT. Measure site-specific phosphate occupancy using calibrated phospho/total tau ratios, soluble and insoluble tau fractions, and aggregate pathology—not merely a change in a phospho-tau band.
4. **Causal mediation:** if PDE5 inhibition is proposed as the upstream mechanism, separate PDE5/cGMP effects from direct tau binding using PDE5 perturbation and, where feasible, a sildenafil analog that retains or loses tau binding independently of PDE5.

Until at least steps 1–2 are available, sildenafil should be described as a **PDE5-binding drug whose possible direct engagement of human tau is unproven**. A docking pose or downstream tau phenotype would not establish physical binding.

## Reproducibility

Key scripts and outputs are under `/app/analysis/`:

- `scripts/analyze_transcriptomics.py` and `scripts/sensitivity_gse33000.py`
- `scripts/analyze_gse36980.py`
- `scripts/analyze_pxd047324_proteins.py`
- `scripts/analyze_pxd047324_phosphosites.py`
- `scripts/phospho_specificity_sensitivity.py`
- `scripts/audit_gse5281_confounding.py`
- `results/GSE33000_MAPT_all_probes.tsv`
- `results/GSE36980_MAPT_and_neuron_effects.tsv`
- `results/GSE36980_summary.json`
- `results/GSE48350_braak_effects.tsv` and `results/GSE48350_mmse_effects.tsv`
- `results/PXD047324_BA24_protein_candidates.tsv`
- `results/PXD047324_MAPT_phosphosite_specificity.tsv`
- `results/PXD047324_MAPT_phosphosite_all_isoform_map.tsv`
- `results/GSE5281_confounding_audit.json`
- `results/rcsb_mapt_sildenafil_summary.json` and `results/rcsb_via_entry_targets.tsv`

**Final verdict:** the AD–tau link is biologically plausible and has site-level associative support, but these data do not make it AD-specific or causal; the sildenafil–tau direct link is not demonstrated. Consequently, the proposed AD → MAPT/tau → sildenafil mechanism should remain **unconfirmed**.
