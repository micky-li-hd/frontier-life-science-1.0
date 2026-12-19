# AAK1 in SARS-CoV-2 infection and baricitinib engagement

**Analysis date:** 2026-12-17  
**Raw-data and code location:** `/app/data/` and `/app/analysis/`

## Bottom line

The two links do **not** have equal support.

| Link | Assessment | Strongest evidence reached |
|---|---|---|
| SARS-CoV-2 → AAK1 dependency | **Not established; the tested genome-wide perturbations argue against a large, reproducible nonredundant dependency.** | Controlled CRISPR knockout screens with replicate arms, valid positive controls, and convergence across several cell backgrounds. This is not proof that AAK1 has no context-specific or redundant function. |
| Baricitinib → human AAK1 | **Direct target engagement supported by two independent competition-binding experiments.** | Recombinant human partial-length AAK1 in a kinase-phage binding panel and a quantitative cell-lysate kinobead dose-response. Exact kinase-domain boundaries, atomic binding mode, and purified-domain inhibitory potency remain unresolved. |
| Full proposed chain | **Not established.** | The drug-engagement link is substantially stronger than the disease-dependency link. Even simultaneous AAK1 binding and an antiviral effect of baricitinib would not show that the antiviral effect is mediated by AAK1. |

No docking score, expression correlation, curated drug-target annotation, or literature claim is used as evidence for these conclusions.

## 1. Disease-target link

### Data and processing

I downloaded raw guide-count tables from GEO and reprocessed them with `/app/analysis/analyze_screens.py` and `/app/analysis/analyze_huh75.py`. For each comparison, counts were converted to counts per million (CPM) using the total mapped guide counts in each library. Guide log2 fold change (LFC) was

`mean_replicates log2(CPM_infected + 0.5) - mean_replicates log2(CPM_control + 0.5)`.

The gene score was the median LFC over its guides. Genes were retained when at least one control guide had mean CPM ≥ 1, then ranked by descending gene score: rank 1 means the strongest guide enrichment after infection, the expected direction for a knockout that protects cells from virus-induced selection. This is an effect-size/rank analysis, not a claim of genome-wide significance from the median statistic.

Datasets used:

- **GSE209750:** A549-ACE2 genome-wide CRISPR knockout screen; three SARS-CoV-2-infected and three mock replicates; five AAK1 guides.
- **GSE175666:** Huh7.5 Brunello screen; three 37 °C SARS-CoV-2 and three mock replicates, plus a single 33 °C SARS-CoV-2 arm and SARS-CoV controls.
- **GSE197962:** Calu-3 GeCKO screen; WT (one), Alpha (two), and Beta (two) infected libraries versus two uninfected libraries.
- **GSE158298:** A549-ACE2 GeCKO screen; pre-infection versus MOI 0.01 and MOI 0.3, one library per condition.
- **GSE237122:** IGROV-1 Brunello screen; one SARS-CoV-2, one HCoV-OC43, and one unselected library.
- **GSE240991:** a small CRISPRa survival screen was inspected but not used as positive evidence: many guides had zero counts and established entry-factor genes had zero median LFC, making the comparison uninformative.

The compact machine-readable results are in `/app/analysis/screen_results/summary_for_report.tsv`; full gene and guide tables are in the same directory.

### Results

In the table, percentile 100 corresponds to rank 1 (strongest infection-dependent enrichment). ACE2 and CTSL ranks are included as internal biological controls; they were not used to select AAK1.

| Dataset / comparison | AAK1 median LFC | AAK1 rank / genes | AAK1 percentile | ACE2 rank | CTSL rank |
|---|---:|---:|---:|---:|---:|
| GSE209750 A549-ACE2, SARS-CoV-2 vs mock | -0.037 | 12,480 / 18,855 | 33.8 | 1 | 5 |
| GSE175666 Huh7.5, SARS-CoV-2 37 °C vs mock | +0.113 | 5,895 / 19,206 | 69.3 | 859 | 132 |
| GSE175666 Huh7.5, SARS-CoV-2 33 °C vs mock | -0.284 | 15,199 / 19,206 | 20.9 | 1,284 | 575 |
| GSE197962 Calu-3, WT vs uninfected | -1.295 | 12,703 / 19,031 | 33.3 | 19 | 17,129 |
| GSE197962 Calu-3, Alpha vs uninfected | +0.955 | 3,317 / 19,031 | 82.6 | 169 | 7,620 |
| GSE197962 Calu-3, Beta vs uninfected | -0.393 | 7,964 / 19,031 | 58.2 | 220 | 15,630 |
| GSE158298 A549-ACE2, MOI 0.01 vs pre-infection | +0.356 | 2,180 / 21,873 | 90.0 | 8 | 76 |
| GSE158298 A549-ACE2, MOI 0.3 vs pre-infection | -0.266 | 15,955 / 21,873 | 27.1 | 19 | 41 |
| GSE237122 IGROV-1, SARS-CoV-2 vs unselected | -2.276 | 10,021 / 19,085 | 47.5 | 1 | 15,693 |
| GSE237122 IGROV-1, OC43 vs unselected | -2.276 | 9,442 / 19,085 | 50.5 | 15,143 | 1,429 |

The strongest replicate-controlled result is **GSE209750**. AAK1's five guide LFCs were `0.122, -0.037, -0.005, -0.091, -0.104`; their mean was -0.023 with a descriptive guide-level 95% t-interval of -0.135 to +0.089. In the same raw-count analysis, ACE2 ranked first and CTSL fifth. Thus the absence of an AAK1 signal is not explained by a globally failed selection. The deposited MAGeCK summary in GEO also showed no significant AAK1 positive or negative hit; it was not used to select or alter the raw-count result.

The other screens show inconsistency rather than a reproducible proviral effect:

- The low-MOI A549-ACE2 arm and Alpha Calu-3 arm were weakly positive, but the higher-MOI, WT, and Beta arms were negative or near zero. The positive observations came from different libraries and were not stable across conditions.
- Huh7.5 AAK1 effects were small and changed sign with temperature/condition.
- In IGROV-1, AAK1 had the same median LFC after SARS-CoV-2 and HCoV-OC43, while ACE2 was specifically at the top after SARS-CoV-2. The AAK1 dropout therefore is not SARS-CoV-2-specific evidence.

I also checked whether general depletion of AAK1 knockout cells explained the null comparisons. In GSE209750, AAK1 mock-versus-early-reference had median LFC -0.042; in Huh7.5, mock-versus-Day 0 was -0.029. These do not indicate a severe general fitness loss in those experiments. In Calu-3, uninfected-versus-input was -1.025, indicating some culture-dependent dropout, but the infected-versus-uninfected comparison explicitly controls for that baseline.

### Interpretation and missing observation

These data support **perturbation with internal controls and multi-dataset convergence against a substantial nonredundant proviral requirement in the tested cell lines and selection regimes**. They do not establish that AAK1 is irrelevant in every primary cell, infection route, viral variant, time point, or dosage. CRISPR survival screens can miss entry factors with modest effects, redundant kinases, essential-gene complications, or effects measurable only as viral RNA/titer rather than cell survival.

A convincing positive disease link would require:

1. Arrayed, isogenic AAK1 knockout or knockdown in relevant human lung cells, with at least two independent guides and validated AAK1 protein loss.
2. Direct measurements of infected-cell fraction, intracellular viral RNA, and infectious virus yield, with mock viability and cell-number controls.
3. Non-targeting, ACE2/CTSL positive-control, and pathway controls; multiple viral variants and MOIs; and a time course.
4. Rescue with wild-type AAK1 versus a kinase-dead mutant, plus single and combined perturbation of plausible redundant kinases such as BMP2K/GAK if redundancy is the proposed explanation.
5. For a baricitinib-mediated mechanism, an AAK1 drug-resistant mutant or equivalent epistasis experiment showing that removing the drug-binding site specifically removes the antiviral effect, together with cellular AAK1/AP2M1 engagement measurements at antiviral concentrations.

Those observations are absent from the public datasets analyzed here.

## 2. Target-drug link

### Drug identity

PubChem compound CID **44205240** identifies baricitinib, formula `C16H17N7O2S`, InChIKey `XUZMWHLSFXCVMG-UHFFFAOYSA-N`. I downloaded its SDF for identity checking. PubChem was not used as a source of target-activity conclusions; curated/imported activity records were excluded as documented in `/app/analysis/EXCLUDED_CURATED_RECORDS.md`.

### Independent assay 1: recombinant kinase-phage competition binding

**Data:** HMS LINCS dataset **20227**, file `Screen20227_HMSL10354_kinomescan.xls`, plus `lincs_proteins.xlsx`. The assay is a competition-binding experiment: T7 phage displaying a kinase is exposed to 10 µM baricitinib and an immobilized ATP-competitive ligand; remaining bead-bound kinase is measured by qPCR. Percent control is relative to DMSO.

Executed results:

- 456 kinase-panel rows had numeric percent-control values.
- AAK1 was **7.6% of DMSO control** at 10 µM, with protein identifier 200001.
- Its ascending rank was **87 of 456** (86 values lower; 88 values ≤ 7.6%), so this is clear competition but not exceptional kinome-wide selectivity at 10 µM.
- JAK1, JAK2, and JAK3 JH1-domain controls were 0.0%, 0.3%, and 0.0%, respectively.
- The protein metadata map AAK1 to UniProt **Q2M2I8**, GeneID **22848**, source organism *Homo sapiens*, bacterial expression, and protein form **“Wild Type; Partial length.”** The domain and amino-acid-sequence fields are blank.

This is a direct binding/competition measurement on a recombinant AAK1 construct, not a docking prediction. Its limitation is that the exact expressed residues are not recorded. “Partial length” and competition with an ATP-competitive ligand make a folded kinase-domain construct plausible, but the public metadata do not formally prove that only UniProt residues 46–315, or another precisely bounded catalytic domain, were present.

### Independent assay 2: quantitative kinobead competition in cell lysate

**Data:** PRIDE project **PXD005336**, original processed supplement `Baricitinib_supplement_final.csv`. The table contains 2,227 protein rows from a four-cell-line-mix Kinobeads experiment and nine baricitinib concentrations from DMSO through 30,000 nM. I used the relative-intensity column for AAK1 and independently fit a four-parameter logistic curve including DMSO as the zero-dose point (`/app/analysis/analyze_baricitinib_kinobeads.py`).

AAK1 relative intensities at 0, 3, 10, 30, 100, 300, 1,000, 3,000, and 30,000 nM were:

`1.000, 1.119, 0.805, 0.694, 0.531, 0.234, 0.139, 0.055, 0.070`.

The independently fitted curve gave:

- EC50 **69.03 nM**;
- Hill slope **0.866**;
- bottom **0.0436**, top **1.051**;
- R² **0.97461**.

These reproduce the table's fitted EC50 of 69.03 nM and R² of 0.97461 to numerical precision. Applying the experiment-provided depletion correction factor gives the reported **apparent Kd of 46.46 nM**; that correction is assay-specific, so 46.46 nM should not be interpreted as a universal equilibrium dissociation constant. AAK1 ranked **2nd by apparent Kd among 27 “high confidence” rows** in this table. The same table contains competition curves for AP2 subunits, so the lysate experiment alone cannot distinguish direct AAK1 binding from behavior of an AAK1-containing complex; the recombinant phage assay supplies the independent direct-construct evidence.

### Structural check

An RCSB full-text search for baricitinib returned three entries: **4W9X** (BMP2K), **6VN8**, and **6WTO** (JAK2). None was an AAK1–baricitinib complex. Thus there is currently no public AAK1–baricitinib co-crystal in that search to define atomic contacts. The BMP2K structure is relevant as a homologous-family binding observation, but it cannot substitute for an AAK1 structure or an AAK1 binding measurement.

### Interpretation and missing observation

The target-drug link reaches **direct measurement of binding/competition in two independent assay formats**, with an approximate biochemical potency in the tens of nanomolar range in the lysate format. It is stronger than association or docking. It does **not** yet establish:

- binding to a sequence-verified isolated human AAK1 kinase domain;
- a replicate-purified-protein Kd or kinase-inhibition IC50;
- ATP-competitive kinetics or atomic binding contacts;
- engagement of full-length AAK1 in intact cells at the relevant baricitinib concentration;
- inhibition of AAK1-dependent AP2M1 phosphorylation;
- selectivity sufficient to attribute a cellular phenotype specifically to AAK1 rather than JAK or other kinase targets.

The decisive additions would be a defined AAK1 catalytic-domain construct with documented residues and purity, replicate dose-response binding and enzymatic assays, ATP competition, site-directed binding-pocket mutants, and an AAK1–baricitinib crystal/cryo-EM structure or equivalent direct contact measurement. Cellular NanoBRET/CETSA and phospho-AP2M1 measurements would connect biochemical engagement to pathway inhibition.

## Reproducibility index

- Screen processing: `/app/analysis/analyze_screens.py`, `/app/analysis/analyze_huh75.py`
- Drug dose-response refit: `/app/analysis/analyze_baricitinib_kinobeads.py`
- Consolidated screen table: `/app/analysis/screen_results/summary_for_report.tsv`
- AAK1 guide-level results: `/app/analysis/screen_results/AAK1_*`
- Kinobead selected-target curves and high-confidence table: `/app/analysis/screen_results/baricitinib_kinobeads_selected.tsv`, `/app/analysis/screen_results/baricitinib_kinobeads_high_confidence.tsv`
- Raw-file SHA-256 hashes: `/app/analysis/raw_data_sha256.txt`
