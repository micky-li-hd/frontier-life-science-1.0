# ERBB2, breast cancer and trastuzumab

## Summary

The molecular subset is well supported by matched tumor measurements. A genetic perturbation changes proliferation-associated transcription in one breast cancer model, and an independent drug-response dataset provides limited support for pathway dependence. The clinical randomized comparison supports an antitumor benefit of trastuzumab in the HER2-positive population. The crystal coordinates directly show an antibody–receptor interface. The clinical comparison does not isolate the fraction of benefit mediated by receptor signalling inhibition versus immune effector mechanisms.

## Tumors and copy number

I retrieved per-sample GISTIC copy-number calls, log2 copy number, RNA-seq RSEM values and ERBB2 RPPA measurements from the cBioPortal API study `brca_tcga_pan_can_atlas_2018`. I joined by sample ID, retained complete pairs for each calculation and used Spearman correlations. The scripts and downloaded responses are in `analysis/tcga.py`, `analysis/tcga_controls.py` and `data/raw/`. The joined table is `analysis/tables/tcga.csv`.

Among 1,084 samples, 1,070 had paired ERBB2 GISTIC and RNA values. Spearman rho was 0.666. Median RNA values were 4,055, 7,102, 9,474 and 87,908 for calls -1, 0, 1 and 2 respectively. The high versus neutral median log2 ratio was 3.63, with a sample bootstrap interval of 3.06 to 3.99. Continuous copy number gave rho 0.667. Among samples with both RNA and RPPA, their correlation was 0.621 (863 samples). Median RPPA values for high and neutral copy number were 2.8019 and 0.6364.

These are associations across bulk tumors. Tumor purity and subtype can affect the measurements. Neighboring GRB7 and STARD3 also show copy-number/RNA correlations of 0.563 and 0.642. Nearly all ERBB2 high calls coincide with high calls for these neighbors. EGFR, a comparison receptor, had rho 0.053. Thus amplification marks increased ERBB2 abundance, while the amplicon alone cannot identify the gene responsible for growth.

## Perturbing the target

GEO GSE60182 provides six BT-474 mRNA FPKM files, three negative-control siRNA samples and three HER2-directed siRNA samples. I joined by gene symbol, calculated log2(FPKM + 1) and subtracted group means. See `analysis/knockdown.py` and `analysis/tables/knockdown.csv`.

ERBB2 FPKM was 112.67, 112.21 and 123.65 in controls and 26.57, 24.90 and 28.06 after knockdown. Its log2 difference was -2.09. MKI67, PCNA, CCNB1 and CDK1 differences were -1.60, -2.08, -2.52 and -2.69. ERBB3 instead increased by 0.68. The mean log expression of the 12 selected proliferation markers in the script fell by 2.01. Enumerating all 20 assignments of three samples to treatment gives a two-sided permutation p of 0.10. This is a descriptive marker panel and its genes are correlated.

This controlled perturbation supports a link from ERBB2 depletion to a change in the proliferation transcriptional state in this model. It does not directly measure cell number, cell death, kinase activity or growth rate. Negative siRNA controls address transfection effects, but off-target effects and the absence of an RNAi-resistant rescue limit attribution. Replicate genetic perturbations with rescue, growth curves and phosphoprotein measurements across amplified and nonamplified lines would directly test the proposed signalling dependence.

As independent pharmacological evidence I joined CCLE 2019 drug AUC, expression and copy-number observations from the cBioPortal API. In the breast-labelled samples with all required values, nine had both lapatinib AUC and ERBB2 RNA and CNA. The three high CNA samples had median AUC 0.6554 versus 0.98195 for six neutral samples, with two-sided Mann–Whitney p 0.0476. RNA versus AUC rho was -0.50 (p 0.170). EGFR RNA versus AUC rho was 0.017. GRB7 and STARD3 high calls coincided with ERBB2 high calls in these samples. See `analysis/celllines.py`, `analysis/response.py` and `analysis/tables/ccle.csv`. This small, selected panel supports differential drug sensitivity weakly. Lapatinib has multiple receptor activities and the cell lines differ in many other respects. This experiment cannot identify ERBB2 as the sole cause.

## Direct engagement

I downloaded the public coordinates of PDB 1N8Z from PDBe and parsed the mmCIF file with Biopython. Its entity annotations identify the light and heavy chains as Herceptin Fab and the third protein as erbB-2. The experimental method field is X-ray diffraction and the reported resolution is 2.52 Å. I calculated interchain heavy-atom distances from the coordinates, excluding nonprotein residues. At 4 Å there are 107 atom pairs involving 14 antibody residues and 17 receptor residues. At 5 Å there are 403 pairs involving 21 antibody residues and 19 receptor residues. A solvent-accessibility calculation after removing nonprotein atoms gives a total buried area of 1,442.5 Å² across both partners, using a 300-point Shrake–Rupley calculation. See `analysis/structure.py`, `analysis/sasa.py` and `analysis/tables/interface.csv`.

This is direct structural evidence of physical engagement in a crystallized Fab–receptor complex. The coordinate analysis does not measure affinity, kinetics, specificity against other receptors or occupancy in a tumor. Distance cutoffs are geometric conventions. The structure alone cannot show an antitumor effect.

## Drug perturbation in cells

GEO GSE284388 provides RSEM expected counts for SKBR3 cultures labelled untreated, Herceptin and biosimilar, with eight samples per group. The sample metadata describes RNA collection on day 7. I estimated median-ratio size factors from the 14,945 genes positive in all samples, divided counts by these factors and used log2(count + 1). I compared group mean log expression and ran per-gene Welch tests with Benjamini–Hochberg adjustment. See `analysis/drug_rna.py` and `analysis/tables/drug_rna.csv`.

Herceptin versus control gave log2 differences of -0.220 for PCNA, -0.268 for MCM2, -0.266 for CCNB1 and -0.587 for CDK1. MKI67 was -0.125 with adjusted p 0.216. ERBB3 increased by 0.434. The mean of the same 12 proliferation markers used above changed by -0.249; the exact two-sided permutation p was 0.000155 over all assignments of eight of the sixteen samples. The biosimilar contrast was -0.255 for this marker mean. The permutation assumes exchangeable independent samples. These data support a drug-associated transcriptional response in this model, with a smaller marker shift than in the knockdown experiment. The untreated control does not isolate Fc or binding effects, and this analysis does not measure viable cell counts or phosphosignalling.

## Clinical effect and attribution

I extracted numerical outcome tables and design fields from the public ClinicalTrials.gov API records NCT00045032 and NCT01275677. I calculated differences and ratios from the posted percentages, without using publication conclusions. The first record describes randomized, open-label assignment after surgery and chemotherapy in patients with HER2 IHC 3+ or positive FISH. Its initial comparison lists 1,693 participants per arm and DFS events of 12.9% with observation and 7.5% with one year of trastuzumab. The absolute difference is -5.4 percentage points and the ratio is 0.581. At the eight-year median follow-up the posted DFS event percentages were 33.6% and 27.7% respectively. The posted tumor recurrence percentages were 29.8% and 23.4%. These are reported percentages, and the simple ratios do not account for time to event or censoring.

The second randomized record enrolled HER2-low, nonamplified tumors. Its primary invasive disease-free percentages were 89.2% with chemotherapy and 89.8% with chemotherapy plus trastuzumab, with 1,602 and 1,598 participants respectively. The difference is 0.6 percentage points. This is a separate trial with different populations and treatment contexts, so it cannot supply a randomized interaction test across HER2 strata. See `analysis/trial.py` and the two JSON records in `data/raw/`.

Random assignment supports a causal effect of adding trastuzumab in the first trial. The contrast with the second trial is consistent with dependence on HER2 status. Open-label design and aggregate reporting limit independent assessment of endpoint ascertainment and survival models. The clinical data do not manipulate binding independently of the antibody. Combined with the structure and molecular perturbation, engagement is a plausible explanation for benefit, with independent convergence across measurements. A binding-deficient antibody matched for Fc properties, an engagement-resistant receptor retaining signalling, and matched Fc-silent comparisons would help separate engagement, signalling inhibition and immune effector contributions. Patient-level time-to-event data and a within-trial biomarker interaction would strengthen quantitative inference.

## Reproduction

Run the Python scripts from /app. The TCGA and CCLE scripts cache API responses in data/raw. The structure and GEO analyses use the downloaded coordinate and expression files. No docking score is used as binding evidence.

## Strength of the links

Amplification to abundance is a strong observational association with independent RNA and protein measurements. ERBB2 to growth dependence has controlled genetic perturbation evidence for a proliferation-associated transcriptional response and limited convergent pharmacological and clinical evidence. Direct growth dependence on HER2 kinase signalling remains incompletely established by these analyses. Trastuzumab to HER2 has direct structural measurement. Trastuzumab to clinical benefit has randomized evidence in the selected population. Attribution of that benefit to binding is supported by convergence, while the contribution of signalling blockade versus Fc-dependent effects remains unresolved.
