# TNIK in IPF and rentosertib engagement

## Findings

The public measurements examined here do **not** establish the full chain. Bulk lung expression gives little support for increased TNIK in IPF or a relationship with physiological severity. Cultured fibroblasts show a treatment-associated change in a TNIK probe, in the decreasing direction. The human kinase complex gives direct structural evidence of rentosertib engagement at the nucleotide pocket. ATP competition is structurally plausible. I did not recover a concentration-by-ATP inhibition experiment, so competitive enzyme kinetics and an inhibition constant remain unestablished here.

## Lung tissue and severity

I downloaded the GEO series matrices for [GSE53845](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53845) and [GSE32537](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32537) and platform annotations GPL6480 and GPL6244. These are deposited processed microarray intensities, not reprocessed scanner files. I selected probes by the platform gene symbol, used the median when multiple mapped probes were available, and restricted comparisons to IPF and control. The downloaded GPL6480 annotation is incomplete, so additional probes may be missing. The TNIK probe used was A_23_P135568. GPL6244 used 8092095. The two platforms have different scales and were analyzed separately.

In GSE53845, 40 IPF and 8 control samples gave mean TNIK values 0.0278 and 0.1183. The difference was -0.0905, with Welch 95% CI -0.4071 to 0.2261 and p = 0.529. In GSE32537, 119 IPF/UIP and 50 controls gave means 6.7741 and 6.8706. The difference was -0.0965, CI -0.2025 to 0.0094 and p = 0.074. The age, sex, smoking and RNA integrity adjusted HC3 regression gave -0.1760, CI -0.3511 to -0.00095, p = 0.049. All cases in this comparison came from LTRC and all controls from IIAM/NJH. Repository and disease are inseparable, making the adjusted estimate especially vulnerable to collection effects. In the other cohort, necropsy controls differ in collection from biopsy and transplant cases.

Within IPF/UIP in GSE32537, Spearman correlation of TNIK with FVC percent predicted was 0.091 (117 observations, p = 0.330, bootstrap 95% interval -0.095 to 0.280). For DLCO percent predicted it was -0.006 (99, p = 0.953), and for St George's total score -0.055 (119, p = 0.550). In an HC3 regression of FVC on TNIK, age, sex, smoking and RNA integrity, the TNIK coefficient was 6.58, CI -0.20 to 13.36. Adding ACTA2, COL1A1, COL3A1, FN1 and POSTN gave 3.89, CI -4.87 to 12.65. Lower FVC is generally worse physiology, and FVC is an imperfect proxy for fibrosis extent. There is no convincing severity gradient in these analyses. The data are cross-sectional and do not measure progression.

The evidence is **bulk association**, with the direction of the case difference opposing an increase. Within IPF, TNIK correlated with ACTA2 (-0.185), COL1A1 (0.221), COL3A1 (0.265), FN1 (0.509) and POSTN (-0.013). These exploratory correlations mix cell populations and have unadjusted p values in the log. They cannot establish fibroblast-specific expression or TNIK activity. Independent cohorts with matched collection, histological fibrosis scores and donor-level fibroblast measurements would help resolve this.

## Fibroblast activation

I used the paired medium-only and TGF-beta samples in [GSE1724](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1724), matching the donor labels in the sample titles. GPL8300 annotation mapped 32680_at to TNIK. I log2 transformed the deposited positive intensities and subtracted each matched control from its treated value. Across nine pairs the mean change was -0.951 log2 units, paired t p = 0.00728. All nine changes were negative, giving a two-sided exact sign-test p = 0.00391. The three IPF pairs averaged -1.200 and the three control pairs -0.825. ACTA2 averaged +0.223 across pairs, p = 0.173, and COL3A1 averaged +0.135, p = 0.292. Thus even the activation-marker response was variable.

This is **controlled stimulus perturbation** of cultured cells, with paired untreated controls, and provides evidence that the TNIK probe responds to treatment. It does not perturb TNIK itself. TNIK intensities were low relative to several matrix-marker probes, and background or probe specificity could affect the magnitude. Neither protein abundance nor kinase activity was measured. A TNIK-specific perturbation with rescue, viability controls and matrix readouts would be needed for a causal fibroblast claim.

## Direct engagement and ATP competition

I obtained the human TNIK sequence from UniProt Q9UKE5, its structure accession cross-references, the [8ZML coordinates](https://files.rcsb.org/download/8ZML.cif), and the associated [structure factors](https://files.rcsb.org/download/8ZML-sf.cif). I compared the RCSB A1D8H chemical-component SMILES with the PubChem name-resolved CID 164938183 connectivity SMILES using RDKit. Their InChIKeys matched. The structure reports 2.489 Å resolution. Sequence alignment to the canonical human sequence gave 301 identities and zero mismatches for chain A and 300 identities and zero mismatches for chain B in the aligned regions. Both chains contain a modeled 36-heavy-atom ligand.

Minimum heavy-atom distances in chain A included Cys108 at 3.04 Å, Leu103 at 3.03 Å, Lys54 at 3.37 Å and Met105 at 3.34 Å. The ligand oxygen O01 is 3.04 Å from the Cys108 backbone nitrogen, and N27 is 3.37 Å from Lys54 NZ. These distances are compatible with polar contacts. Chain B gave similar distances. I calculated these directly from coordinates, excluding hydrogens.

As a check on support in the diffraction data, I Fourier transformed the deposited FWT/PHWT coefficients with Gemmi. Mean density at the ligand atom positions was 2.70 and 2.36 map standard deviations for chains A and B. The corresponding difference-map means were 0.28 and -0.16 standard deviations. None of 500 randomly translated ligand coordinate sets per chain, shifted 4–10 Å, reached the observed mean. This is a local descriptive check. The deposited maps are model phased and include the ligand, so the comparison is biased and does not replace an omit-map refinement. The chains share a crystal and are not independent experiments.

For the nucleotide comparison I superposed matching protein C-alpha atoms from [7XZR](https://files.rcsb.org/download/7XZR.pdb), which contains the ATP analogue ANP, onto 8ZML. For 8ZML chain A against 7XZR chain A, 296 matched atoms gave RMSD 1.287 Å. After transformation, 16 drug atoms lay within 2 Å of ANP atoms. Other chain pairings gave 16–18 such atoms. This steric overlap supports mutually exclusive occupancy of the modeled poses. It is a **direct structural measurement of engagement** and a **structural prediction of competition**. It does not measure affinity, catalytic inhibition, kinetic mechanism or cellular selectivity. A rate matrix across ATP and drug concentrations, with vehicle and assay-interference controls and fits comparing competitive and mixed inhibition, would be needed to establish interpretable ATP-competitive inhibition and estimate Ki. No such matrix was analyzed here.

## Reproduction

Run from /app with Python, pandas, NumPy, SciPy, statsmodels, Biopython, RDKit and Gemmi. The latter was installed under analysis/deps.

    OPENBLAS_NUM_THREADS=1 python analysis/expression.py
    OPENBLAS_NUM_THREADS=1 python analysis/group.py
    python analysis/fibroblast.py
    OPENBLAS_NUM_THREADS=1 python analysis/sensitivity.py
    python analysis/structure.py
    PYTHONPATH=analysis/deps python analysis/density.py

Inputs are in analysis/raw, selected sample values in analysis/tables and command output in analysis/logs. GEO matrices were downloaded from ftp.ncbi.nlm.nih.gov/geo/series/ and platform files from ftp.ncbi.nlm.nih.gov/geo/platforms/. The structural files came from files.rcsb.org, the sequence from rest.uniprot.org and the chemical identity from pubchem.ncbi.nlm.nih.gov. No causal conclusion about therapeutic benefit follows from these measurements.
