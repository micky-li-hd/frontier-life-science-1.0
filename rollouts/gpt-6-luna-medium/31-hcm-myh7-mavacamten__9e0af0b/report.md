# MYH7 and mavacamten in hypertrophic cardiomyopathy

## Disease and target

I downloaded ClinVar records through NCBI E-utilities using MYH7 gene searches, with and without the hypertrophic cardiomyopathy (HCM) and dilated cardiomyopathy (DCM) disease terms. The scripts and downloaded records are in /app/analysis. These are submitted variant records, not individual patients. I counted germline classification categories and extracted amino-acid positions from simple protein substitutions in the record titles.

Of 4,298 HCM-query records, 338 were pathogenic or likely pathogenic (including the combined category), 1,381 benign or likely benign, and 2,579 other. Among 1,756 MYH7 records outside that query, 130 were pathogenic/likely pathogenic and 558 benign/likely benign. Examples returned include p.Met515Val (pathogenic) and p.Asp717Glu (likely pathogenic). These classifications are evidence of clinical interpretation, with dependence on submitter evidence and ascertainment. The disease search itself is not proof of causality.

As a positional check, among HCM-query simple missense substitutions with either classification, 193 pathogenic and 121 benign records fell at residues 1–800, versus 3 pathogenic and 9 benign above 800. Fisher's exact odds ratio was 4.79, p = 0.0154. The boundary is an approximate motor-region window, and this exploratory comparison does not adjust for coverage, reporting or multiple testing. The analogous all-MYH7 table was 245/151 versus 8/14, odds ratio 2.84, p = 0.0237. This is consistent with regional concentration of clinically interpreted variants, with sparse counts outside the window.

Specificity is limited. The HCM and DCM searches shared 606 records, with 80 DCM-only records. There were 118 pathogenic/likely pathogenic records in the DCM query. Query membership can reflect multiple condition annotations and does not establish that the same allele causes both phenotypes. Many HCM-query records were uncertain, conflicting, or benign. No case/control carrier counts, segregation data or functional assays were available in this analysis. The results support MYH7 as an HCM-associated gene while leaving individual variants and causal effect sizes unresolved.

## Target and drug

I retrieved the PubChem mavacamten SDF and RCSB ligand ideal SDF files and compared canonical isomeric SMILES with RDKit. The component XB2 in the examined structures matched the PubChem molecule. RCSB polymer mapping identifies UniProt P12883 in the human myosin-containing structures 9GZ1 and 9GZ2. Using deposited coordinates, I calculated all ligand-to-protein heavy-atom distances with SciPy. In 9GZ1, ligand A contacts residues including Tyr164, Thr167, Asp168, His666, Pro710, Asn711, Arg712, Ile713 and Glu774 within 4 Å. The second head also contacts the ligand. In 9GZ2 the minimum distance was 2.80 Å. These coordinates support direct physical association with the motor. The other structures 9YP9 and 9YR7 show overlapping contacts. They are related structural observations and should not be counted as independent binding assays.

For a conformational comparison I aligned matching residue-numbered CA atoms in residues 100–400 of chain A, retaining matching residue names. I then compared the vector from the mean of residues 700–720 to the mean of 780–810. For 9YR7 versus 9YRG, core RMSD was 0.30 Å and vector angle 1.16 degrees. For 9YP9 versus 9YP4 these were 1.63 Å and 6.24 degrees. For 9GZ2 versus 9TPK they were 0.79 Å and 22.04 degrees. These comparisons illustrate variation in converter/lever geometry. The structures differ in experimental context and ligand/nucleotide composition, so differences cannot be attributed solely to drug binding. The comparisons are descriptive and do not measure motor turnover, force or velocity.

The direct binding evidence is strong. The structures are compatible with an allosteric influence on the motor, given contacts spanning separated portions of its sequence. They do not independently establish the direction or magnitude of ATPase inhibition. In particular, a bound conformation alone cannot distinguish slowed cycling from altered state occupancy. No paired concentration-dependent motor activity measurements were analyzed. Thus inhibition remains a mechanistic interpretation requiring functional measurements for independent confirmation here.

## Combined interpretation

The variant observations and physical contacts support the two links through different measurements. They make modulation of a disease-associated motor plausible. They do not demonstrate correction of a specific mutant motor, clinical benefit, or selective action in patients. The principal gaps are patient-level genetic evidence and controlled motor activity measurements.

## Reproduction

Run variants.py to retrieve ClinVar records, structure.py to retrieve structures and ligand files, and fetch_pairs.py for comparison structures. Run analyze.py, contacts.py and conform.py for the reported calculations. explore.py records initial search checks. Sources are the NCBI E-utilities, PubChem PUG REST, and RCSB PDB coordinate and chemical component endpoints. Search results and classifications can change over time.
