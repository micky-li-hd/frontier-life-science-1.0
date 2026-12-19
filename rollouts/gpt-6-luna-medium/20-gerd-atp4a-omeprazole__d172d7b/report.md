# Gastric ATP4A/ATP4B and omeprazole

## Assessment

**Disease–target: structural and expression convergence, with a causal gap.** The data support a gastric epithelial pump with a cation-coordination site. A terminal acid-export role is a plausible mechanistic interpretation. These data do not demonstrate that blocking it suppresses secretion initiated separately by histamine, gastrin and acetylcholine, or establish a causal effect on peptic ulcer disease or GERD.

**Target–drug: chemical prediction only in the retained evidence.** The omeprazole graph contains a sulfoxide and nitrogen heterocycles. A chemical interaction hypothesis is possible, but these features and the protein coordinates do not measure inhibition or engagement. The physiologically relevant direct-inhibition and acid-suppression mediation claims remain unverified here.

## Gastric expression

I used the deposited cell-by-gene count matrices in [GSE134520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134520), downloaded from the series supplementary tar. Eight complete gzip members were retained and passed gzip integrity checks. The remainder of the download was incomplete and excluded. Sample titles and subject IDs were taken from the individual GEO sample records. The three non-atrophic gastritis samples have subject IDs P1, P2 and P9. The three chronic atrophic gastritis samples have IDs P3, P4 and P4. The two wild intestinal metaplasia samples have IDs P5 and P6. These are gastric specimens, not a PUD or GERD case-control cohort.

For each gene I counted cells with a positive count. For ATP4A/ATP4B co-detection I summed all matrix counts per cell, binned cells by within-sample total-count deciles, and permuted ATP4B detection within bins 500 times with a fixed random seed. Expected overlap is the sum of the products of the two detection counts divided by bin size. The table gives observed and depth-adjusted expected overlap. All numbers are from `analysis/tables/strata.csv`.

| Sample | Cells | ATP4A+ | ATP4B+ | Both | Expected |
|---|---:|---:|---:|---:|---:|
| NAG1 | 2774 | 0 | 0 | 0 | 0.00 |
| NAG2 | 1998 | 0 | 1 | 0 | 0.00 |
| NAG3 | 1865 | 0 | 1 | 0 | 0.00 |
| CAG1 | 4371 | 183 | 121 | 38 | 7.45 |
| CAG2 | 10401 | 190 | 96 | 47 | 2.57 |
| CAG3 | 8269 | 197 | 97 | 27 | 3.70 |
| IMW1 | 2941 | 30 | 28 | 15 | 0.39 |
| IMW2 | 2384 | 1 | 1 | 1 | 0.00 |

Co-detection exceeds the depth-stratified expectation in the CAG samples and IMW1. As a comparison, ATP1B1 and ATP4A overlap in CAG2 was 115 versus 99.28 expected. The complete table also includes epithelial, immune and other pump-related markers. The comparison controls for sequencing depth approximately and preserves sample membership. It does not control for cell type, ambient RNA or other cell state differences. Sparse detection is an important limitation, especially in the NAG samples. The CAG2 and CAG3 subject IDs coincide, so these are not independent donors. Co-expression supports shared cellular context and does not establish protein assembly or disease causation.

## Protein coordinates

I parsed the public PDB coordinate files [6JXH](https://www.rcsb.org/structure/6JXH) and [6JXK](https://www.rcsb.org/structure/6JXK). Their headers identify pig material and resolutions of 2.50 and 4.30 Å respectively. The former is a mutant structure, which limits extrapolation. I measured distances from deposited K-labeled atoms to protein oxygen atoms in the same chain. In 6JXH chain A, ion 1112 has oxygen distances of 2.56 Å to Val341 O, 2.62 Å to Ala339 O, 2.77 Å to Glu795 OE2 and 2.93 Å to Glu343 OE1. The corresponding 6JXK chain A site, ion 1106, has distances of 2.59 Å to Glu795 OE2 and 2.75 Å to Glu343 OE1. Ion identity and coordinates are as deposited, and the lower-resolution distances have limited precision.

Local alignment of the 6JXK chain A sequence to the human ATP4A sequence from UniProt P20648 aligned 986 residue pairs, 970 identical. Pig Glu343 and Glu795 map to human Glu345 and Glu797. The nearest resolved cysteine sulfur to ion 1106 was pig Cys813 at 9.55 Å, mapping to human Cys815. This is a distance to an ion in one conformation, not a drug–protein contact. The coordination geometry supports a cation site and the sequence alignment supports transfer of this structural hypothesis to human ATP4A. Neither structure measures flux, proton exchange stoichiometry, upstream signaling or an omeprazole adduct.

To establish the terminal-step claim, the missing observations are pump-dependent proton flux and separate stimulated acid output under each of the three signals, with matched untreated and pump-loss controls and restoration by functional pump. The gastric expression and structural observations alone cannot show that every signal requires this pump. Disease-specific causality would additionally require relevant clinical or genetic evidence linking altered pump function to disease outcomes.

## Omeprazole

I retrieved the molecular SDF for [PubChem CID 4594](https://pubchem.ncbi.nlm.nih.gov/compound/4594) and parsed it with RDKit. The graph gives C17H19N3O3S. Its sulfur has a double bond to oxygen and single bonds to two carbons, and its three nitrogen atoms are aromatic. This provides a structural starting point for a chemical reactivity hypothesis. It does not identify an activated species, establish its abundance at gastric pH, or show attachment to the pump. The proximity of a cysteine to the ion site does not establish reaction or inhibition.

I initially inspected PubChem assay records, then checked their depositor provenance. The relevant records originated in ChEMBL, which is excluded by the task. I removed those records and their derived outputs and have not used their values as evidence. No independent direct inhibition or engagement measurement was retained.

The missing evidence is a target-specific measurement of activity or occupancy with omeprazole or its identified active species under relevant pH and exposure conditions, with vehicle, pH and target-specificity controls. To connect engagement to acid suppression, matched acid-output measurements and a target-dependent rescue or equivalent mediation test would be needed. The current chemical prediction cannot distinguish direct inhibition from indirect effects.

## Reproduction

The count matrices are in `data/raw/`. Run `python analysis/expression.py`, `python analysis/strata.py` and `python analysis/structure.py` from /app. `python analysis/chemistry.py` also fetches the public PubChem SDF and UniProt sequence. The coordinate files are `analysis/6JXH.pdb` and `analysis/6JXK.pdb`, obtained from `https://files.rcsb.org/download/{ID}.pdb`. The count archive is `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134520/suppl/GSE134520_RAW.tar`. The scripts require NumPy, Biopython, RDKit and requests as applicable.
