# SLC5A2, HFrEF and dapagliflozin

## Summary

The drug–target link has direct structural support. The human SGLT2 model contains dapagliflozin in a sugar-binding cavity extending into the extracellular vestibule, with local map support. Selectivity over SGLT1 remains unmeasured in this analysis. The homolog has a very similar pocket.

The disease–target link is weaker. Renal expression and the physiology of sodium/glucose transport give a plausible indirect route to heart failure. Ventricular RNA is very low, and the examined broad heart-failure GWAS gives no strong regional association. The ventricular disease comparison provides a small expression association with dilated cardiomyopathy. These observations do not establish that changing SGLT2 changes HFrEF. The complete causal chain remains unproven.

## Disease–target

### Tissue and ventricular observations

I used the GTEx v8 gene median TPM matrix from the public adult-gtex bucket, selecting the two genes by symbol. The following are tissue medians, in TPM.

| Tissue | SLC5A2 | SLC5A1 |
|---|---:|---:|
| Kidney cortex | 36.0052 | 0.208525 |
| Kidney medulla | 25.3299 | 0.449648 |
| Left ventricle | 0.0226988 | 45.4234 |
| Atrial appendage | 0.0401136 | 24.0102 |
| Terminal ileum | 0.740274 | 97.9083 |
| Liver | 0.0939777 | 1.04292 |
| Lung | 0.672239 | 1.2947 |

These bulk measurements strongly favor kidney over heart for SLC5A2. They cannot assign expression to individual cells or demonstrate protein abundance. SLC5A1 is a useful paralog comparison and has a very different pattern.

I also matched sample titles in GEO GSE116250 to columns of its supplementary RPKM matrix. The match contained 64 unique samples. All were labeled left ventricle. Groups were non-failing (NF, 14), dilated cardiomyopathy (DCM, 37) and ischemic cardiomyopathy (ICM, 13). These are disease labels, and individual ejection fractions were not used.

SLC5A2 median RPKM was 0 in NF, 0.0253 in DCM and 0.0284 in ICM. Zero counts were 10, 14 and 3 respectively. An ordinary linear model of log2(RPKM + 1), with age, sex and group and HC3 robust uncertainty, gave DCM versus NF 0.0954 (95% CI 0.0359 to 0.1548) and ICM versus NF 0.0732 (−0.0067 to 0.1532). As checks, NPPA and NPPB had much larger positive group coefficients, while SLC5A1 had negative coefficients. This is a small absolute SLC5A2 signal near the detection floor. Bulk cell composition, RNA quality, treatment, sampling and unmeasured clinical differences could explain it. No correction for testing multiple genes was applied. The result is an association and provides no proof of functional cardiomyocyte SGLT2.

### Human genetics

I used the harmonised summary-statistics file for GCST009541, a broad heart-failure phenotype, and the GRCh38 SLC5A2 interval from Ensembl. I decompressed the file in byte-range chunks, read the harmonised chromosome and position, and retained the entire chromosome 16 interval before reaching chromosome 17. The analysis is of reported variants, with no imputation of missing variants or independent LD estimation.

Within chr16:31483002–31490860 there were eight reported variants. The smallest P was 0.06768 at rs3813008 (effect A, other G, beta −0.0205, SE 0.0112). rs9934336 had beta 0.0139, SE 0.0088, P 0.1157 for A versus G. Expanding by 50 kb on each side gave 211 variants, minimum P 0.003754. Neither window contained a P below 5 × 10⁻⁸. The expanded-window minimum also exceeded the simple Bonferroni threshold 0.00023697. This window is a sensitivity check, not a fine-mapped causal locus.

This is limited negative association evidence. The phenotype includes heart failure generally and cannot resolve HFrEF specifically. The file has limited coverage of the gene, and nearby variants need not affect SLC5A2. No valid cis-expression instrument, functional loss-of-function outcome analysis, or colocalization was established. Ensembl's regional records include predicted coding and splice changes, but consequence labels alone do not establish a functional effect or association with HFrEF. The data do not exclude a modest effect or a kidney-mediated effect.

### Mechanistic interpretation

The renal enrichment is compatible with an effect through proximal tubular glucose and sodium handling. Reduced transport could alter urinary glucose and sodium handling, distal sodium delivery and fluid balance, with possible consequences for cardiac loading. Changes in systemic metabolism and renal signaling could also contribute. These are mechanistic hypotheses consistent with the tissue pattern. The analyses did not measure transport, volume, renal feedback or cardiac function after perturbation. Low ventricular RNA argues against assuming a major direct myocardial SGLT2 mechanism. Demonstrating it would require cell-resolved protein and functional transport evidence with specificity controls.

The evidence for disease involvement is therefore association plus organ-level plausibility. A well-powered HFrEF-specific genetic analysis with functional variant validation, or a controlled target perturbation with cardiac and renal readouts, would materially strengthen it. A drug's clinical outcome effect is a separate question. No clinical trial outcome data were analyzed here, and even a randomized drug effect alone would not identify the responsible organ or prove mediation by SGLT2.

## Target–drug

### Identity, pocket and state

I compared the canonical stereochemical InChIKey calculated from the RCSB LE6 chemical component with the PubChem dapagliflozin identity record. Both gave JVHXJTBJCFBINQ-ADAARDCZSA-N. In PDB 8HEZ, chain A is SGLT2 and LE6 is the ligand. The model was reconstructed by electron microscopy with reported resolution 2.8 Å. The pocket spans the sugar site and adjacent hydrophobic vestibule. The sugar portion lies among polar residues in the transmembrane core and the aryl extension points toward the extracellular side.

For a geometric state check I oriented the membrane axis from transmembrane helix endpoints, checking the sign against extracellular glycan and cytoplasmic loop positions. I removed ligand atoms for a coarse solvent-accessibility calculation. A 0.75 Å grid, 1.7 Å protein exclusion radius and flood filling showed that a 1.0 Å probe could reach ligand positions from the extracellular boundary within 4 Å, with no such points from the cytoplasmic boundary. The test supports an outward-accessible, intracellularly closed arrangement, consistent with an outward-open inhibitor-bound state. Larger probes were more sensitive to the rigid grid and exclusion radius. This is a static model and does not measure the transition pathway or conformational populations.

### Contacts and map check

Minimum heavy-atom distances below come from the deposited model. Polar pairs are geometrically compatible contacts, with hydrogen positions and protonation unresolved.

| Ligand atom | SGLT2 atom | Distance Å |
|---|---|---:|
| O5 | Asn75 ND2 | 2.80 |
| O5 | His80 NE2 | 2.87 |
| O5 | Glu99 OE2 | 3.05 |
| O5 | Lys321 NZ | 3.14 |
| O4 | Ser287 OG | 2.68 |
| O4 | Trp291 NE1 | 3.24 |
| O3 | Phe98 O | 3.31 |
| O3 | Trp291 NE1 | 3.36 |
| O3 | Lys321 NZ | 3.30 |
| O2 | Gln457 NE2 | 3.36 |
| O6 | Gln457 OE1 | 2.64 |
| O1 | Thr87 OG1 | 3.45 |

Other residues within 4 Å of any ligand heavy atom include Gly79, Gly83, Leu84, Val95, Ala102, Val157, Val286, Tyr290, Phe453, Asp454 and Tyr526. The complete contact list is printed by contacts.py.

I checked the model against the public EMD-34705 map. In a 3 Å ligand mask, 707 map voxels were compared with simple Gaussian densities of protein and ligand atoms. Adding ligand density to a linear protein-density fit reduced squared residual error by 46.3%. Correlation of the protein-fit residual with ligand density was 0.550. A registration check on protein-near voxels gave correlation 0.587. Two hundred random ligand rotations around its center gave residual correlations up to 0.297, but all rotations clashed with protein, so these are weak controls. The mask was defined around the fitted ligand and the same map informed the model. This check supports local density consistency, with no independent half-map validation or estimate of binding affinity. Atomic contact assignments inherit model uncertainty.

### SGLT1 selectivity

I globally aligned UniProt P31639 and P13866 using BLOSUM62 with gap opening −10 and extension −0.5. Most SGLT2 contact residues aligned to identical SGLT1 residues. Differences include Val95/Ile98, Val157/Ala160, Val286/Leu286 and Ser287/Thr287, in SGLT2/SGLT1 numbering. The polar residues Asn75/Asn78, His80/His83, Glu99/Glu102, Lys321/Lys321 and Gln457/Gln457 are conserved.

As a structural control I aligned the corresponding pocket C-alpha atoms in SGLT1 model 7WMV to 8HEZ. Local RMSD was 0.697 Å. Transferring the ligand into this aligned frame and comparing only protein atoms gave a nearest protein distance of 2.46 Å and no ligand atoms within 2 Å of protein. This simple rigid comparison does not show a steric exclusion from SGLT1. Side-chain differences could affect affinity, hydration or kinetics, but the comparison cannot quantify them. A matched human SGLT1/SGLT2 concentration–response or binding experiment with substrate conditions and controls is missing. No selectivity ratio is inferred.

The SGLT2 link reaches direct structural measurement with local map convergence. It does not by itself establish functional inhibition potency, selectivity or engagement in a patient.

## Reproduction

Scripts and intermediate data are in /app/analysis. geo_analysis.py analyzes GSE116250_rpkm.txt.gz and its series matrix metadata. tissue_genetics.py uses the GTEx matrix and Ensembl regional variation endpoint. region.py extracts the GWAS regional rows from downloaded chunks. contacts.py, align.py, selectivity.py, state.py and density.py implement the structural checks. acquire.py retrieves inputs and uses HTTP byte ranges to reconstruct the leading GWAS blocks if the regional table is absent. The downloaded genome-wide blocks were discarded after regional extraction. The regional table is hf_region.tsv.

Public data sources

- GTEx v8 https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz
- GEO https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/
- GWAS summary data https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/harmonised/
- Ensembl https://rest.ensembl.org/lookup/symbol/homo_sapiens/SLC5A2 and regional variation API
- RCSB https://files.rcsb.org/download/8HEZ.cif and https://files.rcsb.org/download/7WMV.cif
- Map https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-34705/map/emd_34705.map.gz
- UniProt https://rest.uniprot.org/uniprotkb/P31639.json and https://rest.uniprot.org/uniprotkb/P13866.json
- Chemical identity https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/dapagliflozin/property/InChIKey/JSON and https://files.rcsb.org/ligands/download/LE6.cif
