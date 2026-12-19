# HIF-2A in renal cancer

## Verdict

**Disease to target.** The strongest model-specific evidence here is a controlled, partial genetic rescue in 786-O. It supports a functional contribution of HIF-2A to the growth-associated phenotype under THOC2 or ALYREF perturbation. A498 also shows a strong response to those upstream perturbations, but the workbook does not provide the corresponding HIF-2A rescue in A498. Its HIF-2A-specific growth dependence remains less well resolved. These results do not establish universal ccRCC dependence or demonstrate that HIF-2A loss alone is sufficient to suppress growth.

**Target to drug.** The crystal coordinates directly place belzutifan in the PAS-B pocket of a mouse HIF-2A construct. The contacting residues examined match human EPAS1. This is direct physical evidence for the mouse construct and strong structural support for transfer to human HIF-2A. The selected structure does not directly measure binding to the human protein. A human HIF-2A complex or controlled purified-human-protein binding measurement would close that gap. No human affinity or cellular occupancy is inferred from distances.

## Growth evidence

Workbook A, Figure 1J, contains three values per group. Relative to sgCtrl, the mean readouts for THOC2 sg1 and sg2 were 0.300 and 0.273 in 786-O, 0.272 and 0.314 in A498, and 0.944 and 0.965 in HKC8. ALYREF sg1 and sg2 gave 0.559 and 0.549 in 786-O, 0.393 and 0.333 in A498, and 0.815 and 0.771 in HKC8. These are upstream gene perturbations and cannot by themselves identify HIF-2A as the mediator.

Figure 1L compares 786-O empty vector with HIF-2A WT expression. Mean readouts for sgCtrl were 1.000 and 1.013, respectively. For THOC2 sg1 they were 0.157 and 0.337, for sg2 0.200 and 0.370. For ALYREF sg1 they were 0.187 and 0.350, for sg2 0.193 and 0.347. The empty-vector and sgCtrl comparisons help distinguish rescue from a general increase in the baseline. Rescue is incomplete and overexpression can bypass other defects. Grade 786-O as perturbation with controls and causal evidence for a contribution in this context, with incomplete specificity. Grade A498 as upstream perturbation evidence, with HIF-2A-specific attribution still a prediction. Direct EPAS1 loss with independent guides and an editing-resistant rescue, measured alongside growth in each line, would strengthen the dependence claim.

Figure 3H and 3I also compare EV, SOCS3, SOCS3 plus GFP, and SOCS3 plus HIF-2A. The respective means are 1.000, 0.422, 0.373, 0.780 and 1.001, 0.412, 0.428, 0.815. The GFP control supports specificity of the rescue. The numerical sheet does not identify the model in these rows, so these observations are not assigned to an additional cell line.

## Drug response and controls

Workbook B, Fig S2B, gives normoxic DMSO and belzutifan group means for NDRG1 of 1.002 and 0.190, GLUT1 of 1.028 and 0.238, VEGF of 1.003 and 0.381, and cyclin D1 of 1.005 and 0.280. PT2399 provides a pharmacological comparator for several readouts. HIF2a transcript means are 1.004 and 1.854, illustrating that transcript abundance is distinct from downstream activity. These measurements support pathway response, with no physical binding readout. The workbook includes T-cell experiments, so these values are not ccRCC growth measurements. Fig S7B includes G323E and WT baseline groups, with three donor rows. Mean control and drug values are 70.142 and 70.433 for G323E and 72.775 and 72.025 for WT. These baseline observations alone cannot establish a resistance shift.

## Structural evidence

PDB 7W80 is an X-ray structure at 2.754 Å resolution. Its chemical component 72Q is named belzutifan in the coordinate metadata. The entity source fields identify Mus musculus for both protein chains. Chain B is annotated EPAS1, with reference P97481. The human reference is UniProt Q99814. Using heavy-atom distances in the deposited coordinates, the nearest chain B atom is 2.93 Å from the ligand, versus 7.14 Å for chain A. Examples of residues within 4 Å are His248 (3.08 Å), Met252 (3.10 Å), Tyr281 (3.19 Å), His293 (2.93 Å), Gly323 (3.51 Å), and Asn341 (3.20 Å). These labels are mapped to human sequence positions by alignment of observed chain residues. All residues within the cutoff matched the human sequence in this alignment. Contacts establish proximity in the deposited model. They do not measure affinity, occupancy in cells, or the effect of a mutation. The direct structural observation and the human sequence comparison converge on a plausible conserved binding site, with species transfer remaining an inference.

## Reproduction

Run from /app. Inputs and scripts are under analysis.

- Workbook A and B were downloaded from the two supplied CloudFront URLs as analysis/A.xlsx and analysis/B.xlsx.
- `python analysis/values.py` prints group means and ratios, saved in analysis/values.txt. The script selects three adjacent values per group in Figure 1, Figure 3 and Fig S2B. Ratios are ratios of arithmetic means. Missing values in some comparator groups propagate to NaN. Fig S7B means use the three donor rows. Replicate independence is not established, so no inferential p values are reported.
- Coordinates were downloaded from https://files.rcsb.org/download/7W80.cif and the sequence from https://rest.uniprot.org/uniprotkb/Q99814.fasta.
- `python analysis/structure.py` aligns observed protein residues to human EPAS1 using a global pairwise alignment and calculates all ligand–protein heavy-atom Euclidean distances. Output is saved in analysis/structure.txt. The 4 Å cutoff is descriptive. Resolution and species are read from the mmCIF fields _refine.ls_d_res_high and _entity_src_gen.pdbx_gene_src_scientific_name.

No source-paper conclusions or figures were used. Workbook panel identifiers and group labels are retained where available. Endpoint and model labels absent from the numeric sheets limit interpretation.

For the structure metadata, run `python analysis/metadata.py` (output in analysis/metadata.txt).
