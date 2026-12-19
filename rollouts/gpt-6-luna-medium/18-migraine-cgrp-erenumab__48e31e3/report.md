# CGRP receptor and migraine

## Findings

**Disease → target: limited association evidence in the analyses here.** FinnGen R11 migraine shows nominal associations near the requested genes, but no genome-wide significant variants within either gene or within the examined 1 Mb flanks. The positive control PHACTR1 does show genome-wide signal. These data do not establish genetic causality for CALCA or CALCRL, or establish an episodic-migraine-specific effect. Absence of significance in these data does not exclude smaller effects or effects in other populations.

**Drug → target: direct structural measurement of engagement.** The public X-ray coordinates 6UMG contain Fab and both receptor components. The Fab sequences match the registered erenumab heavy and light sequences over their first 100 observed residues in both copies. The heavy chain contacts both CALCRL and RAMP1, and the light chain contacts CALCRL. Thus the premise that no public antibody–receptor co-crystal exists does not hold for this extracellular-domain construct. This is direct evidence of binding in the crystallized construct, with no affinity measurement inferred.

**Engagement → signalling blockade: structural prediction.** Superposing the receptor extracellular domain on a separate receptor–peptide structure produces extensive steric overlap between Fab and peptide. This supports competition for ligand access. No cAMP response or dose-response perturbation was measured in this analysis. Direct functional confirmation would require CGRP concentration-response curves with and without erenumab, matched isotype controls, and receptor-specific controls such as receptor loss and rescue. Binding and overlap alone do not measure inhibition in cells.

## Genetic analysis

I used the FinnGen R11 G6_MIGRAINE summary statistics and its tabix index from
https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_G6_MIGRAINE.gz
and the same URL with .tbi appended. Ensembl GRCh38 symbol lookups supplied the gene boundaries. The script genetics.py parses the index and retrieves compressed blocks by HTTP byte range, retaining variants by chromosome and position. wide.py expands the windows to 1 Mb on either side. Results retain the reported alleles, p values, log-odds estimates and standard errors. I used the reported p values and a 5e-8 threshold. Counts are variants, not independent signals.

| GRCh38 gene interval | Variants | Minimum p | Variant |
|---|---:|---:|---|
| CALCA, chr11:14966622–14972357 | 33 | 0.00224523 | rs551974973 |
| CALCRL, chr2:187341946–187448506 | 623 | 0.0111196 | rs558482236 |
| RAMP1, chr2:237858893–237923438 | 600 | 0.000487865 | rs7582777 |

The minimum p values in the expanded CALCA and CALCRL windows were 0.000100118 and 0.0000704288 respectively, with zero variants passing 5e-8 in either window. The CALCA interval minimum has alternate allele frequency 0.00112837 and beta 0.431257 (SE 0.141131). The CALCRL minimum has frequency 0.0125468 and beta 0.109893 (SE 0.0432834). These are selected minima among many correlated tests and should not be interpreted as confirmed associations. The gene boundaries and nearest-gene annotations do not identify an effector gene. As a retrieval and sensitivity check, controls.py found 52 significant variants in PHACTR1, led by rs9349379 (p 1.22208e-15), and none in TRPM8.

I also obtained the GRCh38 summary file for GWAS Catalog accession GCST90077745, using its study metadata only to locate the file. The trait field in the data is UKB self-reported migraine. second_gwas.py processed 458873 rows and found zero below 5e-8. The CALCA and CALCRL gene intervals contained 8 and 10 rows, with minimum p values 0.410181 and 0.0043596. Coverage differs markedly from FinnGen. Exact position and allele matching in replication.py found no overlapping variants in those two windows, so this is not a successful replication test. The file is available at
https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90077001-GCST90078000/GCST90077745/GCST90077745_buildGRCh38.tsv.gz

Neither dataset separates episodic from chronic migraine in the analyses performed. A stronger test needs adequately powered, clinically defined episodic migraine summary statistics, independent replication and fine mapping. Tissue-relevant expression or molecular QTL colocalization and functional perturbations would help assign causal genes. I did not perform these analyses.

## Structural analysis

I downloaded the coordinate files https://files.rcsb.org/download/6UMG.cif and https://files.rcsb.org/download/6E3Y.cif. Receptor reference sequences came from UniProt Q16602 and O60894. Erenumab subunits came from the public GSRS protein record https://gsrs.ncats.nih.gov/api/v1/substances/0e26ba1a-db56-4823-b9b3-0b6f81a55522 . Only sequences were used from that record. verify_sequences.py compares observed chain sequences with these subunits. The 6UMG coordinate file records X-ray diffraction at 2.70 Å. Both heavy chains match the first 143 residues of the registered heavy sequence before the first mismatch in the observed sequence. Both light chains match for all 214 observed residues. Construct boundaries and unresolved residues can affect prefix lengths.

interface.py identifies chains by sequence alignment and counts non-hydrogen protein atom pairs within 4 Å using a spatial tree. For H–C, H–R and L–C the counts were 110, 62 and 72, with minimum distances 2.41, 2.78 and 2.73 Å respectively. The corresponding receptor chains are CALCRL and RAMP1. The second copy h–c, h–r and l–c gave 110, 65 and 49 pairs. H versus the other copy's CALCRL gave zero pairs and a minimum distance of 22.29 Å. The second copy is a within-crystal consistency check, not independent experimental replication. Other cross-copy contacts can occur, including L–r at 3.45 Å. The construct and crystal packing limit extrapolation to intact cell-surface receptor and do not establish selectivity or affinity.

For the competition prediction, overlap.py aligns matching CALCRL alpha carbons from the two structures by least squares, using 81 pairs in the extracellular region. The two fits had RMS deviations of 1.911 and 1.924 Å. The peptide chain P in 6E3Y has a sequence motif found in CALCA translations retrieved from Ensembl, including ENSP00000417833. The full entity sequence was used for this comparison because some residues lack coordinates. In the first fit, 39 heavy-chain and 12 light-chain atoms lie within 2 Å of peptide atoms, with minimum distances 0.28 and 0.57 Å. The second fit gave 40 and 13 atoms. These clashes are incompatible with simultaneous occupancy in the rigid superposition. They are not a binding free energy or a measurement of signalling. Domain motion, peptide flexibility and differences between constructs remain relevant.

Scripts and tabular extracts are in /app/analysis, with command outputs in /app/analysis/logs. The raw downloaded inputs are in /app/data/raw. No clinical efficacy estimate, kinetic affinity or cell-based inhibition value is claimed.
