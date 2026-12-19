# KLKB1, hereditary angioedema and lanadelumab

## Summary

The drug–target link has direct structural support for binding to the human KLKB1 catalytic domain. The structure supports steric blockade of the catalytic cleft. Quantitative enzyme inhibition and selectivity ratios were not established here. The disease–target link has convergent pathway-level support, but the observations examined do not isolate KLKB1 as a causal HAE gene or establish its necessity in patients. Related proteases participate in the same molecular system.

## Human variation and the cascade

I retrieved ClinVar records by gene through NCBI ESearch and ESummary, retaining variant titles, molecular consequences and submitted trait names. I did not use clinical significance classifications. The script is `analysis/genetics.py` and the extracted records are in `analysis/tables/genetics.json`. I counted records with at least one trait name containing “angioedema”, case insensitively.

| Gene | Retrieved records | Angioedema-labelled records |
|---|---:|---:|
| KLKB1 | 389 | 0 |
| SERPING1 | 942 | 374 |
| F12 | 346 | 57 |
| KNG1 | 204 | 5 |

These are database record counts, not case counts or an association test. Records can contain multiple traits, gene searches can include overlapping loci, and submission practices differ. Examples include SERPING1 c.816_817del (p.Asn272fs), labelled HAE types I and II, F12 c.983C>A (p.Thr328Lys), and KNG1 c.1136T>A (p.Met379Lys). KLKB1 c.204_207del (p.Ile68fs) is labelled inherited prekallikrein deficiency. The data do not establish penetrance or clinical effects from these labels alone. The absence of a matching label cannot exclude KLKB1 involvement.

For a structural comparison, I measured heavy-atom contacts in PDB 7QOX and 7QOT between the protease heavy-chain construct and the KNG1 light-chain fragment. At a 5 Å cutoff, chain A against C has 84 protease atoms and 19 residues in contact for 7QOX, and 143 atoms and 41 residues for 7QOT. The respective minimum distances are 2.87 and 2.34 Å. The first construct contains plasma kallikrein heavy chain and the second factor XIa heavy chain. These are observed fragment interfaces. They show that kininogen recognition is not exclusive to KLKB1. Neither structure measures cleavage or bradykinin production. The KNG1 reference sequence contains RPPGFSPFR starting at residue 381, immediately downstream of the region containing the recorded Met379 variant. This positional observation does not establish the variant's functional effect.

The variation and structural observations are consistent with a contact-system hypothesis involving regulation, protease activation and kininogen processing. They do not independently demonstrate the sequence of catalytic reactions or distinguish KLKB1 necessity from effects of upstream or parallel proteases. The disease link is **convergence of labelled human variation and direct molecular contacts**, with causal specificity unresolved. Segregation or controlled functional measurements connecting KLKB1 perturbation to kinin release and HAE outcomes would strengthen it. Matched measurements of related proteases and rescue would help distinguish the specific contribution.

## Drug engagement and blockade

The NCATS GSRS lanadelumab substance record supplied heavy and light chain sequences. Local BLOSUM62 alignment to PDB 4OGY SEQRES gave 225 identical positions out of 225 aligned for chain H and 213 out of 213 for chain L. The target chain is mapped by PDB DBREF to human UniProt P03952 residues 391–631. The crystal structures 4OGY and 4OGX have reported resolutions of 2.10 and 2.40 Å. They use engineered catalytic-domain constructs and Fab fragments.

Using non-hydrogen protein atoms and a 5 Å cutoff, 4OGY chain A against H/L yielded 748 atom pairs, 83 residue pairs and 41 target residues. The H and L chains contributed 67 and 16 residue pairs respectively. The second 4OGY copy yielded 549 atom pairs and 30 target residues. 4OGX yielded 697 atom pairs and 39 target residues. These are related structural observations, not independent clinical replications. Target contacts include His434, Asp483, Asp572, Ser578 and residues around the cleft. In 4OGY A the nearest antibody atom to His434 is heavy-chain Arg105 at 3.26 Å, to Asp483 is Arg105 at 2.93 Å, and to Ser578 is heavy-chain Phe29 at 3.90 Å. Distances alone do not establish hydrogen bonds or energetic contributions.

To test steric occlusion, I aligned the KLKB1 chain in peptide-inhibitor complex 9VWT onto 4OGY A using sequence alignment and iterative C-alpha superposition with a 3 Å outlier cutoff. The final fit used 230 C-alpha pairs at 0.51 Å RMSD. Of 70 peptide heavy atoms, 36 lie within 2 Å of the Fab after transformation. This strong overlap supports incompatible simultaneous occupancy of the observed peptide pose and antibody pose. The peptide is an engineered inhibitor, so this is a structural proxy for substrate access. Direct competition kinetics and catalytic rates are needed to establish the kinetic mode and magnitude of blockade. Binding itself has **direct structural measurement** support.

## Selectivity

As a structural control I superposed catalytic domains from factor XI (1ZHM), factor XII (6B74), thrombin (1A3B) and factor X (1FAX) on KLKB1, using the same fitting procedure. Among mapped KLKB1 interface positions, identities were 27/41, 18/39, 23/38 and 20/36 respectively. These counts depend on sequence alignment and available coordinates. The homologs also overlap the fixed antibody pose after superposition, as expected for similar folds. Neither overlap nor residue differences measure affinity. The analysis supports a hypothesis of discrimination through interface chemistry, with **prediction** strength only. No matched binding constants or enzyme inhibition curves for the panel were measured or retrieved. Selectivity against these proteases therefore remains unestablished by this analysis. Matched active-enzyme inhibition and direct binding measurements with assay controls are missing.

## Reproducibility and limitations

`analysis/structure.py` calculates contact distances and structural fits. `analysis/compare.py` checks sequence identity, interface conservation, peptide overlap and heavy-chain contacts. Outputs are in `analysis/logs/` and contact tables in `analysis/tables/`. Inputs are in `analysis/raw/`. Source endpoints are https://files.rcsb.org/download/ for PDB coordinates, https://rest.uniprot.org/uniprotkb/ for reference sequences, https://gsrs.ncats.nih.gov/api/v1/substances/search for antibody sequences, and https://eutils.ncbi.nlm.nih.gov/entrez/eutils/ for ClinVar records.

The contact analysis uses the deposited asymmetric units and excludes hydrogens and non-protein residues. It does not estimate binding free energies. The structural comparison holds the antibody fixed and omits induced fit, solvent and glycosylation effects. The genetic summary is descriptive and subject to ascertainment bias. No patient-level segregation, perturbation, or outcome data were analyzed.
