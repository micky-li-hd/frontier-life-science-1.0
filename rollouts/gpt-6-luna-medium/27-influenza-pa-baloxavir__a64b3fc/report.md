# Compound identity audit

## Scope and source

The public PubChem PUG REST structure downloads were retrieved as 2D SDF records. Only the molecular records were used as inputs. No supplied descriptor values or published interpretations were used.

- Baloxavir: https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baloxavir/SDF?record_type=2d — record 124081876
- Baloxavir marboxil: https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/baloxavir%20marboxil/SDF?record_type=2d — record 124081896

The downloaded files are in `analysis/`. Their SHA-256 hashes are recorded in `analysis/results.json`.

## Structural comparison

The records encode distinct covalent structures. Baloxavir has a hydroxyl group on the heterocyclic scaffold. In baloxavir marboxil, the corresponding oxygen is bonded to a methylene group in an O–CH₂–O–C(=O)–O–CH₃ substituent. Relative to baloxavir, the net formula increment is C₃H₄O₃.

An element- and bond-order-sensitive RDKit substructure search with chirality enabled found one mapping of the entire baloxavir graph into the marboxil graph. The six additional heavy atoms are three carbons and three oxygens. One single bond connects the added atoms to the mapped scaffold, between the scaffold oxygen and the methylene carbon. Both records have two assigned stereocenters, R and S in the RDKit assignments.

## Recalculated descriptors

| Descriptor | Baloxavir | Baloxavir marboxil |
|---|---:|---:|
| Formula | C24H19F2N3O4S | C27H23F2N3O7S |
| Average molecular mass (g/mol) | 483.496 | 571.558 |
| Monoisotopic mass (Da) | 483.106434 | 571.122478 |
| Crippen logP estimate | 2.978 | 3.391 |
| Topological polar surface area (Å²) | 75.01 | 99.54 |
| H-bond donors | 1 | 0 |
| H-bond acceptors | 7 | 10 |
| Rotatable bonds | 1 | 4 |
| Rings | 6 | 6 |
| Formal charge | 0 | 0 |

Canonical isomeric SMILES generated from the records

- Baloxavir `O=C1c2c(O)c(=O)ccn2N([C@@H]2c3ccccc3SCc3c2ccc(F)c3F)[C@@H]2COCCN12`
- Baloxavir marboxil `COC(=O)OCOc1c2n(ccc1=O)N([C@@H]1c3ccccc3SCc3c1ccc(F)c3F)[C@@H]1COCCN1C2=O`

## Reproduction and limitations

Run `python analysis/audit.py` from /app with RDKit installed. The recorded run used RDKit 2024.09.6. The script reads the local SDF files and calculates descriptors and the graph mapping. Atom indices in its output are zero-based RDKit indices. LogP is a calculated estimate. Descriptor definitions can vary between software packages.

The audit establishes the structural relationship of the two name-resolved records. It does not independently establish the provenance of the name assignments or demonstrate a chemical conversion. No experimental or biological claims are assessed.
