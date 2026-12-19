import csv
import json
import os
from Bio.PDB import PDBParser, NeighborSearch

parser = PDBParser(QUIET=True)
specs = [("5YLU", "HKT", 1101, 4.5), ("5YLV", "8WX", 1101, 4.5), ("6JXH", "K", None, 5.0)]
rows = []
for pdb_id, ligand_name, ligand_resseq, cutoff in specs:
    structure = parser.get_structure(pdb_id, f"data/pdb/{pdb_id}.pdb")
    model = structure[0]
    protein_atoms = [atom for residue in model.get_residues() if residue.id[0] == " " for atom in residue.get_atoms()]
    search = NeighborSearch(protein_atoms)
    ligands = []
    for residue in model.get_residues():
        if residue.id[0].startswith("H_") and residue.get_resname() == ligand_name:
            if ligand_resseq is None or residue.id[1] == ligand_resseq:
                ligands.append(residue)
    print("\n###", pdb_id, ligand_name, "ligands", [(r.id, r.get_parent().id) for r in ligands])
    for ligand in ligands:
        nearby = {}
        for atom in ligand.get_atoms():
            for protein_atom in search.search(atom.coord, cutoff, "A"):
                residue = protein_atom.get_parent()
                key = (residue.get_parent().id, residue.id[1], residue.id[2], residue.get_resname())
                distance = atom - protein_atom
                if key not in nearby or distance < nearby[key]:
                    nearby[key] = distance
        chain = ligand.get_parent().id
        print("ligand", chain, ligand.id, "contacts", len(nearby))
        for (res_chain, resseq, icode, resname), distance in sorted(nearby.items(), key=lambda item: item[1]):
            row = {"pdb": pdb_id, "ligand": ligand_name, "ligand_chain": chain,
                   "ligand_resseq": ligand.id[1], "protein_chain": res_chain,
                   "resseq": resseq, "icode": icode, "resname": resname,
                   "min_distance_A": round(float(distance), 3)}
            rows.append(row)
            print(f"{res_chain} {resname}{resseq}{icode} {distance:.2f}")
with open("analysis/results/pdb_ligand_contacts.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
