#!/usr/bin/env python3
"""Sample EMD-9866 density at the C5U model and controls."""
import json
from pathlib import Path

import gemmi
import mrcfile
import numpy as np
from scipy.ndimage import map_coordinates

structure = gemmi.read_structure("data/raw/pdb_6JP5.cif")
model = structure[0]
with mrcfile.open("data/raw/emd_9866.map", mode="r", permissive=True) as mrc:
    data = np.asarray(mrc.data, dtype=np.float32)
    cella = np.array([mrc.header.cella.x, mrc.header.cella.y, mrc.header.cella.z], dtype=float)
    shape = np.array(data.shape[::-1], dtype=float)  # x,y,z
    voxel = cella / shape

ligand = []
protein = []
for chain in model:
    for residue in chain:
        is_amino = gemmi.find_tabulated_residue(residue.name).is_amino_acid()
        for atom in residue:
            xyz = [atom.pos.x, atom.pos.y, atom.pos.z]
            if residue.name == "C5U":
                ligand.append((atom.name, xyz))
            elif is_amino and chain.name == "A":
                protein.append((residue.seqid.num, residue.name, atom.name, xyz))

ligand_xyz = np.array([x[1] for x in ligand])
protein_xyz = np.array([x[3] for x in protein])
center = ligand_xyz.mean(axis=0)
# Atom coordinate ranges provide an alignment sanity check.
print("voxel", voxel, "map shape zyx", data.shape)
print("ligand center", center, "range", ligand_xyz.min(axis=0), ligand_xyz.max(axis=0))
print("protein range", protein_xyz.min(axis=0), protein_xyz.max(axis=0))


def sample(points):
    points = np.asarray(points, dtype=float)
    # MRC data axes are sections(z), rows(y), columns(x).
    coords = np.vstack([points[:, 2] / voxel[2], points[:, 1] / voxel[1], points[:, 0] / voxel[0]])
    return map_coordinates(data, coords, order=1, mode="constant", cval=np.nan)

lig_values = sample(ligand_xyz)
prot_values = sample(protein_xyz)
# Pocket protein atoms within 6 A of any ligand atom.
from scipy.spatial import cKDTree
tree = cKDTree(ligand_xyz)
dist, _ = tree.query(protein_xyz, k=1)
pocket_values = prot_values[dist <= 6.0]
# Local random background in a 24 A cube around the ligand center.
rng = np.random.default_rng(20261218)
random_points = center + rng.uniform(-12, 12, size=(20000, 3))
random_values = sample(random_points)
# Distal protein atoms sample the whole transmembrane model.
rng2 = np.random.default_rng(42)
distal_idx = rng2.choice(len(protein_xyz), size=min(5000, len(protein_xyz)), replace=False)
distal_values = prot_values[distal_idx]
finite = data[np.isfinite(data)]
percentile_values = [float((finite <= value).mean() * 100) for value in lig_values]

summary = {
    "map": "EMD-9866",
    "pdb": "6JP5",
    "voxel_size_A": voxel.tolist(),
    "map_voxel_count": int(data.size),
    "map_global_min": float(np.nanmin(data)),
    "map_global_max": float(np.nanmax(data)),
    "map_global_mean": float(np.nanmean(data)),
    "map_global_sd": float(np.nanstd(data)),
    "ligand_atom_count": len(lig_values),
    "ligand_density_mean": float(np.nanmean(lig_values)),
    "ligand_density_median": float(np.nanmedian(lig_values)),
    "ligand_density_min": float(np.nanmin(lig_values)),
    "ligand_density_max": float(np.nanmax(lig_values)),
    "ligand_density_percentiles_in_global_map_median": float(np.median(percentile_values)),
    "pocket_protein_atoms_within_6A": int(len(pocket_values)),
    "pocket_protein_density_median": float(np.nanmedian(pocket_values)),
    "sampled_protein_density_median": float(np.nanmedian(distal_values)),
    "random_local_background_median": float(np.nanmedian(random_values)),
    "random_local_background_mean": float(np.nanmean(random_values)),
    "ligand_to_local_background_median_ratio": float(np.nanmedian(lig_values) / np.nanmedian(random_values)),
}
Path("analysis/tables/ligand_density_summary.json").write_text(json.dumps(summary, indent=2))
np.savetxt("analysis/tables/ligand_atom_density.tsv",
           np.column_stack([[x[0] for x in ligand], lig_values, percentile_values]),
           delimiter="\t", fmt="%s", header="atom\tdensity\tglobal_percentile", comments="")
print(json.dumps(summary, indent=2))
for (name, xyz), value, pct in zip(ligand, lig_values, percentile_values):
    print(name, round(float(value), 6), round(pct, 2))
