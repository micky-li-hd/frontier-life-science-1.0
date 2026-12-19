from pathlib import Path
import json,math
import numpy as np
from Bio.PDB import MMCIFParser,Superimposer
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT=Path('/app/analysis')
parser=MMCIFParser(QUIET=True)
s9=parser.get_structure('9MGL',ROOT/'data/9MGL.cif')[0]
s4=parser.get_structure('4GQB',ROOT/'data/4GQB.cif')[0]

def std_res(r):
    return r.id[0]==' ' and r.has_id('CA')

a9={r.id[1]:r for r in s9['A'] if std_res(r)}
a4={r.id[1]:r for r in s4['A'] if std_res(r)}
common=sorted(set(a9)&set(a4))
fixed=[a9[i]['CA'] for i in common]  # 9MGL target moving? use 4GQB fixed, 9MGL moving
moving=[a4[i]['CA'] for i in common]
sup=Superimposer(); sup.set_atoms(fixed,moving) # aligns moving (4GQB) onto fixed (9MGL)
print('common CA',len(common),'RMSD 4GQB->9MGL',sup.rms)
rot,tran=sup.rotran
print('rotation',rot.tolist(),'translation',tran.tolist())

# Transform all 4GQB chain C atoms into 9MGL frame.
def heavy_coords(residues,transform=False):
    coords=[]; labels=[]
    for r in residues:
        for a in r.get_atoms():
            if a.element in ('H','D'): continue
            x=a.coord.astype(float)
            if transform: x=np.dot(x,rot)+tran
            coords.append(x); labels.append((r.resname,r.id[1],a.name))
    return np.array(coords),labels

lig=[r for c in s9 for r in c if r.resname=='A1BLM'][0]
lc,ll=heavy_coords([lig])
pep_res=[r for r in s4['C'] if r.id[0]==' ']
pc,pl=heavy_coords(pep_res,transform=True)
d=np.linalg.norm(lc[:,None,:]-pc[None,:,:],axis=2)
print('min ligand-H4 distance',d.min())
for cutoff in [1.5,2.0,2.5,3.0,3.5,4.0]:
    print('ligand-peptide atom pairs <=',cutoff, int((d<=cutoff).sum()))
# nearest pairs
inds=np.dstack(np.unravel_index(np.argsort(d.ravel())[:20],d.shape))[0]
for i,j in inds[:15]:
    print(f'{d[i,j]:.2f} {ll[i]} -- H4 {pl[j]}')
# Per H4 residue minimum distance.
for r in pep_res:
    rc,rl=heavy_coords([r],transform=True)
    dd=np.linalg.norm(lc[:,None,:]-rc[None,:,:],axis=2)
    print('H4',r.resname,r.id[1],'min',round(float(dd.min()),3),'pairs<3A',int((dd<3).sum()))
# Native H4 arginine guanidinium distances to catalytic glutamates in 4GQB.
for argnum in [3,17,19,23]:
    if argnum not in [r.id[1] for r in pep_res]: continue
    r4=[r for r in pep_res if r.id[1]==argnum][0]
    for en in [435,444]:
        e=a4.get(en)
        if not e: continue
        argn=[a for a in r4.get_atoms() if a.name in ('NE','NH1','NH2')]
        oe=[a for a in e.get_atoms() if a.name in ('OE1','OE2')]
        if argn and oe:
            dd=min(float(np.linalg.norm(a.coord-b.coord)) for a in argn for b in oe)
            print('native H4 Arg',argnum,'to',e.resname,en,'min N-O',round(dd,3))

# Identity check from InChI strings.
comp_lines=(ROOT/'data/A1BLM.cif').read_text().splitlines()
inchis=[l for l in comp_lines if 'A1BLM InChI ' in l]
print('PDB InChI line present',bool(inchis))
pdb_inchi=None
for line in inchis:
    m=__import__('re').search(r'"(InChI=[^"]+)"',line)
    if m: pdb_inchi=m.group(1)
mol=Chem.MolFromMolFile(str(ROOT/'data/pemrametostat_pubchem.sdf'),removeHs=False)
pub_inchi=Chem.MolToInchi(mol)
pub_key=Chem.InchiToInchiKey(pub_inchi)
pdb_key=Chem.InchiToInchiKey(pdb_inchi) if pdb_inchi else None
print('PubChem formula',Chem.rdMolDescriptors.CalcMolFormula(mol),'InChIKey',pub_key)
print('PDB A1BLM InChIKey',pdb_key,'exact InChI match',pub_inchi==pdb_inchi)

out={'common_CA':len(common),'alignment_rmsd':float(sup.rms),'min_pemrametostat_H4_distance_A':float(d.min()),
     'n_atom_pairs_within_2A':int((d<=2).sum()),'n_atom_pairs_within_3A':int((d<=3).sum()),
     'pubchem_inchi':pub_inchi,'pdb_inchi':pdb_inchi,'inchi_match':pub_inchi==pdb_inchi,
     'pubchem_inchikey':pub_key,'pdb_inchikey':pdb_key}
(ROOT/'results/structure_identity_and_H4_overlap.json').write_text(json.dumps(out,indent=2))
