from pathlib import Path
import json, math
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa

ROOT=Path('/app/analysis')
parser=MMCIFParser(QUIET=True)
structure=parser.get_structure('9MGL',ROOT/'data/9MGL.cif')
model=structure[0]
print('chains',[(c.id,len(list(c.get_residues()))) for c in model])
lig=None; mta=None
for chain in model:
    for res in chain:
        if res.resname=='A1BLM':
            print('A1BLM',chain.id,res.id,len(res))
            lig=res
        if res.resname=='MTA':
            print('MTA',chain.id,res.id,len(res))
            mta=res
assert lig is not None

def heavy_atoms(res):
    return [a for a in res.get_atoms() if a.element not in ('H','D')]

def coords(atoms):
    return np.array([a.coord for a in atoms],float)

lig_atoms=heavy_atoms(lig); lc=coords(lig_atoms)
rows=[]
for chain in model:
    for res in chain:
        if not is_aa(res,standard=True):
            continue
        rats=heavy_atoms(res)
        if not rats: continue
        rc=coords(rats)
        # matrix distances ligand x residue
        d=np.linalg.norm(lc[:,None,:]-rc[None,:,:],axis=2)
        j=np.unravel_index(np.argmin(d),d.shape)
        dmin=float(d[j])
        if dmin<=5.0:
            la=lig_atoms[j[0]]; pa=rats[j[1]]
            # any polar contacts N/O/S <=3.6 A between ligand and residue
            polar=[]
            for ai,a in enumerate(lig_atoms):
                if a.element not in ('N','O','S'): continue
                for bi,b in enumerate(rats):
                    if b.element not in ('N','O','S'): continue
                    dd=float(d[ai,bi])
                    if dd<=3.6:
                        polar.append((dd,a.name,b.name))
            polar=sorted(polar)
            rows.append(dict(chain=chain.id,resnum=res.id[1],icode=res.id[2],resname=res.resname,
                              min_distance=round(dmin,3),ligand_atom=la.name,protein_atom=pa.name,
                              n_atoms_within_4A=int((d<=4).sum()),n_contacts_4A=int((d<=4).sum()),
                              polar_contacts=[{'distance':round(x[0],3),'ligand_atom':x[1],'protein_atom':x[2]} for x in polar[:12]]))
rows.sort(key=lambda x:(x['chain'],x['resnum']))
(ROOT/'tables/9mgl_pemrametostat_contacts.json').write_text(json.dumps(rows,indent=2))
print('residues within 5A',len(rows))
for r in rows:
    pc='; '.join(f"{p['ligand_atom']}-{p['protein_atom']} {p['distance']:.2f}" for p in r['polar_contacts'][:4])
    print(f"{r['chain']} {r['resname']}{r['resnum']}: min {r['min_distance']:.2f} {r['ligand_atom']}-{r['protein_atom']}; contacts<=4A {r['n_contacts_4A']}; polar {pc}")

if mta is not None:
    mc=coords(heavy_atoms(mta))
    near=[]
    for chain in model:
        for res in chain:
            if not is_aa(res,standard=True): continue
            rats=heavy_atoms(res)
            if not rats: continue
            rc=coords(rats)
            d=np.linalg.norm(mc[:,None,:]-rc[None,:,:],axis=2)
            if d.min()<=4.0:
                near.append((chain.id,res.resname,res.id[1],round(float(d.min()),2)))
    print('MTA-near residues <=4A',near)

# ligand center and nearest MTA distance
if mta is not None:
    mc=coords(heavy_atoms(mta))
    d=np.linalg.norm(lc[:,None,:]-mc[None,:,:],axis=2)
    print('minimum pemrametostat-MTA heavy atom distance',float(d.min()))
