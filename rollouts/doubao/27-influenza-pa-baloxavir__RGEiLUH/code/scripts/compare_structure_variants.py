#!/usr/bin/env python3
"""Superpose PA-Nter structures and quantify BXA pose/contact changes."""
import csv, json, math
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'analysis/data'; RES=ROOT/'analysis/results'
parser=PDBParser(QUIET=True)
IDS=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']
structs={i:parser.get_structure(i,str(DATA/f'{i}.pdb'))[0] for i in IDS}

def is_aa(r): return r.id[0]==' ' and r.get_resname() in set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def heavy(r):
    out=[]
    for a in r.get_atoms():
        if a.element.strip().upper()=='H' or a.get_name().startswith('H'): continue
        out.append(a)
    return out

def chain_data(pdb,chain):
    c=structs[pdb][chain]
    residues={r.id[1]:r for r in c if is_aa(r)}
    ligs=[r for r in c if r.resname=='E4Z']
    metals=[r for r in c if r.resname=='MN']
    def metal_distance(lig):
        if not metals: return 1e9
        lc=np.array([a.coord for a in heavy(lig)])
        mc=np.array([a.coord for m in metals for a in heavy(m)])
        return np.linalg.norm(lc[:,None,:]-mc[None,:,:],axis=2).min()
    lig=min(ligs,key=metal_distance)
    return residues,lig

def ca_map(residues):
    return {p:r['CA'].coord for p,r in residues.items() if 'CA' in r}

def align(fixed_res, moving_res):
    fc=ca_map(fixed_res); mc=ca_map(moving_res)
    common=sorted(set(fc)&set(mc))
    fixed=np.array([fc[p] for p in common]); moving=np.array([mc[p] for p in common])
    sup=SVDSuperimposer(); sup.set(fixed,moving); sup.run(); rot,tran=sup.get_rotran()
    rmsd=float(np.sqrt(np.mean(np.sum((moving@rot+tran-fixed)**2,axis=1))))
    return rot,tran,rmsd,common

def ligand_coords(lig):
    return {a.get_name():a.coord for a in heavy(lig)}

def compare(label,wt_pdb,wt_chain,mut_pdb,mut_chain):
    wr,wl=chain_data(wt_pdb,wt_chain); mr,ml=chain_data(mut_pdb,mut_chain)
    rot,tran,ca_rmsd,common=align(wr,mr)
    wc=ligand_coords(wl); mc=ligand_coords(ml)
    names=sorted(set(wc)&set(mc))
    wmat=np.array([wc[n] for n in names]); mmat=np.array([mc[n] for n in names])
    mal=mmat@rot+tran
    disp=np.linalg.norm(mal-wmat,axis=1)
    # Pocket CA: fixed-structure residues with any atom within 10 A of BXA.
    watoms=[a for r in wr.values() for a in heavy(r)]
    wcoords=np.array([a.coord for a in watoms]); lcoords=np.array(list(wc.values()))
    d=np.linalg.norm(wcoords[:,None,:]-lcoords[None,:,:],axis=2)
    pocket_res=set()
    atom_index=0
    for p,r in wr.items():
        n=len(heavy(r))
        if d[atom_index:atom_index+n].min()<=10: pocket_res.add(p)
        atom_index+=n
    pocket_common=sorted(pocket_res&set(common))
    fc=ca_map(wr); mc=ca_map(mr)
    p_rmsd=float(np.sqrt(np.mean(np.sum(np.array([mc[p]@rot+tran-fc[p] for p in pocket_common])**2,axis=1))))
    out=dict(comparison=label,wt=f'{wt_pdb}:{wt_chain}',mutant=f'{mut_pdb}:{mut_chain}',
             common_CA=len(common),global_CA_RMSD_A=round(ca_rmsd,3),pocket_CA_RMSD_A=round(p_rmsd,3),
             ligand_heavy_atoms=len(names),ligand_RMSD_A=round(float(np.sqrt(np.mean(disp**2))),3),
             ligand_centroid_displacement_A=round(float(np.linalg.norm(mal.mean(axis=0)-wmat.mean(axis=0))),3),
             ligand_max_atom_displacement_A=round(float(disp.max()),3),
             max_displaced_atom=names[int(disp.argmax())])
    return out,rot,tran

pairs=[
 ('A_WT_vs_I38T_6FS','6FS6','A','6FS7','A'),
 ('A_WT_vs_I38T_7K','7K0W','A','7KAF','A'),
 ('A_WT_vs_I38T_8T','6FS6','A','8T5W','A'),
 ('A_WT_vs_A36V','6FS6','A','8T5V','A'),
 ('A_WT_vs_E119D','7K0W','A','7KBC','A'),
 ('B_WT_vs_I38T','6FS8','A','6FS9','A'),
]
comparisons=[]
for args in pairs:
    out,_,_=compare(*args); comparisons.append(out); print(json.dumps(out))

# Coordinate/pose dispersion among independent chains in the same WT or mutant entry.
print('\nWITHIN-ENTRY CHAIN DISPERSION')
within=[]
for pdb,chains in [('6FS6',list('ABCDEF')),('6FS7',list('ABCDEF')),('6FS8',['A','B'])]:
    base=chains[0]
    for ch in chains[1:]:
        out,_,_=compare(f'{pdb}_{base}_vs_{ch}',pdb,base,pdb,ch)
        within.append(out); print(json.dumps(out))

# Direct selected site distances for all chains, no superposition required.
selected_A=[20,21,24,26,34,36,37,38,41,80,108,119,120,130,134]
selected_B=[20,21,24,26,34,36,37,38,41,81,109,120,121,131,135]
site_rows=[]
for pdb in IDS:
    for ch_obj in structs[pdb]:
        ch=ch_obj.id
        residues,lig=chain_data(pdb,ch)
        latoms=heavy(lig); lc=np.array([a.coord for a in latoms]); ln=[a.get_name() for a in latoms]
        selected=selected_B if pdb in ['6FS8','6FS9','6FSB'] else selected_A
        for p in selected:
            if p not in residues: continue
            ratoms=heavy(residues[p]); rc=np.array([a.coord for a in ratoms]); rn=[a.get_name() for a in ratoms]
            d=np.linalg.norm(rc[:,None,:]-lc[None,:,:],axis=2)
            i,j=np.unravel_index(np.argmin(d),d.shape)
            site_rows.append(dict(pdb=pdb,chain=ch,position=p,resname=residues[p].get_resname(),
                                  min_res_ligand_A=round(float(d[i,j]),3),protein_atom=rn[i],ligand_atom=ln[j]))

with open(RES/'structure_variant_comparisons.json','w') as f:
    json.dump({'between':comparisons,'within':within},f,indent=2)
with open(RES/'variant_site_geometry.csv','w',newline='') as f:
    keys=list(site_rows[0]); w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(site_rows)

print('\nSELECTED SITE MIN DISTANCES (chain A unless noted)')
for pdb in IDS:
    rows=[r for r in site_rows if r['pdb']==pdb and r['chain']=='A']
    print(pdb,' '.join(f"{r['resname'].title()}{r['position']}:{r['min_res_ligand_A']:.2f}" for r in rows))

# Check second BXA copy in 8T5W: distances to metal cluster and protein.
print('\nALL LIGAND SITES')
for pdb in IDS:
    for ch_obj in structs[pdb]:
        ch=ch_obj.id
        c=structs[pdb][ch]
        metals=[r for r in c if r.resname=='MN']
        for lig in c:
            if lig.resname!='E4Z': continue
            lc=np.array([a.coord for a in heavy(lig)])
            mc=np.array([a.coord for m in metals for a in heavy(m)])
            md=np.linalg.norm(lc[:,None,:]-mc[None,:,:],axis=2).min() if len(mc) else float('nan')
            residues=[r for r in c if is_aa(r)]
            mins=[]
            for r in residues:
                rc=np.array([a.coord for a in heavy(r)])
                d=np.linalg.norm(rc[:,None,:]-lc[None,:,:],axis=2).min()
                if d<=4.0: mins.append((d,r.id[1],r.get_resname()))
            mins.sort()
            print(pdb,ch,lig.id[1],'min_metal',round(float(md),2),'contacts',[(f'{a.title()}{p}',round(d,2)) for d,p,a in mins[:12]])
