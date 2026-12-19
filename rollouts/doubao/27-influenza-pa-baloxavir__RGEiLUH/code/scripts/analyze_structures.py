#!/usr/bin/env python3
"""Measure BXA/PA contacts and metal geometry directly from RCSB PDB coordinates."""
import csv, json, math, re
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'analysis/data'
RES = ROOT / 'analysis/results'
RES.mkdir(exist_ok=True)

META = {
 '6FS6': dict(species='A', variant='WT', note='pH1N1 CA04; loop 52-64 replaced by G'),
 '6FS7': dict(species='A', variant='I38T', note='pH1N1 CA04; loop 52-64 replaced by G'),
 '6FS8': dict(species='B', variant='WT', note='B/Memphis/13/03'),
 '6FS9': dict(species='B', variant='I38T', note='B/Memphis/13/03'),
 '6FSB': dict(species='B', variant='I38T_unliganded', note='apo mutant control'),
 '7K0W': dict(species='A', variant='WT_trunc51_72', note='pH1N1 CA04; loop 51-72 truncated'),
 '7KAF': dict(species='A', variant='I38T_trunc51_72', note='pH1N1 CA04; loop 51-72 truncated'),
 '7KBC': dict(species='A', variant='E119D_trunc51_72', note='pH1N1 CA04; loop 51-72 truncated'),
 '8T5V': dict(species='A', variant='A36V', note='pH1N1 CA04; loop 52-64 replaced'),
 '8T5W': dict(species='A', variant='I38T_2', note='pH1N1 CA04; loop 52-64 replaced'),
}
AA3 = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
POLAR = {'N','O','S'}

def heavy_atoms(residue):
    out=[]
    for atom in residue.get_atoms():
        try:
            if atom.element.strip().upper() == 'H':
                continue
        except Exception:
            if atom.get_name().startswith('H'):
                continue
        if atom.get_name().startswith('H'):
            continue
        out.append(atom)
    return out

def coords(atoms):
    return np.asarray([a.get_coord() for a in atoms], dtype=float)

def dist_matrix(a,b):
    if len(a)==0 or len(b)==0:
        return np.empty((len(a),len(b)))
    return np.linalg.norm(a[:,None,:]-b[None,:,:],axis=2)

def residue_label(res):
    return f"{res.get_resname().title()}{res.id[1]}{res.id[2].strip()}"

def chain_sequence(chain):
    return {r.id[1]: r.get_resname() for r in chain if r.id[0]==' ' and r.get_resname() in AA3}

contacts=[]; metal_rows=[]; polar_rows=[]; water_rows=[]; site_rows=[]; sequences={}
parser=PDBParser(QUIET=True)
for pdb_id, meta in META.items():
    path=DATA/f'{pdb_id}.pdb'
    structure=parser.get_structure(pdb_id,str(path))
    model=structure[0]
    for chain in model:
        protein=[r for r in chain if r.id[0]==' ' and r.get_resname() in AA3]
        if not protein:
            continue
        sequences[f'{pdb_id}:{chain.id}']=chain_sequence(chain)
        ligands=[r for r in chain if r.resname=='E4Z']
        metals=[r for r in chain if r.resname in {'MN','MG','ZN','CO','NI'}]
        waters=[r for r in chain if r.resname in {'HOH','WAT'}]
        if not ligands:
            continue
        # If more than one BXA copy, choose the one closest to the metal cluster.
        ligand_choices=[]
        for lig in ligands:
            la=heavy_atoms(lig)
            if not la: continue
            if metals:
                metal_atoms=[a for m in metals for a in heavy_atoms(m)]
                d=dist_matrix(coords(la),coords(metal_atoms))
                score=d.min()
            else:
                score=float('inf')
            ligand_choices.append((score,lig))
        _,lig=min(ligand_choices,key=lambda x:x[0])
        latoms=heavy_atoms(lig); lc=coords(latoms)
        lnames=[a.get_name() for a in latoms]
        # Select the two nearest divalent metals as the binuclear site.
        metal_info=[]
        if metals:
            mdist=[]
            for m in metals:
                ma=heavy_atoms(m)
                if len(ma)!=1: continue
                dm=dist_matrix(lc,coords(ma))
                mdist.append((float(dm.min()),m,float(dm.min())))
            mdist.sort(key=lambda x:x[0])
            selected=[x[1] for x in mdist[:2]]
            for rank,m in enumerate(selected,1):
                ma=heavy_atoms(m); mc1=coords(ma)
                dm=dist_matrix(lc,mc1)
                i,j=np.unravel_index(np.argmin(dm),dm.shape)
                metal_rows.append(dict(pdb=pdb_id,chain=chain.id,variant=meta['variant'],species=meta['species'],
                    metal_rank=rank,metal_res=residue_label(m),ligand_nearest_atom=lnames[i],metal_ligand_min_A=round(float(dm[i,j]),3)))
                # protein atoms coordinating this metal (<=3.0 A)
                for pr in protein:
                    pa=heavy_atoms(pr)
                    if not pa: continue
                    dp=dist_matrix(coords(pa),mc1)
                    i2,j2=np.unravel_index(np.argmin(dp),dp.shape)
                    if dp[i2,j2] <= 3.0:
                        metal_rows.append(dict(pdb=pdb_id,chain=chain.id,variant=meta['variant'],species=meta['species'],
                            metal_rank=rank,metal_res=residue_label(m),ligand_nearest_atom='PROTEIN',
                            protein_res=residue_label(pr),protein_atom=pa[i2].get_name(),
                            metal_protein_A=round(float(dp[i2,j2]),3)))
                metal_info.append((residue_label(m),float(dm[i,j]),lnames[i]))
        # Protein-ligand residue contacts and polar atom pairs.
        for pr in protein:
            pa=heavy_atoms(pr)
            if not pa: continue
            pc=coords(pa); dp=dist_matrix(pc,lc)
            mn=float(dp.min())
            if mn <= 4.5:
                i,j=np.unravel_index(np.argmin(dp),dp.shape)
                n4=float((dp<=4.0).sum()); n45=float((dp<=4.5).sum())
                ppolar=[a for a in pa if a.element.strip().upper() in {'N','O'}]
                lpolar=[a for a in latoms if a.element.strip().upper() in {'N','O','S'}]
                if ppolar and lpolar:
                    dpol=dist_matrix(coords(ppolar),coords(lpolar))
                    pmin=float(dpol.min()); ip,jp=np.unravel_index(np.argmin(dpol),dpol.shape)
                    pol_atom=f'{ppolar[ip].get_name()}-{lpolar[jp].get_name()}'
                else:
                    pmin=float('nan'); pol_atom=''
                contacts.append(dict(pdb=pdb_id,chain=chain.id,species=meta['species'],variant=meta['variant'],
                    residue=residue_label(pr),resseq=pr.id[1],resname=pr.get_resname(),min_A=round(mn,3),
                    pairs_4A=int(n4),pairs_4_5A=int(n45),protein_atom=pa[i].get_name(),ligand_atom=lnames[j],
                    polar_min_A=round(pmin,3) if math.isfinite(pmin) else '',polar_atoms=pol_atom))
                if math.isfinite(pmin) and pmin <= 3.5:
                    polar_rows.append(dict(pdb=pdb_id,chain=chain.id,species=meta['species'],variant=meta['variant'],
                        residue=residue_label(pr),distance_A=round(pmin,3),atoms=pol_atom))
        # Ordered waters bridging ligand and protein: water within 3.5 A of both.
        for w in waters:
            wa=heavy_atoms(w)
            if not wa: continue
            wc=coords(wa)
            dl=dist_matrix(wc,lc); wl=float(dl.min())
            if wl>3.5: continue
            for pr in protein:
                pa=heavy_atoms(pr)
                if not pa: continue
                dp=dist_matrix(coords(pa),wc); wp=float(dp.min())
                if wp<=3.5:
                    water_rows.append(dict(pdb=pdb_id,chain=chain.id,species=meta['species'],variant=meta['variant'],
                        water=residue_label(w),ligand_water_A=round(wl,3),protein_res=residue_label(pr),water_protein_A=round(wp,3)))
        site_rows.append(dict(pdb=pdb_id,chain=chain.id,species=meta['species'],variant=meta['variant'],
            ligand_res=residue_label(lig),ligand_heavy_atoms=len(latoms),metals=';'.join(f'{a}:{b:.2f}:{c}' for a,b,c in metal_info),
            protein_residues_4A=len({c['resseq'] for c in contacts if c['pdb']==pdb_id and c['chain']==chain.id and c['min_A']<=4.0}),
            protein_residues_4_5A=len({c['resseq'] for c in contacts if c['pdb']==pdb_id and c['chain']==chain.id and c['min_A']<=4.5})))

def write_csv(name, rows):
    if not rows:
        Path(RES/name).write_text('')
        return
    keys=[]
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(RES/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

write_csv('structure_sites.csv',site_rows)
write_csv('metal_contacts.csv',metal_rows)
write_csv('ligand_residue_contacts.csv',contacts)
write_csv('polar_contacts.csv',polar_rows)
write_csv('water_bridges.csv',water_rows)
(RES/'pa_sequences_from_structures.json').write_text(json.dumps(sequences,indent=2))

# Print concise site summary and frequency of contacts across copies.
print('SITES')
for r in site_rows:
    print(r['pdb'],r['chain'],r['species'],r['variant'],'lig',r['ligand_res'],'heavy',r['ligand_heavy_atoms'],
          'res4',r['protein_residues_4A'],'res4.5',r['protein_residues_4_5A'],'metals',r['metals'])

print('\nDIRECT POLAR CONTACTS <=3.5 A (unique per structure/chain/residue)')
seen=set()
for r in sorted(polar_rows,key=lambda x:(x['pdb'],x['chain'],x['residue'])):
    key=(r['pdb'],r['chain'],r['residue'],r['atoms'])
    if key in seen: continue
    seen.add(key)
    print(r['pdb'],r['chain'],r['residue'],r['atoms'],r['distance_A'])

print('\nCONTACT RESIDUE FREQUENCY <=4.0 A, BY ENTRY')
for pdb_id in META:
    rows=[r for r in contacts if r['pdb']==pdb_id and r['min_A']<=4.0]
    if not rows: continue
    chains=sorted({r['chain'] for r in rows})
    byres={}
    for r in rows:
        byres.setdefault(r['resseq'],{'name':r['resname'],'chains':{},'label':r['residue']})
        byres[r['resseq']]['chains'].setdefault(r['chain'],[]).append(r['min_A'])
    parts=[]
    for resseq in sorted(byres):
        x=byres[resseq]
        mins=[min(v) for v in x['chains'].values()]
        parts.append(f"{x['name']}{resseq}:{len(mins)}/{len(chains)} median{np.median(mins):.2f}")
    print(pdb_id,META[pdb_id]['variant'],' '.join(parts))
