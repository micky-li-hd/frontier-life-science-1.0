from pathlib import Path
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree
import numpy as np, pandas as pd, json, warnings
warnings.filterwarnings('ignore')
ROOT=Path('/app/analysis/data/structures')
AA3={'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
parser=PDBParser(QUIET=True)

def residues(chain):
 return [r for r in chain if r.id[0]==' ' and r.resname in AA3]

def atoms(reslist):
 return [a for r in reslist for a in r.get_atoms() if a.element not in ('H','D') and a.coord is not None]

def dbref_map(pdb):
 mapping={}
 for line in (ROOT/f'{pdb}.pdb').read_text().splitlines():
  if not line.startswith('DBREF'): continue
  # Standard PDB DBREF: chain col 12, PDB start 14:18/end 20:24,
  # database accession 33:41, DB start 55:60/end 62:67.
  chain=line[12]; acc=line[33:41].strip()
  try:
   pstart=int(line[14:18]); pend=int(line[20:24]); ustart=int(line[55:60]); uend=int(line[62:67])
  except ValueError: continue
  mapping[chain]={'acc':acc,'pstart':pstart,'pend':pend,'ustart':ustart,'uend':uend}
 return mapping

def uniprot_id(res,ref):
 if not ref: return None
 n=res.id[1]
 if ref['pstart']<=n<=ref['pend']:
  return ref['ustart']+n-ref['pstart']
 return None

def contacts(receptor,partner,ref,cutoff=4.5):
 rres=residues(receptor); pres=residues(partner)
 patoms=atoms(pres)
 tree=cKDTree(np.array([a.coord for a in patoms]))
 out={}
 for r in rres:
  ra=atoms([r]);
  if not ra: continue
  dist,_=tree.query(np.array([a.coord for a in ra]),k=1)
  d=float(np.min(dist))
  if d<=cutoff:
   uid=uniprot_id(r,ref)
   key=uid if uid is not None else f'{receptor.id}:{r.id[1]}{r.id[2].strip()}'
   out[str(key)]={'min_distance':d,'resseq':r.id[1],'icode':r.id[2].strip(),'resname':r.resname,'uniprot':uid}
 return out

def interface_bsa(model,receptor_chain,partner_chains):
 # Exclude unrelated chains so BSA is specifically receptor--selected partner(s).
 for chain in list(model):
  if chain.id not in partner_chains+[receptor_chain]:
   model.detach_child(chain.id)
 # Isolated receptor SASA, then full-complex SASA. Missing side chains remain missing in both.
 rchain=model[receptor_chain]
 sr=ShrakeRupley(n_points=500,probe_radius=1.4)
 sr.compute(rchain,level='A')
 isolated={r.id[1]:sum(a.sasa for a in atoms([r])) for r in residues(rchain)}
 sr.compute(model,level='A')
 complex_sasa={r.id[1]:sum(a.sasa for a in atoms([r])) for r in residues(rchain)}
 return {n:isolated[n]-complex_sasa.get(n,0.0) for n in isolated}

specs={
 'dupilumab_6WGL':('6WGL','C',['A','B']),
 'IL4_1IAR':('1IAR','B',['A']),
 'IL13_3BPO':('3BPO','B',['A']),
}
all_contacts={}; summaries=[]; residue_rows=[]; models={}; refs={}
for label,(pdb,rc,pc) in specs.items():
 structure=parser.get_structure(pdb,ROOT/f'{pdb}.pdb'); model=structure[0]; models[pdb]=model
 refs[pdb]=dbref_map(pdb).get(rc)
 rec=model[rc]
 partners=[model[c] for c in pc]
 contact={}
 for c in partners:
  one=contacts(rec,c,refs[pdb])
  for k,v in one.items():
   if k not in contact or v['min_distance']<contact[k]['min_distance']:
    contact[k]=v; contact[k]['partner_chain']=c.id
 all_contacts[label]=contact
 bsa=interface_bsa(model,rc,pc)
 total_bsa=sum(max(0,v) for v in bsa.values())
 print(label,'receptor',rc,'partners',pc,'DBREF',refs[pdb])
 print(' contact residues',len(contact),'BSA receptor sum',round(total_bsa,1))
 print(' contacts',','.join(f"{v['uniprot']}{v['resname'].title()}:{v['min_distance']:.2f}" for v in sorted(contact.values(),key=lambda x:(x['uniprot'] is None,x['uniprot'] or 0))))
 for k,v in contact.items():
  n=v['resseq']; residue_rows.append({'interface':label,'receptor_key':k,**v,'bsa':bsa.get(n,np.nan)})
 summaries.append({'interface':label,'pdb':pdb,'receptor_chain':rc,'partner_chains':''.join(pc),'n_contact_residues':len(contact),'receptor_bsa_A2':total_bsa})

D=set(all_contacts['dupilumab_6WGL']); I4=set(all_contacts['IL4_1IAR']); I13=set(all_contacts['IL13_3BPO'])
S=I4&I13
overlap_rows=[]
for name,A,B in [('dupilumab_vs_IL4',D,I4),('dupilumab_vs_IL13',D,I13),('IL4_vs_IL13',I4,I13)]:
 inter=A&B
 row={'comparison':name,'set_A':len(A),'set_B':len(B),'intersection':len(inter),'fraction_B_masked':len(inter)/len(B),'jaccard':len(inter)/len(A|B),'intersection_keys':';'.join(sorted(inter,key=lambda x:int(x) if x.isdigit() else 9999))}
 overlap_rows.append(row); print('OVERLAP',row)
shared_overlap=D&S
print('SHARED_IL4_IL13_EPITOPE',len(S),sorted(S,key=int))
print('DUPILUMAB_OVERLAP_SHARED',len(shared_overlap),'fraction',len(shared_overlap)/len(S),sorted(shared_overlap,key=int))
for uid in sorted(shared_overlap,key=int):
 print('SHARED CONTACT',uid,{label:all_contacts[label][uid]['min_distance'] for label in all_contacts if uid in all_contacts[label]})

# Superpose 6WGL receptor C onto each ligand-bound receptor and apply to Fab only.
clash_results=[]
ref_res={r.id[1]:r for r in residues(models['6WGL']['C'])}
sref=refs['6WGL']
def uid_for(n,ref):
 return ref['ustart']+n-ref['pstart'] if ref and ref['pstart']<=n<=ref['pend'] else None
for target_pdb,target_chain,lig_chain in [('1IAR','B','A'),('3BPO','B','A')]:
 target=models[target_pdb]
 tref=refs[target_pdb]
 tbyuid={uid_for(r.id[1],tref):r for r in residues(target[target_chain]) if uid_for(r.id[1],tref)}
 for scope in ['D1_26_120','all_common']:
  moving=[]; fixed=[]
  for n,r6 in ref_res.items():
   u=uid_for(n,sref)
   if u not in tbyuid: continue
   if scope=='D1_26_120' and not (26<=u<=120): continue
   ca6=next((a for a in r6 if a.name=='CA'),None)
   cat=next((a for a in tbyuid[u] if a.name=='CA'),None)
   if ca6 is not None and cat is not None:
    moving.append(ca6); fixed.append(cat)
  sup=Superimposer(); sup.set_atoms(fixed,moving)
  R=sup.rotran[0]; T=sup.rotran[1]
  fab_atoms=atoms(residues(models['6WGL']['A']))+atoms(residues(models['6WGL']['B']))
  fab_xyz=np.array([a.coord for a in fab_atoms])@R+T
  lig_atoms=atoms(residues(target[lig_chain])); lig_xyz=np.array([a.coord for a in lig_atoms])
  tree=cKDTree(lig_xyz)
  dist,_=tree.query(fab_xyz,k=1)
  out={'target':target_pdb,'alignment_scope':scope,'aligned_CA':len(fixed),'superposition_rmsd':float(sup.rms),
       'fab_atoms_within_2.5A_of_ligand':int(np.sum(dist<2.5)),
       'fab_atoms_within_3.0A_of_ligand':int(np.sum(dist<3.0)),
       'fab_atoms_within_4.5A_of_ligand':int(np.sum(dist<4.5)),
       'minimum_fab_ligand_distance_A':float(np.min(dist))}
  hit=[]
  fabtree=cKDTree(fab_xyz)
  for lr in residues(target[lig_chain]):
   la=atoms([lr])
   if not la: continue
   ld,_=fabtree.query(np.array([a.coord for a in la]),k=1)
   if np.min(ld)<4.5: hit.append(lr.id[1])
  out['ligand_residues_with_Fab_within_4.5A']=len(hit)
  clash_results.append(out); print('OCCLUSION',out)

pd.DataFrame(summaries).to_csv('/app/analysis/results/structure_interface_summary.tsv',sep='\t',index=False)
pd.DataFrame(overlap_rows).to_csv('/app/analysis/results/structure_epitope_overlap.tsv',sep='\t',index=False)
pd.DataFrame(residue_rows).to_csv('/app/analysis/results/structure_contact_residues.tsv',sep='\t',index=False)
pd.DataFrame(clash_results).to_csv('/app/analysis/results/structure_steric_occlusion.tsv',sep='\t',index=False)
Path('/app/analysis/results/structure_shared_epitope.json').write_text(json.dumps({'IL4_IL13_shared':sorted(S,key=int),'dupilumab_overlap_shared':sorted(shared_overlap,key=int),'n_shared':len(S),'n_overlap':len(shared_overlap)},indent=2))
# Confirm that all receptor entries map to the same UniProt accession.
print('UNIPROT_REFS',refs)
