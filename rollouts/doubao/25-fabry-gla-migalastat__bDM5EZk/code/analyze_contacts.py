import gemmi, numpy as np, json, math
from collections import defaultdict
PANEL=['3S5Y','3TV8','3S5Z','3GXP','3HG5','3HG2']
LIG={'3S5Y':['DGJ'],'3TV8':['DGJ'],'3S5Z':['GLA','GAL'],'3GXP':['GLA'],'3HG5':['GLA','GAL'],'3HG2':['GAL']}

def pos(a): return np.array([a.pos.x,a.pos.y,a.pos.z])
def dist(a,b): return float(np.linalg.norm(pos(a)-pos(b)))

def analyze(pdb):
 st=gemmi.read_structure(f'analysis/data/{pdb}.cif.gz'); model=st[0]
 out=[]
 for chain in model:
  protein=[r for r in chain if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
  for lig in list(chain):
   if lig.name not in LIG[pdb]: continue
   # only contacts with this same polymer chain; protein chain A/B
   contacts=[]
   for pr in protein:
    pairs=[]
    for la in lig:
     if la.element==gemmi.Element('H'): continue
     for pa in pr:
      if pa.element==gemmi.Element('H'): continue
      d=dist(la,pa)
      if d<=4.0:
       pairs.append((d,la.name,pa.name))
    if pairs:
     pairs.sort()
     contacts.append({'res':pr.name+str(pr.seqid.num),'num':pr.seqid.num,'min':pairs[0][0],'pairs':[{'d':round(d,3),'lig_atom':l,'prot_atom':p} for d,l,p in pairs[:12]]})
   contacts.sort(key=lambda z:z['min'])
   # polar atom pairs <=3.6 (N/O only)
   polar=[]
   for pr in protein:
    for la in lig:
     if la.element not in (gemmi.Element('N'),gemmi.Element('O')): continue
     for pa in pr:
      if pa.element not in (gemmi.Element('N'),gemmi.Element('O')): continue
      d=dist(la,pa)
      if d<=3.6:
       polar.append({'res':pr.name+str(pr.seqid.num),'lig_atom':la.name,'prot_atom':pa.name,'d':round(d,3)})
   polar.sort(key=lambda z:z['d'])
   out.append({'pdb':pdb,'chain':chain.name,'ligand':lig.name,'ligand_res':lig.seqid.num,'n_contact_res':len(contacts),'contacts':contacts,'polar':polar})
 return out
allout=[]
for pdb in PANEL:
 rows=analyze(pdb); allout+=rows
 for x in rows:
  print(f"\n{pdb} chain {x['chain']} {x['ligand']}{x['ligand_res']}: {x['n_contact_res']} residues <=4A")
  print(' '.join(f"{c['res']}:{c['min']:.2f}" for c in x['contacts']))
  print('polar<=3.6A:', '; '.join(f"{p['res']} {p['lig_atom']}-{p['prot_atom']} {p['d']:.2f}" for p in x['polar']))
json.dump(allout,open('analysis/out/ligand_contacts.json','w'),indent=2)
