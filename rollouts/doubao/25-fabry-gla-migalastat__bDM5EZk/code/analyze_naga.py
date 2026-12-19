import gemmi,numpy as np,json
st=gemmi.read_structure('analysis/data/4DO5.cif.gz')
out=[]
for ch in st[0]:
 prot=[r for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
 for lig in [r for r in ch if r.name=='DGJ']:
  pc=[]; polar=[]
  for pr in prot:
   pairs=[]
   for la in lig:
    if la.element==gemmi.Element('H'): continue
    for pa in pr:
     if pa.element==gemmi.Element('H'): continue
     d=np.linalg.norm(np.array([la.pos.x,la.pos.y,la.pos.z])-np.array([pa.pos.x,pa.pos.y,pa.pos.z]))
     if d<=4.0: pairs.append((d,la.name,pa.name))
     if la.element in (gemmi.Element('N'),gemmi.Element('O')) and pa.element in (gemmi.Element('N'),gemmi.Element('O')) and d<=3.6:
      polar.append({'res':pr.name+str(pr.seqid.num),'lig_atom':la.name,'prot_atom':pa.name,'d':round(float(d),3)})
   if pairs:
    pairs.sort(); pc.append({'res':pr.name+str(pr.seqid.num),'num':pr.seqid.num,'min':float(pairs[0][0])})
  polar.sort(key=lambda x:x['d']); pc.sort(key=lambda x:x['min'])
  out.append({'chain':ch.name,'lig_res':lig.seqid.num,'contacts':pc,'polar':polar})
  print(f"4DO5 chain {ch.name} DGJ{lig.seqid.num}: {len(pc)} residues <=4A")
  print(' '.join(f"{c['res']}:{c['min']:.2f}" for c in pc))
  print('polar:', '; '.join(f"{p['res']} {p['lig_atom']}-{p['prot_atom']} {p['d']:.2f}" for p in polar))
json.dump(out,open('analysis/out/naga_dgj_contacts.json','w'),indent=2)
