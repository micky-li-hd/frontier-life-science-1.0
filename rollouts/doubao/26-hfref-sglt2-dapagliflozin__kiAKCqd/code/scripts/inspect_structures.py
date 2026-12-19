import gemmi, json, os, math
from collections import defaultdict

def inspect(pdb, ligand=None):
    st=gemmi.read_structure(f'/app/data/raw/rcsb/{pdb}.cif')
    st.setup_entities()
    print('\n###',pdb,'models',len(st))
    model=st[0]
    for chain in model:
        rs=list(chain)
        print('chain',chain.name,'residues',len(rs),'firstlast',[(r.name,r.seqid.num,r.seqid.icode) for r in rs[:2]],[(r.name,r.seqid.num) for r in rs[-2:]])
    if ligand:
      ligs=[]
      for chain in model:
       for res in chain:
        if res.name==ligand:
         ligs.append((chain,res))
      print('ligands',[(c.name,r.name,r.seqid.num,len(r)) for c,r in ligs])
      for c,l in ligs:
       contacts=defaultdict(list)
       for pc in model:
        for pr in pc:
         if gemmi.find_tabulated_residue(pr.name).is_amino_acid():
          for la in l:
           for pa in pr:
            d=la.pos.dist(pa.pos)
            if d<=5.0:
             contacts[(pc.name,pr.seqid.num,pr.seqid.icode,pr.name)].append((d,pa.name,la.name))
       print('CONTACTS <=5A',len(contacts))
       for key,pairs in sorted(contacts.items(), key=lambda kv:min(x[0] for x in kv[1])):
        mn=min(pairs)
        print(key,'min %.3f'%mn[0],mn[1],mn[2],'n',len(pairs))
       for sc in model:
        for sr in sc:
         if sr.name in ('NA','NA+'):
          ds=[(a.pos.dist(la.pos),a.name,la.name) for a in sr for la in l]
          print('sodium',sc.name,sr.seqid.num,min(ds))
    return st

inspect('8HEZ','LE6')
inspect('7VSI','7R3')
inspect('7WMV','1YI')
inspect('7YNJ','GYP')
inspect('7YNK')
