from Bio import SeqIO, Align
import gemmi, pandas as pd, numpy as np, json
from collections import defaultdict

def read_fasta(p): return str(next(SeqIO.parse(p,'fasta')).seq)
s2=read_fasta('/app/data/raw/uniprot/P31639.fasta'); s1=read_fasta('/app/data/raw/uniprot/P13866.fasta')
print('lengths SGLT2',len(s2),'SGLT1',len(s1))
aligner=Align.PairwiseAligner(); aligner.mode='global'; aligner.match_score=2; aligner.mismatch_score=-1
aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
aln=aligner.align(s2,s1)[0]
print('alignment score',aln.score)
print(aln)
# Parse aligned blocks to map SGLT2 position -> SGLT1 position
map2to1={}; map1to2={}
for (a0,a1),(b0,b1) in zip(aln.aligned[0],aln.aligned[1]):
    for da,db in zip(range(a0,a1),range(b0,b1)):
        map2to1[da+1]=db+1; map1to2[db+1]=da+1
# verify conserved motifs and identity in aligned positions
aligned_pairs=[]
for i in range(1,len(s2)+1):
    if i in map2to1:
        j=map2to1[i]; aligned_pairs.append((i,j,s2[i-1],s1[j-1]))
ident=sum(a==b for _,_,a,b in aligned_pairs)
print('aligned positions',len(aligned_pairs),'identical',ident,'pid',ident/len(aligned_pairs))
# Save mapping
pd.DataFrame([{'sglt2_resnum':i,'sglt2_aa':s2[i-1],'sglt1_resnum':map2to1.get(i),'sglt1_aa':s1[map2to1[i]-1] if i in map2to1 else None}
              for i in range(1,len(s2)+1)]).to_csv('/app/analysis/tables/sglt2_to_sglt1_alignment_map.tsv',sep='\t',index=False)

st=gemmi.read_structure('/app/data/raw/rcsb/8HEZ.cif'); model=st[0]
# ligand and contacts <=4.5 A
lig=None
for chain in model:
 for res in chain:
  if res.name=='LE6': lig=res
contacts={}
for chain in model:
 for res in chain:
  if not gemmi.find_tabulated_residue(res.name).is_amino_acid(): continue
  pairs=[]
  for pa in res:
   for la in lig:
    d=pa.pos.dist(la.pos)
    if d<=4.5: pairs.append((d,pa.name,la.name,pa.element.name,la.element.name))
  if pairs:
   pairs.sort()
   contacts[res.seqid.num]={'chain':chain.name,'resname':res.name,'min_dist':pairs[0][0],
      'protein_atom':pairs[0][1],'ligand_atom':pairs[0][2], 'all_pairs':pairs}
rows=[]
for i,c in sorted(contacts.items()):
 j=map2to1.get(i)
 aa2=gemmi.find_tabulated_residue(c['resname']).one_letter_code
 rows.append({'sglt2_resnum':i,'sglt2_aa':aa2,'min_dist_A':round(c['min_dist'],3),
  'closest_protein_atom':c['protein_atom'],'closest_ligand_atom':c['ligand_atom'],
  'sglt1_resnum':j,'sglt1_aa':s1[j-1] if j else None,
  'conserved':j is not None and s1[j-1]==aa2,
  'n_atom_pairs_le4.5':len(c['all_pairs'])})
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/tables/8HEZ_dapagliflozin_contacts_sglt1_map.tsv',sep='\t',index=False)
print('\nCONTACTS <=4.5 with SGLT1 map')
print(df.to_string(index=False))
print('\nPocket identity:',df.conserved.sum(),'/',len(df),'conserved; substitutions:')
print(df[~df.conserved][['sglt2_resnum','sglt2_aa','sglt1_resnum','sglt1_aa','min_dist_A']].to_string(index=False))
# Known broader shell <=6A for differences
contacts6=set()
for chain in model:
 for res in chain:
  if not gemmi.find_tabulated_residue(res.name).is_amino_acid(): continue
  if any(pa.pos.dist(la.pos)<=6.0 for pa in res for la in lig): contacts6.add(res.seqid.num)
print('\n6A shell n',len(contacts6))
print(' '.join(f'{s2[i-1]}{i}->{s1[map2to1[i]-1]}{map2to1[i]}' for i in sorted(contacts6) if i in map2to1))
# Print specific polar pairs <=3.5 involving N/O/S
print('\nPOLAR/CHARGED ATOM PAIRS <=3.6A (heavy atoms)')
for i,c in sorted(contacts.items()):
 for d,pa,la,pe,le in c['all_pairs']:
  if d<=3.6 and pe in ('N','O','S') and le in ('N','O','S'):
   print(f'{c["resname"]}{i} {pa} -- {la} {d:.3f}')
