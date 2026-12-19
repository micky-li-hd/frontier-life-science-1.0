import json
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner
import gemmi

root=Path('/app/analysis')
human=str(SeqIO.read(root/'raw/P47989.fasta','fasta').seq)
bovine=str(SeqIO.read(root/'raw/P80457.fasta','fasta').seq)
aligner=PairwiseAligner()
aligner.mode='global'
aligner.match_score=2
aligner.mismatch_score=-1
aligner.open_gap_score=-10
aligner.extend_gap_score=-0.5
alignment=aligner.align(human,bovine)[0]
aligned_human,aligned_bovine=str(alignment[0]),str(alignment[1])
human_to_bovine={}
human_pos=bovine_pos=0
matches=aligned_positions=0
for human_base,bovine_base in zip(aligned_human,aligned_bovine):
 if human_base!='-': human_pos+=1
 if bovine_base!='-': bovine_pos+=1
 if human_base!='-' and bovine_base!='-':
  human_to_bovine[human_pos]=bovine_pos
  aligned_positions+=1
  matches += human_base==bovine_base
result={'human_length':len(human),'bovine_length':len(bovine),'aligned_positions':aligned_positions,'identical_positions':matches,'identity_within_aligned':matches/aligned_positions,'residue_map':{}}
for bovine_residue in [802,880,914,1009,1010,1078,1079,1261]:
 # invert map for active-site contacts
 human_residue=next((h for h,b in human_to_bovine.items() if b==bovine_residue),None)
 result['residue_map'][str(bovine_residue)]=human_residue
 print('bovine',bovine_residue,'human',human_residue,'aa',human[human_residue-1] if human_residue else None)
human_variant=1179
bovine_variant=human_to_bovine.get(human_variant)
result['I1179T']={'human_position':human_variant,'human_reference':human[human_variant-1],'bovine_position':bovine_variant,'bovine_reference':bovine[bovine_variant-1] if bovine_variant else None}
print('I1179T maps to bovine',bovine_variant,result['I1179T'])

structure=gemmi.read_structure(str(root/'raw/3BDJ.cif'))
chain=structure[0]['A']
ligand=next(res for res in chain if res.name=='141')
moly=next(res for res in chain if res.name=='EAK')
mo=moly.find_atom('MO1','*')
if bovine_variant:
 # Direct lookup by sequence number and standard amino-acid hetero flag.
 residue=next((res for res in chain if res.seqid.num==bovine_variant and res.het_flag=='A'),None)
 if residue:
  ca=residue.find_atom('CA','*')
  ligand_distances=[(ca.pos.dist(atom.pos),atom.name) for atom in ligand]
  result['I1179T']['structure_residue']=residue.name
  result['I1179T']['CA_to_Mo']=ca.pos.dist(mo.pos)
  result['I1179T']['CA_to_oxypurinol_min']=min(ligand_distances)
  print('structure residue',residue.name,'CA-Mo',ca.pos.dist(mo.pos),'CA-ligand min',min(ligand_distances))
 else: print('variant residue missing from structure')
(root/'results/human_bovine_residue_map.json').write_text(json.dumps(result,indent=2))
