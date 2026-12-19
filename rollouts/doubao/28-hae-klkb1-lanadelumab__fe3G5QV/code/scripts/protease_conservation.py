from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Align.substitution_matrices import load
import re, pandas as pd, numpy as np

refrec=next(SeqIO.parse('data/raw/P03952.fasta','fasta'))
full=str(refrec.seq)
domain=full[390:626]  # UniProt 391-626, zero based
print('domain len',len(domain),domain[:10],domain[-10:])
records=list(SeqIO.parse('data/raw/uniprot_s1_human.fasta','fasta'))
blosum=load('BLOSUM62')
al=PairwiseAligner(); al.mode='local'; al.substitution_matrix=blosum
al.open_gap_score=-11; al.extend_gap_score=-1

core23=[434,475,478,479,480,483,527,528,554,555,572,573,574,575,597,598,599,600,601,602,604,609,611]
ext37=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
key=[434,483,572,578,599,609]
rows=[]; details=[]
for rec in records:
 seq=str(rec.seq)
 header=rec.description
 gn=re.search(r' GN=(\S+)',header)
 gene=gn.group(1) if gn else header.split('|')[2].split('_')[0]
 acc=rec.id.split('|')[1]
 if acc=='P03952':
  # exact self mapping
  mp={i:i+390 for i in range(len(domain))}; n=len(domain); ident=len(domain); score=0
 else:
  a=al.align(domain,seq)[0]
  mp={}; ident=0; n=0; score=a.score
  for (s1,e1),(s2,e2) in zip(*a.aligned):
   for i,j in zip(range(s1,e1),range(s2,e2)):
    mp[i]=j; n+=1
    if domain[i]==seq[j]: ident+=1
 def epi_stats(positions):
  aligned=same=sim=0
  for p in positions:
   i=p-391
   if i in mp:
    aligned+=1; j=mp[i]
    if domain[i]==seq[j]: same+=1
    if blosum.get(domain[i],{}).get(seq[j],-9) > 0: sim+=1
  return aligned,same,sim
 ea,es,esi=epi_stats(ext37); ca,cs,csi=epi_stats(core23)
 row=dict(accession=acc,gene=gene,protein=header.split(' ',1)[1].split(' OS=')[0],length=len(seq),
  aln_residues=n,target_coverage=round(n/len(domain),3),domain_identity=round(ident/n,4) if n else None,
  bit_score=round(score,1),epitope37_aligned=ea,epitope37_identical=es,epitope37_similar=esi,
  core23_aligned=ca,core23_identical=cs,core23_similar=csi)
 for p in key:
  i=p-391
  row[f'U{p}']=seq[mp[i]] if i in mp else '-'
 rows.append(row)
 for p in ext37:
  i=p-391
  details.append(dict(accession=acc,gene=gene,uniprot_pos=p,klkb1_aa=domain[i],homolog_aa=seq[mp[i]] if i in mp else '-',aligned=i in mp))
df=pd.DataFrame(rows).sort_values(['domain_identity','aln_residues'],ascending=False)
df.to_csv('analysis/tables/human_s1_conservation.tsv',sep='\t',index=False)
pd.DataFrame(details).to_csv('analysis/tables/epitope_residue_homolog_alignment.tsv',sep='\t',index=False)
cols=['accession','gene','aln_residues','target_coverage','domain_identity','epitope37_aligned','epitope37_identical','core23_identical','U434','U483','U572','U578','U599','U609']
print(df[cols].head(35).to_string(index=False))
print('\nSelected coagulation/kinin genes')
sel=['KLKB1','F11','KLK1','KLK2','KLK3','KLK4','KLK5','KLK6','KLK7','KLK8','KLK9','KLK10','KLK11','KLK12','KLK13','KLK14','KLK15','F12','F9','F10','F2','PROC','PLG','HGFAC','HABP2','PRSS1','PRSS2','PRSS3','C1R','C1S','MASP1','MASP2','PLAT','PLAU']
print(df[df.gene.isin(sel)][cols].sort_values('domain_identity',ascending=False).to_string(index=False))
