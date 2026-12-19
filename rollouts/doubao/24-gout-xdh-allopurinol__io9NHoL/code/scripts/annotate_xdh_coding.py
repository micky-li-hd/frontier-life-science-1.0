import json
from pathlib import Path
from Bio.Seq import Seq
from Bio.Data import CodonTable
root=Path('/app/analysis')
tx=json.loads((root/'raw/ensembl_XDH_transcript.json').read_text())
gene_start=31334320
seq=(root/'raw/xdh_grch38_forward.txt').read_text().strip().upper()
comp=str.maketrans('ACGTN','TGCAN')
def rc(s): return s.translate(comp)[::-1]
def base_at(pos): return seq[pos-gene_start]
# Translation start/end are genomic extremes; XDH is on the minus strand.
lo,hi=tx['Translation']['start'],tx['Translation']['end']
segments=[]
for exon in sorted(tx['Exon'],key=lambda e:e['start'],reverse=True):
 a=max(exon['start'],lo); b=min(exon['end'],hi)
 if a<=b: segments.append((a,b))
cds=''; cds_to_g=[]
for a,b in segments:
 forward=seq[a-gene_start:b-gene_start+1]
 cds += rc(forward)
 cds_to_g.extend(range(b,a-1,-1))
print('coding segments',segments)
print('CDS length',len(cds),'mapped bases',len(cds_to_g),'start',cds[:3],'stop',cds[-3:])
protein=str(Seq(cds).translate())
print('protein length incl stop',len(protein),'first',protein[:20],'last',protein[-20:])
print('internal stops',[i+1 for i,x in enumerate(protein[:-1]) if x=='*'])
variants={
 31341378:('G','A','rs139515054'),
 31348051:('C','T','rs45461698'),
 31350524:('T','G','rs28493055'),
 31370029:('T','C','rs2070293'),
 31394152:('G','T','rs140136459'),
}
results=[]
for pos,(ea,oa,rsid) in variants.items():
 ref=base_at(pos)
 print('\n',rsid,'chr2',pos,'reference',ref,'GWAS EA/OA',ea,oa,'in CDS',pos in cds_to_g)
 if pos in cds_to_g:
  idx=cds_to_g.index(pos)
  codon_idx=(idx//3)*3
  codon_num=codon_idx//3+1
  ref_codon=cds[codon_idx:codon_idx+3]
  offset=idx%3
  print('CDS index 1-based',idx+1,'codon',codon_num,'offset',offset+1,'ref codon',ref_codon,'ref aa',protein[codon_num-1])
  for allele in [ea,oa]:
   if allele not in 'ACGT': continue
   alt_transcript=rc(allele)
   alt=ref_codon[:offset]+alt_transcript+ref_codon[offset+1:]
   aa=str(Seq(alt).translate())
   print(' genomic allele',allele,'transcript allele',alt_transcript,'alt codon',alt,'aa',aa)
   results.append({'rsid':rsid,'pos':pos,'allele':allele,'codon':codon_num,'ref_codon':ref_codon,'alt_codon':alt,'ref_aa':protein[codon_num-1],'alt_aa':aa,'cds_index':idx+1})
 else:
  # nearest exon distances
  exons=sorted(tx['Exon'],key=lambda e:e['start'])
  dist=[]
  for e in exons:
   d=0 if e['start']<=pos<=e['end'] else min(abs(pos-e['start']),abs(pos-e['end']))
   dist.append((d,e['id'],e['start'],e['end']))
  print('nearest exons',sorted(dist)[:3])
(root/'results/xdh_coding_annotation.json').write_text(json.dumps({'cds_length':len(cds),'protein_length':len(protein)-1,'variants':results},indent=2))
(root/'raw/XDH_translation_from_downloaded_genomic_sequence.txt').write_text(protein+'\n')
