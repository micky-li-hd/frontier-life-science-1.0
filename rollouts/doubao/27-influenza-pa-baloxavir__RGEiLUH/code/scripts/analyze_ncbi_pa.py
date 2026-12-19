#!/usr/bin/env python3
"""Site frequencies from NCBI PA protein FASTA records.

Exact-reference-length proteins use direct positional numbering; all other
lengths are placed by local alignment to the full-length species reference.
Both record-weighted and unique-sequence-weighted counts are emitted.
"""
import argparse, csv, collections, json, statistics, time
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'analysis/data'; RES=ROOT/'analysis/results'
refs={'A':'P03433','B':'O36432'}
uniprot=json.load(open(DATA/'uniprot_pa/all_results.json'))
seq_by_acc={x['primaryAccession']:x['sequence']['value'] for x in uniprot}

p=argparse.ArgumentParser(); p.add_argument('species',choices=['A','B']); args=p.parse_args(); sp=args.species
ref=seq_by_acc[refs[sp]]
indir=DATA/'ncbi_pa'/sp
files=sorted(indir.glob('*.fasta'))
if not files: raise SystemExit('no FASTA files')

unique={}
nrec=0
for f in files:
    for rec in SeqIO.parse(f,'fasta'):
        nrec+=1
        seq=str(rec.seq).upper().rstrip('*')
        if seq not in unique:
            unique[seq]={'n':0,'accessions':[],'headers':[]}
        u=unique[seq]; u['n']+=1
        if len(u['accessions'])<1000: u['accessions'].append(rec.id)
        if len(u['headers'])<20: u['headers'].append(rec.description)
print(sp,'files',len(files),'records',nrec,'unique sequences',len(unique),flush=True)

aligner=PairwiseAligner(); aligner.mode='local'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
record_counts={p:collections.Counter() for p in range(1,199)}
unique_counts={p:collections.Counter() for p in range(1,199)}
mapped_records=collections.Counter(); mapped_unique=collections.Counter()
variant_examples=collections.defaultdict(list)
start=time.time(); n_align=0

for ui,(seq,u) in enumerate(unique.items()):
    qmap={}
    if len(seq)==len(ref):
        qmap={p:p for p in range(1,199)}
    else:
        n_align+=1
        align_seq=''.join(aa if aa in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for aa in seq)
        aln=aligner.align(ref,align_seq)[0]
        rb,qb=aln.aligned
        for (rs,re_),(qs,qe) in zip(rb,qb):
            for off in range(re_-rs):
                r0=rs+off
                if r0<198:
                    qmap[int(r0+1)]=int(qs+off+1)
    for p,q in qmap.items():
        if q<1 or q>len(seq): continue
        aa=seq[q-1]
        record_counts[p][aa]+=u['n']
        unique_counts[p][aa]+=1
        mapped_records[p]+=u['n']; mapped_unique[p]+=1
        if aa!=ref[p-1] and p in {20,21,24,26,34,36,37,38,41,80,81,85,108,109,119,120,121,130,131,134,135}:
            key=(p,aa)
            for acc,h in zip(u['accessions'][:10],u['headers'][:10]):
                if len(variant_examples[key])<100:
                    variant_examples[key].append({'accession':acc,'header':h,'record_multiplicity_for_this_seq':u['n']})
    if ui%5000==0 and ui:
        print('unique',ui,'alignments',n_align,'elapsed',round(time.time()-start,1),flush=True)

rows=[]
for p in range(1,199):
    c=record_counts[p]; cu=unique_counts[p]; n=sum(c.values()); nu=sum(cu.values())
    if not n: continue
    standard={aa:k for aa,k in c.items() if aa in 'ACDEFGHIKLMNPQRSTVWY'}
    consensus=max(standard,key=standard.get) if standard else max(c,key=c.get)
    rows.append(dict(species=sp,position=p,reference_aa=ref[p-1],consensus_aa=consensus,
        n_records=n,consensus_records=c[consensus],consensus_record_freq=c[consensus]/n,
        n_unique=nu,consensus_unique=cu[consensus],consensus_unique_freq=cu[consensus]/nu,
        record_variants=';'.join(f'{aa}:{k}:{k/n:.8g}' for aa,k in c.most_common() if aa!=consensus),
        unique_variants=';'.join(f'{aa}:{k}:{k/nu:.8g}' for aa,k in cu.most_common() if aa!=consensus)))
with open(RES/f'ncbi_{sp}_pa_position_variants.csv','w',newline='') as f:
    keys=list(rows[0]); w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

special=[]
for (p,aa),exs in sorted(variant_examples.items()):
    # Locate record-weighted count from row.
    row=next(x for x in rows if x['position']==p)
    special.append(dict(species=sp,position=p,reference_aa=ref[p-1],variant=aa,
                        record_count=record_counts[p][aa],unique_count=unique_counts[p][aa],
                        record_freq=record_counts[p][aa]/sum(record_counts[p].values()),
                        examples=json.dumps(exs)))
with open(RES/f'ncbi_{sp}_special_variant_records.json','w') as f:
    json.dump(special,f,indent=2)

freqs=[r['consensus_record_freq'] for r in rows if r['n_records']>=20]
summary={'species':sp,'input_records':nrec,'unique_sequences':len(unique),'length_reference':len(ref),
         'non_exact_length_alignments':n_align,'positions':len(rows),
         'median_consensus_record_freq':statistics.median(freqs),
         'mean_consensus_record_freq':statistics.mean(freqs),
         'positions_ge95pct':sum(f>=.95 for f in freqs),'positions_ge99pct':sum(f>=.99 for f in freqs),
         'positions_100pct':sum(f==1 for f in freqs),
         'mapped_records_at_38':mapped_records[38],'mapped_unique_at_38':mapped_unique[38],
         'aa38_records':dict(record_counts[38]),'aa38_unique':dict(unique_counts[38]),
         'elapsed_sec':round(time.time()-start,1)}
(RES/f'ncbi_{sp}_sequence_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print('POCKET/SPECIAL POSITIONS')
for r in rows:
    if r['position'] in {20,21,24,26,34,36,37,38,41,80,81,85,108,109,119,120,121,130,131,134,135}:
        print(r['position'],r['reference_aa'],'n',r['n_records'],'cons',r['consensus_aa'],f"{r['consensus_record_freq']:.6f}",
              'rec_var',r['record_variants'],'| unique',r['unique_variants'])
