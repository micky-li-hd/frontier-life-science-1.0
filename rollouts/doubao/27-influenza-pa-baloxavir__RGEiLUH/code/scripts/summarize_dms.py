#!/usr/bin/env python3
import csv,json,re,collections,statistics
from pathlib import Path
from Bio.Seq import Seq
ROOT=Path(__file__).resolve().parents[2]; RES=ROOT/'analysis/results'
runs=list(csv.DictReader(open(ROOT/'analysis/data/ena_PRJNA1068360_runs.tsv'),delimiter='\t'))
meta={}
for r in runs:
    alias=r['sample_alias']; m=re.search(r'Lib1-3-(.+?)-P(\d)passage-(\d)',alias)
    if not m: continue
    cond,passage,rep=m.groups()
    if cond=='NO': drug=False; dose=0.0
    else:
        drug=True
        a,b=cond.replace('nM','').split('-'); dose=float(f'{a}.{b}')
    meta[r['run_accession']]=dict(run=r['run_accession'],condition=cond,drug=drug,dose_nM=dose,
                                  passage=int(passage),replicate=int(rep),alias=alias)

def classify(codon,refcodon):
    if codon==refcodon: return 'reference'
    aa=str(Seq(codon).translate()); raa=str(Seq(refcodon).translate())
    if aa=='*': return 'nonsense'
    if aa==raa: return 'synonymous'
    return 'missense'

rows=[]; site_rows=[]
for run,m in sorted(meta.items(),key=lambda x:(x[1]['drug'],x[1]['passage'],x[1]['replicate'])):
    fp=RES/f'dms_codons/{run}_CA.json'
    if not fp.exists(): continue
    d=json.load(open(fp))
    agg=collections.defaultdict(int); covsum=0; sites=0
    per=[]
    for pos in d['positions'][:250]:
        c=pos['codon']; ref=pos['ref_codon']; cov=sum(pos['codon_counts'].values())
        if cov<100: continue
        sites+=1; covsum+=cov
        counts=collections.Counter()
        for codon,n in pos['codon_counts'].items():
            cl=classify(codon,ref); counts[cl]+=n; agg[cl]+=n
        rec={**m,'codon':c,'ref_aa':pos['ref_aa'],'coverage':cov,
             **{f'{cl}_count':counts[cl] for cl in ['reference','synonymous','missense','nonsense']},
             **{f'{cl}_freq':counts[cl]/cov for cl in ['reference','synonymous','missense','nonsense']}}
        site_rows.append(rec); per.append(rec)
    row={**m,'sites':sites,'coverage_sum':covsum}
    for cl in ['reference','synonymous','missense','nonsense']:
        row[cl+'_count']=agg[cl]
        row[cl+'_weighted_freq']=agg[cl]/covsum
        row[cl+'_median_site_freq']=statistics.median(x[f'{cl}_freq'] for x in per)
    rows.append(row)

with open(RES/'dms_sample_class_summary.csv','w',newline='') as f:
    keys=list(rows[0]); w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)
with open(RES/'dms_site_class_counts.csv','w',newline='') as f:
    keys=list(site_rows[0]); w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(site_rows)

print('SAMPLE SUMMARY')
for r in rows:
    print(r['run'],r['condition'],'P'+str(r['passage']),'rep'+str(r['replicate']),'sites',r['sites'],
          'syn_med',f"{r['synonymous_median_site_freq']:.5f}",
          'mis_med',f"{r['missense_median_site_freq']:.5f}",
          'stop_med',f"{r['nonsense_median_site_freq']:.5f}",
          'stop_weighted',f"{r['nonsense_weighted_freq']:.5f}")
