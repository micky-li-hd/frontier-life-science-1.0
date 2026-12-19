from pathlib import Path
import gzip,re,csv,json
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path('/app/analysis')
# Map versioned RefSeq transcript accessions to gene symbols from GRCh38 GFF.
tx2gene={}; base2gene={}
with gzip.open(ROOT/'data/GRCh38_refseq.gff.gz','rt') as fh:
    for line in fh:
        if line.startswith('#'): continue
        parts=line.rstrip('\n').split('\t')
        if len(parts)<9 or parts[2] not in ('mRNA','RNA','transcript'): continue
        attr=parts[8]
        mt=re.search(r'(?:^|;)transcript_id=([^;]+)',attr)
        mg=re.search(r'(?:^|;)gene=([^;]+)',attr)
        if not mt or not mg: continue
        tx=mt.group(1); gene=mg.group(1)
        tx2gene[tx]=gene
        base=tx.split('.')[0]
        if base in base2gene and base2gene[base]!=gene:
            base2gene[base]='AMBIGUOUS'
        else: base2gene[base]=gene

files=sorted(list((ROOT/'data/GSE236498_counts').glob('*.gz'))+list((ROOT/'data/GSE236499_counts').glob('*.gz')))
series=[]; matrices={}; map_stats=[]
for fp in files:
    gsm=fp.name.split('_')[0]
    gse='GSE236498' if 'GSE236498' in str(fp) else 'GSE236499'
    meta=pd.read_csv(ROOT/'tables'/f'{gse}_sample_metadata.tsv',sep='\t').set_index('GSM')
    title=meta.loc[gsm,'title']
    char=meta.loc[gsm,'characteristics']
    cell='MCF7' if 'MCF-7' in title else 'T47D'
    if gse=='GSE236498':
        genotype='RBKO' if 'RBKO' in title else 'WT'
        treatment='none'; comparison='genotype'
    else:
        genotype='RBKO'; treatment='siPRMT5' if 'siPRMT5' in title else 'siNG'; comparison='knockdown'
    counts={}; total=0; mapped=0; exact=0; base=0; unmatched=0
    with gzip.open(fp,'rt') as fh:
        for line in fh:
            if line.startswith('N_'): continue
            p=line.rstrip().split('\t')
            if len(p)<2: continue
            tx=p[0]
            try: c=int(p[1])
            except ValueError: continue
            total+=c
            gene=tx2gene.get(tx)
            if gene is not None: exact+=1
            else:
                gene=base2gene.get(tx.split('.')[0])
                if gene and gene!='AMBIGUOUS': base+=1
            if not gene or gene=='AMBIGUOUS':
                unmatched+=c; continue
            mapped+=c
            counts[gene]=counts.get(gene,0)+c
    sid=gsm
    series.append(dict(sample=sid,gsm=gsm,gse=gse,title=title,cell=cell,genotype=genotype,treatment=treatment))
    matrices[sid]=counts
    map_stats.append(dict(sample=sid,rows_total=total,counts_total=total,counts_mapped=mapped,counts_unmatched=unmatched,exact_rows=exact,base_rows=base))

meta=pd.DataFrame(series).set_index('sample')
counts=pd.DataFrame(matrices).fillna(0).astype(int)
counts=counts.loc[counts.sum(axis=1)>0]
counts.to_csv(ROOT/'tables/geo236498_236499_gene_counts.csv')
meta.to_csv(ROOT/'tables/geo236498_236499_sample_groups.csv')
pd.DataFrame(map_stats).to_csv(ROOT/'tables/geo_count_mapping_qc.csv',index=False)
print('transcript map',len(tx2gene),'base map',len(base2gene))
print('genes',counts.shape,'samples',counts.shape[1])
print(pd.DataFrame(map_stats)[['sample','counts_total','counts_mapped','counts_unmatched']].to_string(index=False))

lib=counts.sum(axis=0)
cpm=counts.div(lib,axis=1)*1e6
logcpm=np.log2(cpm+1)
logcpm.to_csv(ROOT/'tables/geo236498_236499_log2cpm.csv')

def compare(cell, kind):
    if kind=='genotype':
        a=meta.index[(meta.cell==cell)&(meta.gse=='GSE236498')&(meta.genotype=='RBKO')]
        b=meta.index[(meta.cell==cell)&(meta.gse=='GSE236498')&(meta.genotype=='WT')]
        label='RBKO_vs_WT'
    else:
        a=meta.index[(meta.cell==cell)&(meta.gse=='GSE236499')&(meta.treatment=='siPRMT5')]
        b=meta.index[(meta.cell==cell)&(meta.gse=='GSE236499')&(meta.treatment=='siNG')]
        label='siPRMT5_vs_siNG_in_RBKO'
    rows=[]
    for gene in counts.index:
        x=logcpm.loc[gene,a].astype(float).values; y=logcpm.loc[gene,b].astype(float).values
        # Only test genes with >=1 CPM in at least 3 samples of either group.
        if (cpm.loc[gene,list(a)+list(b)]>=1).sum()<3: continue
        t,p=stats.ttest_ind(x,y,equal_var=False)
        rows.append(dict(gene=gene,log2FC=float(x.mean()-y.mean()),mean_A=float(x.mean()),mean_B=float(y.mean()),t=float(t),p=float(p)))
    res=pd.DataFrame(rows)
    # BH
    p=res.p.values; order=np.argsort(p); q=np.empty_like(p); ranked=p[order]*len(p)/np.arange(1,len(p)+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1]; q[order]=np.minimum(ranked,1)
    res['q_BH']=q
    res=res.sort_values('p')
    out=ROOT/'results'/f'geo_{cell}_{label}.csv'
    res.to_csv(out,index=False)
    print('\n',cell,label,'tested',len(res),'FDR<0.05',int((res.q_BH<.05).sum()))
    for g in ['RB1','PRMT5','ESR1','PGR','MKI67','CCNE1','E2F1','MTAP','CDKN2A']:
        z=res[res.gene==g]
        if len(z): print(z[['gene','log2FC','mean_A','mean_B','p','q_BH']].to_string(index=False))
    print('top 12 by p')
    print(res.head(12)[['gene','log2FC','p','q_BH']].to_string(index=False))

for cell in ['MCF7','T47D']:
    compare(cell,'genotype'); compare(cell,'knockdown')
