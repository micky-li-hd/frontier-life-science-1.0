#!/usr/bin/env python3
import os, json
import numpy as np
import pandas as pd

OUT='/app/analysis/screen_results'
os.makedirs(OUT,exist_ok=True)
GUIDES=['AAK1','ACE2','CTSL','TMPRSS2','RAB7A','ATP6V0D1','PIK3C3','NRP1','BSG']

def norm_counts(counts):
    counts=counts.fillna(0)
    counts=counts.astype(float)
    libsize=counts.sum(axis=0)
    cpm=counts.div(libsize,axis=1)*1e6
    return cpm,libsize

def lfc_table(df, sample_cols, control_cols, gene_col='Gene', id_col='sgRNA', pseudocount=0.5):
    counts=df[sample_cols+control_cols].copy()
    cpm,lib=norm_counts(counts)
    # Average log2 CPM across replicates. Pseudocount is on the CPM scale.
    inf=np.log2(cpm[sample_cols]+pseudocount).mean(axis=1)
    ctl=np.log2(cpm[control_cols]+pseudocount).mean(axis=1)
    out=df[[id_col,gene_col]].copy()
    out['lfc']=inf-ctl
    out['baseline_mean_cpm']=cpm[control_cols].mean(axis=1)
    out['infected_mean_cpm']=cpm[sample_cols].mean(axis=1)
    return out,lib

def summarize_guides(guides, name, comparison):
    g=guides.copy()
    # Gene median across all guides; require at least one reasonably represented control guide.
    gene=g.groupby('Gene').agg(median_lfc=('lfc','median'),mean_lfc=('lfc','mean'),
                               n_guides=('lfc','size'),
                               max_baseline_cpm=('baseline_mean_cpm','max')).reset_index()
    gene=gene[gene.max_baseline_cpm>=1].copy()
    gene['rank_desc']=gene.median_lfc.rank(ascending=False,method='min').astype(int)
    gene['n_genes']=len(gene)
    gene['percentile_desc']=100*(gene.n_genes-gene.rank_desc)/(gene.n_genes-1)
    gene=gene.sort_values('rank_desc')
    gene.to_csv(f'{OUT}/{name}_{comparison}_gene_lfc.tsv',sep='\t',index=False)
    g.to_csv(f'{OUT}/{name}_{comparison}_guide_lfc.tsv',sep='\t',index=False)
    rows=[]
    for target in GUIDES:
        r=gene[gene.Gene==target]
        if len(r):
            x=r.iloc[0]
            rows.append(dict(dataset=name,comparison=comparison,gene=target,
                median_lfc=x.median_lfc,mean_lfc=x.mean_lfc,rank=x.rank_desc,
                n_genes=x.n_genes,percentile=x.percentile_desc,n_guides=x.n_guides,
                max_baseline_cpm=x.max_baseline_cpm))
        else:
            rows.append(dict(dataset=name,comparison=comparison,gene=target,missing=True))
    return rows,gene

allrows=[]
libs={}
# GSE209750 triplicate infected vs mock
p='/app/data/geo/GSE209750_counts.txt.gz'
d=pd.read_csv(p,sep='\t')
guides,lib=lfc_table(d,['C-1','C-2','C-3'],['control1','control2','control3'])
r,gene=summarize_guides(guides,'GSE209750_A549ACE2','SARS2_vs_mock')
allrows+=r; libs['GSE209750']=lib.to_dict()
# Per-guide AAK1 detail
aak=guides[guides.Gene=='AAK1']
aak.to_csv(f'{OUT}/AAK1_GSE209750_guides.tsv',sep='\t',index=False)
# Independent recomputation of deposited MAGeCK summary is compared separately below.

# GSE197962 Calu-3
p='/app/data/geo/GSE197962_sgRNA_counts.txt.gz'
d=pd.read_csv(p,sep='\t')
for comp,inf in [('WT_vs_uninfected',['WT']),('Alpha_vs_uninfected',['Alpha_1','Alpha_2']),
                 ('Beta_vs_uninfected',['Beta_1','Beta_2'])]:
    guides,lib=lfc_table(d,inf,['Uninfected_1','Uninfected_2'])
    r,gene=summarize_guides(guides,'GSE197962_Calu3',comp)
    allrows+=r; libs['GSE197962_'+comp]=lib.to_dict()
    guides[guides.Gene=='AAK1'].to_csv(f'{OUT}/AAK1_GSE197962_{comp}_guides.tsv',sep='\t',index=False)

# GSE237122 IGROV-1, single infected and unselected library
p='/app/data/geo/GSE237122_IGROV1-Brunello-CRISPR.tsv.gz'
d=pd.read_csv(p,sep='\t')
for comp,inf in [('SARS2_vs_unselected',['SARS-CoV-2']),('OC43_vs_unselected',['HCoV-OC43'])]:
    guides,lib=lfc_table(d,inf,['Unselected IGROV-1 Brunello'])
    r,gene=summarize_guides(guides,'GSE237122_IGROV1',comp)
    allrows+=r; libs['GSE237122_'+comp]=lib.to_dict()

# GSE158298 A549-ACE2, one preinfection and two MOI arms
base='/app/data/geo/GSE158298'
arr=[]
for fn in sorted(os.listdir(base)):
    x=pd.read_csv(f'{base}/{fn}',sep='\t',header=None,names=['construct','count'],compression='gzip')
    x['sample']=fn.split('_')[1].replace('.counts.txt.gz','')
    arr.append(x)
long=pd.concat(arr)
long['sgRNA']=long.construct.str.rsplit('_',n=1).str[0]
long['Gene']=long.construct.str.rsplit('_',n=1).str[-1]
d=long.pivot_table(index=['construct','sgRNA','Gene'],columns='sample',values='count',aggfunc='sum').reset_index()
for comp,inf in [('MOI001_vs_pre',['SARS2MOI001']),('MOI03_vs_pre',['SARS2MOI03'])]:
    guides,lib=lfc_table(d,inf,['PreInfection'],id_col='construct')
    r,gene=summarize_guides(guides,'GSE158298_A549ACE2',comp)
    allrows+=r; libs['GSE158298_'+comp]=lib.to_dict()

res=pd.DataFrame(allrows)
res.to_csv(f'{OUT}/target_summary.tsv',sep='\t',index=False)
with open(f'{OUT}/library_sizes.json','w') as f: json.dump(libs,f,indent=2)
print(res[['dataset','comparison','gene','median_lfc','rank','n_genes','percentile','n_guides','max_baseline_cpm']].to_string(index=False))
print('\nLibrary sizes:')
for k,v in libs.items(): print(k,{x:int(round(y)) for x,y in v.items()})
