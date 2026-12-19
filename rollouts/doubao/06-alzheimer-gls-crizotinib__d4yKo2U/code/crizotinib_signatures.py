#!/usr/bin/env python3
import csv, gzip, sqlite3
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
import scipy.stats as st
from statsmodels.stats.multitest import multipletests
from ad_stage_analysis import read_matrix, maybe_log2, load_gene_info, probe_map, prepare_expression

ROOT=Path('/app');GEO=ROOT/'analysis/data/geo';RES=ROOT/'analysis/results';CACHE=ROOT/'analysis/cache'
gene_info=load_gene_info()
platform_rows=[]
with gzip.open(GEO/'GPL10558.soft.gz','rt',errors='replace') as handle:
    for line in handle:
        if line.startswith('!platform_table_begin'):
            header=next(handle).rstrip('\n').split('\t')
            id_idx=header.index('ID'); symbol_idx=header.index('Symbol')
            for line in handle:
                if line.startswith('!platform_table_end'): break
                values=next(csv.reader([line],delimiter='\t',quotechar='"'))
                if len(values)>symbol_idx and values[symbol_idx]:
                    platform_rows.append((values[id_idx],values[symbol_idx]))
            break
ill=pd.DataFrame(platform_rows,columns=['probe_id','symbol']).drop_duplicates()
rows=[];gls_rows=[];exprs={}

def run(expr,meta,dataset,contrast,design_cols,treated_col='treated'):
    work=meta[design_cols].copy()
    for c in design_cols:
        if c!='cell': work[c]=pd.to_numeric(work[c],errors='coerce')
    work=work.dropna()
    ids=work.index
    xdf=pd.get_dummies(work,drop_first=True,dtype=float)
    xdf=sm.add_constant(xdf,has_constant='add')
    x=xdf.to_numpy(dtype=float)
    y=expr.loc[:,ids].to_numpy(dtype=float)
    xtx_inv=np.linalg.pinv(x.T@x)
    coef=xtx_inv@x.T@y.T
    resid=y.T-x@coef
    df=max(x.shape[0]-x.shape[1],1)
    sigma2=(resid**2).sum(axis=0)/df
    term_idx=list(xdf.columns).index(treated_col)
    se=np.sqrt(np.maximum(sigma2*xtx_inv[term_idx,term_idx],1e-30))
    beta=coef[term_idx]
    tval=beta/se
    pval=2*st.t.sf(np.abs(tval),df)
    for j,gene in enumerate(expr.index):
        rows.append({'dataset':dataset,'contrast':contrast,'gene':gene,'n':len(ids),
                     'beta':beta[j],'se':se[j],'t':tval[j],'p':pval[j]})
    if 'GLS' in expr.index:
        j=list(expr.index).index('GLS')
        gls_rows.append({'dataset':dataset,'contrast':contrast,'n':len(ids),'beta':beta[j],
                         'se':se[j],'t':tval[j],'p':pval[j]})
    exprs[dataset+'_'+contrast]=expr

for acc in ['GSE77320','GSE59340','GSE59342']:
    raw=maybe_log2(read_matrix(GEO/f'{acc}_series_matrix.txt.gz'),acc)
    expr,_=prepare_expression(raw,ill,acc)
    meta=pd.read_csv(RES/f'{acc}_full_metadata.tsv',sep='\t').set_index('gsm').loc[expr.columns]
    if acc=='GSE77320':
        meta['treated']=meta['treated with'].str.contains('crizotinib',case=False).astype(int)
        meta['cell']=meta['cell line']
        run(expr,meta,acc,'crizotinib_1uM_24h_all_cells',['treated','cell'])
        for cell in meta.cell.unique():
            ids=meta.index[meta.cell==cell]
            run(expr[ids],meta.loc[ids],acc,f'crizotinib_1uM_24h_{cell}',['treated'])
    else:
        title=meta.title.str.lower()
        meta['treatment']=np.select([title.str.contains('crizotinib_8h'),title.str.contains('crizotinib_24h'),title.str.contains('contr')],
                                    ['crizo8','crizo24','control'],default='other')
        for group in ['crizo8','crizo24']:
            ids=meta.index[meta.treatment.isin([group,'control'])]
            m=meta.loc[ids].copy();m['treated']=(m.treatment==group).astype(int)
            run(expr[ids],m,acc,group,['treated'])

# Cufflinks FPKM files from GSE93124.
meta=pd.read_csv(RES/'GSE93124_full_metadata.tsv',sep='\t').set_index('gsm')
fpkms={}
for gsm in meta.index:
    d=pd.read_csv(GEO/f'{gsm}_fpkm.tsv.gz',sep='\t')
    d=d[['external_gene_id','FPKM']].dropna()
    d=d.sort_values('FPKM',ascending=False).drop_duplicates('external_gene_id')
    fpkms[gsm]=d.set_index('external_gene_id').FPKM
fpkm=pd.DataFrame(fpkms)
expr=np.log2(fpkm+1)
expr=expr[~expr.index.duplicated(keep='first')]
expr.to_pickle(CACHE/'GSE93124_gene_log2fpkm.pkl')
meta['treated']=(meta.agent=='(R)-crizotinib').astype(int)
run(expr,meta,'GSE93124','crizotinib_2uM_72h_SW480',['treated'])

res=pd.DataFrame(rows)
res['q_within_contrast']=np.nan
for idx in res.groupby(['dataset','contrast']).groups.values():
    idx=[i for i in idx if np.isfinite(res.loc[i,'p'])]
    if idx:
        res.loc[idx,'q_within_contrast']=multipletests(res.loc[idx,'p'],method='fdr_bh')[1]
res.to_csv(RES/'crizotinib_signatures.tsv',sep='\t',index=False)
pd.DataFrame(gls_rows).to_csv(RES/'crizotinib_gls_expression_effects.tsv',sep='\t',index=False)
print('signature rows',res.shape)
print('\nGLS EXPRESSION\n',pd.DataFrame(gls_rows).to_string(index=False))
for (ds,co),q in res.groupby(['dataset','contrast']):
    sig=q[(q.q_within_contrast<0.05)&(q.beta.abs()>0.2)]
    print('\n===',ds,co,'genes',len(q),'FDR sig',len(sig),'===')
    print('UP\n',q.sort_values('t',ascending=False).head(8)[['gene','beta','t','p','q_within_contrast']].to_string(index=False))
    print('DOWN\n',q.sort_values('t').head(8)[['gene','beta','t','p','q_within_contrast']].to_string(index=False))
# Cross-study concordance of common-gene t statistics.
key=res[['dataset','contrast','gene','t']].copy();key['signature']=key.dataset+'|'+key.contrast
wide=key.pivot_table(index='gene',columns='signature',values='t',aggfunc='first')
corr=wide.corr(method='spearman',min_periods=1000)
corr.to_csv(RES/'crizotinib_signature_spearman.tsv',sep='\t')
print('\nCROSS STUDY SPEARMAN\n',corr.round(3).to_string())
