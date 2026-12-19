#!/usr/bin/env python3
import h5py
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from pathlib import Path

ROOT=Path('/app');RES=ROOT/'analysis/results'
meta=pd.read_csv(RES/'lincs_level2_delta_sample_metadata.tsv',sep='\t',low_memory=False)
genes=pd.read_csv(ROOT/'analysis/data/lincs_gene_info.txt.gz',sep='\t')
gene_map=dict(zip(genes.pr_gene_id.astype(str),genes.pr_gene_symbol))
all_rows=[]
with h5py.File(ROOT/'analysis/data/GSE92742_Level2_delta.gctx','r') as f:
    col_ids=np.array([x.decode() for x in f['0/META/COL/id'][:]])
    row_ids=np.array([x.decode() for x in f['0/META/ROW/id'][:]])
    col_pos={x:i for i,x in enumerate(col_ids)}
    for (cell,time),gls in meta[meta.pert_iname=='GLS'].groupby(['cell_id','pert_time']):
        plates=gls.rna_plate.unique()
        q=meta[(meta.cell_id==cell)&(meta.pert_time==time)&(meta.rna_plate.isin(plates)) &
               ((meta.pert_iname=='GLS')|(meta.pert_type=='ctl_vector'))].copy()
        indices=sorted(q.inst_id.map(col_pos).tolist())
        q=q.set_index('inst_id').loc[col_ids[indices]].reset_index()
        values=f['0/DATA/0/matrix'][indices,:]
        expr=np.log2(np.maximum(values,0)+1)
        plate_dummies=pd.get_dummies(q.rna_plate,drop_first=True,dtype=float)
        design=pd.concat([pd.Series((q.pert_iname=='GLS').astype(float),name='GLS'),plate_dummies],axis=1)
        x=sm.add_constant(design,has_constant='add')
        for j,rid in enumerate(row_ids):
            y=expr[:,j]
            if np.std(y)<1e-8: continue
            fit=sm.OLS(y,x).fit()
            all_rows.append({'cell':cell,'time':time,'entrez':rid,'symbol':gene_map.get(rid,rid),
                            'n':len(q),'n_gls':int((q.pert_iname=='GLS').sum()),
                            'n_control':int((q.pert_type=='ctl_vector').sum()),
                            'beta':fit.params.GLS,'se':fit.bse.GLS,'t':fit.tvalues.GLS,'p':fit.pvalues.GLS,
                            'plates':';'.join(plates)})
        print(cell,time,'samples',len(q),'GLS',sum(q.pert_iname=='GLS'),'controls',sum(q.pert_type=='ctl_vector'),'plates',len(plates))
res=pd.DataFrame(all_rows)
res['q']=np.nan
for idx in res.groupby(['cell','time']).groups.values():
    idx=list(idx);res.loc[idx,'q']=multipletests(res.loc[idx,'p'],method='fdr_bh')[1]
res.to_csv(RES/'lincs_gls_shrna_signatures.tsv',sep='\t',index=False)
for (cell,time),q in res.groupby(['cell','time']):
    print('\n===',cell,time,'===')
    print('strongest up')
    print(q.sort_values('t',ascending=False).head(12)[['symbol','beta','t','p','q']].to_string(index=False))
    print('strongest down')
    print(q.sort_values('t').head(12)[['symbol','beta','t','p','q']].to_string(index=False))
    sig=q[(q.q<0.05)&(q.beta.abs()>0.2)]
    print('FDR<0.05 and |log2 effect|>0.2:',len(sig),'up',sum(sig.beta>0),'down',sum(sig.beta<0))
