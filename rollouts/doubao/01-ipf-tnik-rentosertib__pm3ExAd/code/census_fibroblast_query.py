#!/usr/bin/env python3
import cellxgene_census, pandas as pd, numpy as np, time, json
from pathlib import Path
D='f14bc322-1322-4184-8d16-409557525ea5'
genes=['TNIK','COL1A1','COL1A2','COL3A1','FN1','ACTA2','TAGLN','POSTN','DCN','LUM','PDGFRA','CTHRC1','MMP7']
out=Path('analysis/output'); out.mkdir(exist_ok=True)
obs=pd.read_parquet('analysis/data/census_ild_normal_obs_min.parquet')
types=['adventitial fibroblast','alveolar type 1 fibroblast cell','myofibroblast cell','smooth muscle cell','pericyte']
sel=obs[obs.cell_type.isin(types)].copy()
print('selected cells',sel.shape,sel.cell_type.value_counts().to_dict(),flush=True)
coords=np.sort(sel.soma_joinid.astype(np.int64).unique())
print('coords',len(coords),coords[:3],coords[-3:],flush=True)
t=time.time()
with cellxgene_census.open_soma(census_version='latest') as c:
    var=c['census_data']['homo_sapiens']['ms']['RNA']['var'].read(
        value_filter="feature_name in ["+','.join(repr(g) for g in genes)+"]",
        column_names=['soma_joinid','feature_id','feature_name']).concat().to_pandas()
    print('var',var.shape,var.to_string(index=False),flush=True)
    var_coords=np.sort(var.soma_joinid.astype(np.int64).unique())
    adata=cellxgene_census.get_anndata(
        c,'homo_sapiens',obs_coords=coords,var_coords=var_coords,X_name='raw',
        obs_column_names=['soma_joinid','raw_sum'],
        var_column_names=['soma_joinid','feature_id','feature_name'])
print('anndata',adata.shape,'seconds',time.time()-t,flush=True)
print('X',type(adata.X),adata.X.dtype,adata.X.nnz if hasattr(adata.X,'nnz') else '',flush=True)
adata.write_h5ad('analysis/data/census_mesenchymal_selected.h5ad')
var.to_csv(out/'census_selected_var.csv',index=False)
print(adata.obs.head(),flush=True)
