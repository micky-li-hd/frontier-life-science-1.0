import pandas as pd,numpy as np,zipfile
from scipy import stats
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
from pathlib import Path
p=Path('/app/data/raw'); o=Path('/app/analysis/tables')
m=pd.read_csv(p/'models.csv')
z=zipfile.ZipFile(p/'mutations.zip')
mu=pd.read_csv(z.open(z.namelist()[0]))
eg=mu[mu.gene_symbol.eq('EGFR')]
def classify(s):
 vals=set(s.dropna())
 if any(x=='p.L858R' for x in vals) and any(x=='p.E746_A750delELREA' for x in vals): return 'mixed'
 if any(x=='p.L858R' for x in vals): return 'L858R'
 if any(x=='p.E746_A750delELREA' for x in vals): return 'E746_A750del'
 return 'other_EGFR'
calls=eg.groupby('model_id').protein_mutation.agg(classify)
# Require at least one coding mutation in the summary to reduce unprofiled models in reference group.
meta=m[['model_id','model_name','tissue','cancer_type','cancer_type_detail']].copy()
meta['group']=meta.model_id.map(calls)
profiled=set(mu.loc[mu.coding.eq('t'),'model_id'])
meta.loc[meta.group.isna() & meta.model_id.isin(profiled),'group']='no_EGFR_call'
z=zipfile.ZipFile(p/'fitness.zip')
f=z.open(z.namelist()[0]); head=[f.readline().decode().rstrip('\n').split('\t') for _ in range(4)]
ids,src,qc=head[1:4]
records=[]
for line in f:
 parts=line.decode().rstrip('\n').split('\t')
 if parts[1] in ['EGFR','KRAS','RPL5']:
  for i in range(3,len(parts)):
   if qc[i]=='TRUE' and parts[i] not in ('','NA','NaN'):
    records.append((ids[i],src[i],parts[1],float(parts[i])))
r=pd.DataFrame(records,columns=['model_id','source','gene','fitness'])
print('QC screen records',r.shape,'sources',r.source.value_counts().to_dict())
wide=r.groupby(['model_id','gene']).fitness.mean().unstack()
d=meta.merge(wide,on='model_id',how='inner')
d.to_csv(o/'fitness_join.csv',index=False)
drug=pd.read_excel(p/'gdsc.xlsx')
drug=drug[drug.DRUG_NAME.str.lower().eq('osimertinib')].copy()
print('drug rows',len(drug), 'range',drug[['MIN_CONC','MAX_CONC','LN_IC50','RMSE']].describe().round(3).to_string())
dd=drug.groupby('SANGER_MODEL_ID')[['LN_IC50','AUC','RMSE']].mean().reset_index().rename(columns={'SANGER_MODEL_ID':'model_id'})
dd=meta.merge(dd,on='model_id')
dd.to_csv(o/'drug_join.csv',index=False)
rng=np.random.default_rng(214)
def compare(frame,col,label):
 a=frame[frame.group.isin(['L858R','E746_A750del'])][col].dropna().to_numpy()
 b=frame[frame.group.eq('no_EGFR_call')][col].dropna().to_numpy()
 if not len(a) or not len(b):return
 boot=np.median(rng.choice(a,(5000,len(a))),axis=1)-np.median(rng.choice(b,(5000,len(b))),axis=1)
 print(label,'n',len(a),len(b),'medians',np.round([np.median(a),np.median(b)],4),'median difference CI',np.round(np.quantile(boot,[.025,.975]),4),'MW two-sided p',stats.mannwhitneyu(a,b,alternative='two-sided').pvalue)
for name,frame in [('adenocarcinoma',d[d.cancer_type_detail.eq('Lung Adenocarcinoma')]),('NSCLC',d[d.cancer_type.eq('Non-Small Cell Lung Carcinoma')]),('all lung',d[d.tissue.eq('Lung')])]:
 print('\n',name,frame.group.value_counts(dropna=False).to_dict())
 for gene in ['EGFR','KRAS','RPL5']:compare(frame,gene,gene)
for name,frame in [('adenocarcinoma',dd[dd.cancer_type_detail.eq('Lung Adenocarcinoma')]),('NSCLC',dd[dd.cancer_type.eq('Non-Small Cell Lung Carcinoma')]),('all lung',dd[dd.tissue.eq('Lung')])]:
 print('\ndrug',name,frame.group.value_counts(dropna=False).to_dict())
 for col in ['LN_IC50','AUC']:compare(frame,col,col)
print('\nMutant groups separately')
print(d[d.cancer_type_detail.eq('Lung Adenocarcinoma') & d.group.isin(['L858R','E746_A750del'])][['model_name','group','EGFR','KRAS','RPL5']].to_string(index=False))
print(dd[dd.cancer_type_detail.eq('Lung Adenocarcinoma') & dd.group.isin(['L858R','E746_A750del'])][['model_name','group','LN_IC50','AUC']].to_string(index=False))
for name in ['4zau','6jx0']:
 c=MMCIF2Dict(str(p/(name+'.cif')))
 print('\nstructure',name,'connections',[(k,v) for k,v in c.items() if k.startswith('_struct_conn.') and ('dist_value' in k or 'auth_seq_id' in k or 'label_atom_id' in k)])
 keys=['group_PDB','label_comp_id','label_atom_id','auth_seq_id','auth_asym_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']
 at=pd.DataFrame({k:c['_atom_site.'+k] for k in keys})
 xyz=at[['Cartn_x','Cartn_y','Cartn_z']].astype(float).to_numpy()
 lig=at.index[at.label_comp_id.eq('YY3') & ~at.type_symbol.eq('H')]
 prot=at.index[at.group_PDB.eq('ATOM') & ~at.type_symbol.eq('H')]
 if len(lig):
  dist=cdist(xyz[lig],xyz[prot])
  ii,jj=np.unravel_index(np.argmin(dist),dist.shape)
  print('nearest heavy atoms',at.loc[lig[ii]].to_dict(),at.loc[prot[jj]].to_dict(),'distance',dist[ii,jj])
  hits=sorted(set(at.loc[prot[j]].auth_seq_id for j in np.where(dist.min(axis=0)<4)[0]),key=int)
  print('protein residue numbers within 4A',hits)
