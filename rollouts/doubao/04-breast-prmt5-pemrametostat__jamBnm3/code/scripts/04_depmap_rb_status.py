import csv,json,re
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path('/app/analysis')

def read_selected(path, patterns):
    with open(path,newline='') as f: header=next(csv.reader(f))
    first=header[0]
    cols=[c for c in header[1:] if any(re.match(p,c) for p in patterns)]
    idx=[0]+[header.index(c) for c in cols]
    df=pd.read_csv(path,usecols=idx)
    df=df.rename(columns={df.columns[0]:'ModelID'})
    return df,cols

effect,ecols=read_selected(ROOT/'data/CRISPRGeneEffect.csv',[
    r'PRMT[0-9]+ ',r'RB1 ',r'ESR1 ',r'PGR ',r'ERBB2 ',r'MTAP ',r'CDKN2A ',r'TP53 ',
    r'CCNE1 ',r'CCND1 ',r'E2F1 ',r'MKI67 ',r'RPL8 ',r'RPL11 ',r'POLR2A ',r'PCNA ',r'MYC '])
mut,mcols=read_selected(ROOT/'data/OmicsSomaticMutationsMatrixDamaging.csv',[
    r'RB1 ',r'TP53 ',r'CDKN2A ',r'MTAP ',r'PIK3CA ',r'ESR1 ',r'GATA3 ',r'CCNE1 ',r'MYC '])
print('effect columns',effect.columns.tolist())
print('mutation columns',mut.columns.tolist())
# Simplify gene names.
def simplify(df):
    return df.rename(columns={c:c.split(' (')[0] for c in df.columns if c!='ModelID'})
effect=simplify(effect); mut=simplify(mut)
expr=pd.read_csv(ROOT/'tables/model_expression_selected.csv')
model=pd.read_csv(ROOT/'data/DepMap24Q2_Model.csv')
d=model.merge(expr.drop(columns=[c for c in model.columns if c in expr.columns and c!='ModelID'],errors='ignore'),on='ModelID',how='left') if False else expr.copy()
# expr already includes selected model metadata
d=d.merge(effect,on='ModelID',how='left',suffixes=('','_effect')).merge(mut,on='ModelID',how='left',suffixes=('','_mut'))

# Map CN profiles to models and select WGS before WES per model.
profiles=pd.read_csv(ROOT/'data/OmicsProfiles.csv')
profiles=profiles[profiles.Datatype.isin(['wgs','wes'])].copy()
profiles['rank']=profiles.Datatype.map({'wgs':0,'wes':1})
# Use one profile per model/datatype; if duplicates choose first deterministic.
profiles=profiles.sort_values(['ModelID','rank','ProfileID']).drop_duplicates('ModelID',keep='first')
seg=pd.read_csv(ROOT/'data/OmicsCNSegmentsProfile.csv')
seg=seg.merge(profiles[['ProfileID','ModelID','Datatype']],on='ProfileID',how='inner')
# RB1 MANE transcript span GRCh38: NC_000013.11:48,303,751-48,481,890 (from GFF).
rb_start,rb_end=48303751,48481890
rb=seg[(seg.Chromosome.astype(str)=='13') & (seg.End>=rb_start) & (seg.Start<=rb_end)].copy()
rb['overlap']=np.minimum(rb.End,rb_end)-np.maximum(rb.Start,rb_start)+1
rb=rb[rb.overlap>0]
# Weighted mean across overlapping segments and worst (minimum) segment.
cn=rb.groupby('ModelID').apply(lambda x:pd.Series({
    'RB1_cn_weighted':np.average(x.SegmentMean,weights=x.overlap),
    'RB1_cn_min':x.SegmentMean.min(),
    'RB1_nseg':len(x),
    'RB1_cn_datatype':','.join(sorted(x.Datatype.unique()))}),include_groups=False).reset_index()
d=d.merge(cn,on='ModelID',how='left')
d['RB1_mut_lof']=d['RB1_mut'].fillna(0) if 'RB1_mut' in d else np.nan
# If duplicate RB1 columns arose, inspect.
print('RB1 columns',[c for c in d.columns if c.startswith('RB1')])
# In original expr RB1 expression; mut merge suffix should be RB1_mut because collision? pandas suffix only if overlap, yes expression RB1 and mut RB1 -> RB1 and RB1_mut.
d['RB1_deepdel_min_le_-1']=d.RB1_cn_min<=-1.0
d['RB1_deepdel_min_le_-1.5']=d.RB1_cn_min<=-1.5
d['RB1_deepdel_min_le_-2']=d.RB1_cn_min<=-2.0
d['RB1_loss_mut_or_cn1']=(d.RB1_mut_lof>=1)|(d.RB1_cn_min<=-1.0)
d['RB1_loss_mut_or_cn15']=(d.RB1_mut_lof>=1)|(d.RB1_cn_min<=-1.5)
d['RB1_loss_mut_or_cn2']=(d.RB1_mut_lof>=1)|(d.RB1_cn_min<=-2.0)
# ER-high threshold primary 3.0 log2(TPM+1), sensitivity 2.5/3.5.
for th in [2.5,3.0,3.5]: d[f'ER_high_{th}']=d.ESR1>=th
d.to_csv(ROOT/'tables/depmap_integrated_selected.csv',index=False)
b=d[(d.OncotreeLineage=='Breast') & (d.OncotreePrimaryDisease!='Non-Cancerous')].copy()
b.to_csv(ROOT/'tables/depmap_breast_integrated.csv',index=False)
cols=['ModelID','CellLineName','OncotreeSubtype','LegacyMolecularSubtype','ESR1','PGR','RB1','RB1_mut','RB1_cn_weighted','RB1_cn_min','RB1_mut_lof','PRMT5','MTAP','CDKN2A','TP53_mut','RB1_loss_mut_or_cn1','RB1_loss_mut_or_cn15']
print('breast tumor models',len(b),'PRMT5 effect nonmissing',b.PRMT5.notna().sum(),'expression',b.ESR1.notna().sum())
print(b[cols].sort_values(['ESR1','RB1_cn_min'],ascending=[False,True]).to_string(index=False,float_format=lambda x:f'{x:.3f}'))
print('\nRB1 CN distribution quantiles',b.RB1_cn_min.quantile([0,.01,.05,.1,.25,.5,.75,.9,1]).to_dict())
print('RB1 mut counts',b.RB1_mut.value_counts(dropna=False).to_dict())
