import numpy as np,pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist
from rdkit import Chem
a=pd.read_csv('oa.gz',sep='\t',index_col=0).drop(columns=['Average OA','Max'])
for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','PTPRC','CD68']:
 x=stats.rankdata(a.loc['CTSS']);y=stats.rankdata(a.loc[g]);z=stats.rankdata(a.loc['PTPRC'])
 Z=np.column_stack([np.ones(len(z)),z]);res=lambda v:v-Z@np.linalg.lstsq(Z,v,rcond=None)[0]
 print('OA partial rank PTPRC',g,round(stats.pearsonr(res(x),res(y)).statistic,3))
p=pd.read_csv('pseudobulk_cpm.csv',index_col=[0,1])
print('CTSS donor by cluster CPM\n',p.CTSS.unstack().round(1).to_string())
for g in ['RegC','FC','HTC','preHTC','ProC','EC']:
 t=p.CTSS.unstack()[[g,'HomC']].dropna()
 d=np.log2(t[g]+1)-np.log2(t.HomC+1)
 print(g,'positive',int((d>0).sum()),'of',len(d),'median',round(d.median(),3))
lines=[l for l in open('2F1G.pdb') if l.startswith('ATOM  ') and l[21]=='A' and l[16] in ' A']
r=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines])
for f in ['GNF_crystal.pdbqt','GNF_123_ex32.out.pdbqt','riluzole_123_ex32.out.pdbqt','isomer_123_ex32.out.pdbqt']:
 text=open(f).read().split('ENDMDL')[0]
 xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in text.splitlines() if l.startswith('ATOM') and l[77:79].strip()!='H'])
 d=cdist(xyz,r)
 sg=[i for i,l in enumerate(lines) if l[17:20]=='CYS' and l[22:26].strip()=='25' and l[12:16].strip()=='SG']
 print(f,'Cys25 SG min',round(d[:,sg].min(),2),'residues <4A',sorted(set(l[17:26].strip() for i,l in enumerate(lines) if d[:,i].min()<4)))
