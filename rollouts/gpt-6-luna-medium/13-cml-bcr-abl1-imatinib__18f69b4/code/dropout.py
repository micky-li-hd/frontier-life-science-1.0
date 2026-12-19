import pandas as pd,numpy as np,glob,os
files=sorted(glob.glob('/app/analysis/brunello/*'))
ds={}
for f in files:
 try:
  d=pd.read_csv(f,sep='\t',header=None,index_col=0).iloc[:,0]
  ds[os.path.basename(f)[:10]]=d
 except Exception as e: print('incomplete',os.path.basename(f),str(e)[:65])
m=pd.DataFrame(ds)
print('matrix',m.shape,'columns',m.columns.tolist())
for cell,early,late in [('K562',['GSM6939410','GSM6939411'],['GSM6939418','GSM6939419']),('Jurkat',['GSM6939437','GSM6939438'],['GSM6939443','GSM6939444'])]:
 if not set(early+late)<=set(m.columns):continue
 x=m[early+late].dropna()
 print(cell,'total reads',x.sum().astype(int).tolist(),'guides',len(x))
 cpm=x.div(x.sum())*1e6
 # pseudocount in CPM units
 lfc=np.log2((cpm[late]+1).mean(axis=1)/(cpm[early]+1).mean(axis=1))
 rep=[np.log2((cpm[l]+1)/(cpm[e]+1)) for e,l in zip(early,late)]
 tab=pd.DataFrame({'lfc':lfc,'rep1':rep[0],'rep2':rep[1],'early':x[early].mean(axis=1)})
 tab['gene']=tab.index.str.split('_').str[0]
 tab=tab[tab.early>=30]
 print('control labels',tab[tab.gene.str.contains('NTC|Non|non|CTRL|control',case=False)].gene.value_counts().head(12).to_dict())
 summary=tab.groupby('gene')[['lfc','rep1','rep2']].median()
 print('selected median guide log2 changes',summary.reindex(['ABL1','BCR','ABL2','RPA3','POLR2A','MYC','A1BG','GAPDH']).round(2).to_string())
 print('ABL1 guides',tab[tab.gene=='ABL1'].round(2).to_string())
 summary.to_csv('/app/analysis/tables/'+cell+'_dropout.csv')
