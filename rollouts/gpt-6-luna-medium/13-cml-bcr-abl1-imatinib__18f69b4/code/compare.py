import pandas as pd,numpy as np,glob,os
m=pd.concat([pd.read_csv(f,sep='\t',header=None,index_col=0).iloc[:,0].rename(os.path.basename(f)[:10]) for f in sorted(glob.glob('/app/analysis/brunello/*'))],axis=1)
pairs=[(['GSM6939410','GSM6939411'],['GSM6939418','GSM6939419']),(['GSM6939437','GSM6939438'],['GSM6939443','GSM6939444'])]
c=m.div(m.sum())*1e6
keep=np.logical_and.reduce([m[e].mean(axis=1)>=30 for e,l in pairs])
lfcs=[]
for e,l in pairs:lfcs.append(np.log2((c[l]+1).mean(axis=1)/(c[e]+1).mean(axis=1)))
z=pd.DataFrame({'K562':lfcs[0],'Jurkat':lfcs[1]})[keep]
z['gene']=z.index.str.split('_').str[0]
g=z.groupby('gene')[['K562','Jurkat']].median()
print('common guides',len(z),'genes',len(g),'ABL1 guides',len(z[z.gene=='ABL1']))
print(g.loc[['ABL1','BCR','ABL2','A1BG','POLR2A','RPA3']].round(3))
print('ABL1 K562 lower/equal genes',int((g.K562<=g.loc['ABL1','K562']).sum()),'of',len(g))
print('ABL1 difference',g.loc['ABL1','K562']-g.loc['ABL1','Jurkat'])
print(z[z.gene=='ABL1'].round(3))
