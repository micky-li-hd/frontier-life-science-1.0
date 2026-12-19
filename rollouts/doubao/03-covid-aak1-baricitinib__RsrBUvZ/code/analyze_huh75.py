import pandas as pd, numpy as np, json
p='/app/data/geo/GSE175666/GSE175666_Huh75_Brunello_Poirier_v2.xlsx'
d=pd.read_excel(p,sheet_name='Huh75_Brunello_genomewide_reads')
d=d.rename(columns={'Guide':'sgRNA','Gene Symbol':'Gene'})
mock=['Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C']
comps={
 'SARS2_37C_vs_mock':['Brunello_Huh75_37C_SARS-CoV2_A','Brunello_Huh75_37C_SARS-CoV2_B','Brunello_Huh75_37C_SARS-CoV2_C'],
 'SARS2_33C_vs_mock':['Brunello_Huh75_33C_SARS-CoV2_A'],
 'SARS-CoV_33C_vs_mock':['Brunello_Huh75_33C_SARS-CoV_B','Brunello_Huh75_33C_SARS-CoV_C'],
 'mock_vs_Day0':mock,
}
rows=[]
for comp,inf in comps.items():
 den=['Day0_control'] if comp=='mock_vs_Day0' else mock
 cols=inf+den
 counts=d[cols].fillna(0).astype(float)
 cpm=counts/counts.sum()*1e6
 lfc=np.log2(cpm[inf]+0.5).mean(axis=1)-np.log2(cpm[den]+0.5).mean(axis=1)
 g=d[['sgRNA','Gene']].copy(); g['lfc']=lfc; g['baseline_cpm']=cpm[den].mean(axis=1)
 gene=g.groupby('Gene').agg(median_lfc=('lfc','median'),max_baseline_cpm=('baseline_cpm','max'),n_guides=('lfc','size')).reset_index()
 gene=gene[gene.max_baseline_cpm>=1]
 gene['rank']=gene.median_lfc.rank(ascending=False,method='min').astype(int)
 gene['n_genes']=len(gene)
 gene.to_csv(f'/app/analysis/screen_results/GSE175666_Huh75_{comp}_gene_lfc.tsv',sep='\t',index=False)
 g[g.Gene=='AAK1'].to_csv(f'/app/analysis/screen_results/AAK1_GSE175666_{comp}_guides.tsv',sep='\t',index=False)
 for target in ['AAK1','ACE2','CTSL','TMPRSS2','RAB7A','ATP6V0D1','PIK3C3','NRP1','BSG']:
  r=gene[gene.Gene==target]
  if len(r):
   x=r.iloc[0]
   rows.append(dict(comparison=comp,gene=target,median_lfc=x.median_lfc,rank=x['rank'],n_genes=x.n_genes,n_guides=x.n_guides,max_baseline_cpm=x.max_baseline_cpm))
print(pd.DataFrame(rows).to_string(index=False))
print('\nAAK1 raw and LFC:')
print(g[d.Gene=='AAK1'].to_string(index=False))
