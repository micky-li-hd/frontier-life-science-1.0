import gzip,csv,pandas as pd,numpy as np,glob,os,re
attrs=pd.read_csv('/app/data/raw/gtex/GTEx_v8_SampleAttributesDS.txt',sep='\t',low_memory=False)
rows=[]
for p in sorted(glob.glob('/app/data/raw/gtex/gene_tpm_*.gct.gz')):
 tissue=re.search(r'v8_(.*)\.gct\.gz',os.path.basename(p)).group(1)
 with gzip.open(p,'rt') as f:
  version=f.readline(); dims=f.readline(); header=f.readline().rstrip('\n').split('\t'); samples=header[3:]
  for line in f:
   if line.startswith(('ENSG00000260944','ENSG00000100150','ENSG00000156508')):
    # SLC5A2 ENSG00000140675? check separately; better parse description
    pass
   parts=line.rstrip('\n').split('\t')
   if parts[2] in ('SLC5A2','SLC5A1','NPPB','MYH7','GAPDH'):
    gene=parts[2]; vals=np.array([float(x) for x in parts[3:]])
    for s,v in zip(samples,vals): rows.append({'tissue_file':tissue,'gene':gene,'sample':s,'tpm':v})
long=pd.DataFrame(rows)
long.to_csv('/app/analysis/tables/gtex_selected_sample_tpm_long.tsv',sep='\t',index=False)
print('rows',len(long))
for (t,g),d in long.groupby(['tissue_file','gene']):
 v=d.tpm
 print(t,g,'n',len(v),'median',v.median(),'mean',v.mean(),'q25',v.quantile(.25),'q75',v.quantile(.75),
       'max',v.max(),'n_gt0',int((v>0).sum()),'n_ge0.1',int((v>=.1).sum()),'n_ge1',int((v>=1).sum()))
