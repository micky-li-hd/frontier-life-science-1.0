import pysam,time,csv,json,sys
from pathlib import Path
BASE='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats'
GENE='ENSG00000077238'
cols=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','molecular_trait_object_id','gene_id','median_tpm','rsid']
datasets={
 'Schmiedel_Th2_memory_QTD000454':('QTS000026','QTD000454'),
 'DICE_Th2_QTD001017':('QTS000056','QTD001017'),
 'GTEx_v10_lung_QTD000271':('QTS000015','QTD000271'),
 'GTEx_v10_blood_QTD000356':('QTS000015','QTD000356'),
 'BLUEPRINT_CD4T_QTD000031':('QTS000002','QTD000031'),
 'Schmiedel_Th1_QTD000449':('QTS000026','QTD000449'),
 'Schmiedel_Th17_QTD000444':('QTS000026','QTD000444'),
 'Schmiedel_CD4_activated_QTD000484':('QTS000026','QTD000484'),
 'OneK1K_CD4_TEM_QTD000892':('QTS000048','QTD000892'),
 'Natri_lung_interstitial_mac_QTD000925':('QTS000051','QTD000925'),
}
selected=sys.argv[1:] or list(datasets)
summary={}
for name in selected:
 study,dataset=datasets[name]
 url=f'{BASE}/{study}/{dataset}/{dataset}.all.tsv.gz'
 out=Path(f'/app/analysis/data/eqtl_{name}_IL4R.tsv')
 print('FETCH',name,flush=True); t=time.time()
 try:
  f=pysam.TabixFile(url)
  n=0; variants=set(); minp=1
  with out.open('w',newline='') as h:
   w=csv.writer(h,delimiter='\t'); w.writerow(cols)
   for row in f.fetch('16',27000000,27700000):
    a=row.split('\t')
    if a[0]!=GENE and a[15]!=GENE: continue
    if len(a)!=19: raise ValueError(f'fields {len(a)}')
    w.writerow(a); n+=1; variants.add(a[5]); minp=min(minp,float(a[8]))
  summary[name]={'rows':n,'unique_variants':len(variants),'min_p':minp,'seconds':round(time.time()-t,2),'file':str(out)}
  print(summary[name],flush=True)
 except Exception as e:
  summary[name]={'error':repr(e),'seconds':round(time.time()-t,2)}
  print('ERROR',repr(e),flush=True)
 time.sleep(1.5)
Path('/app/analysis/results/eqtl_fetch_summary.json').write_text(json.dumps(summary,indent=2))
