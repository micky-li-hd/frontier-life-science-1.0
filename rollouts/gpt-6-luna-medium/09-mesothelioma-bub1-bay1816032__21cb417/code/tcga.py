import requests,json,concurrent.futures,os,time
base='https://www.cbioportal.org/api'
study='meso_tcga_pan_can_atlas_2018'
def get(p,params=None):
 for i in range(3):
  try:
   r=requests.get(base+p,params=params,timeout=25);r.raise_for_status();return r.json()
  except Exception as e:
   print(str(e)[:100],flush=True);time.sleep(1)
 return []
os.makedirs('/app/data/segments',exist_ok=True)
for gene in [699,701,4085,7272,9212,5347,4288,5111]:
 p=f'/molecular-profiles/{study}_rna_seq_v2_mrna/molecular-data'
 j=get(p,{'sampleListId':study+'_all','entrezGeneId':gene,'pageSize':1000})
 json.dump(j,open(f'/app/data/segments/gene{gene}.json','w'))
 print('gene',gene,len(j),flush=True)
samples=json.load(open('/app/analysis/samples.json'))
def f(s):
 sid=s['sampleId'];p=f'/app/data/segments/{sid}.json'
 if os.path.exists(p):return
 j=get(f'/studies/{study}/samples/{sid}/copy-number-segments',{'pageSize':20000})
 json.dump(j,open(p,'w'));print(sid,len(j),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:list(e.map(f,samples))
