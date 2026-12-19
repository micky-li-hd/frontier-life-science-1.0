import sys,os,requests
sys.path.insert(0,'/app/analysis/lib')
import pysam
base='https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/trans_ancestry/'
name='with_BF_meta-analysis_AFR_EAS_EUR_HIS_SAS_LDL_INV_ALL_with_N_1.gz'
p='/app/data/raw/'+name
r=requests.get(base+name+'.tbi',timeout=60);print('index',r.status_code,len(r.content),flush=True);open(p+'.tbi','wb').write(r.content)
try:
 f=pysam.TabixFile(base+name,index=p+'.tbi')
 print('contigs',f.contigs[:5],flush=True)
 rows=list(f.fetch('17',40023160,40086795));print('rows',len(rows));open('/app/analysis/ldl.tsv','w').write('\n'.join(rows)+'\n')
except Exception as e: print(type(e),str(e))
