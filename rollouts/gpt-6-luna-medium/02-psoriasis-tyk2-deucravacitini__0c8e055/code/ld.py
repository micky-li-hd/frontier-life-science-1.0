import struct,gzip,requests,io
import numpy as np,pandas as pd
u='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
b=io.BytesIO(gzip.open('/app/data/raw/chr19.tbi','rb').read())
def ints(n):return struct.unpack('<'+'i'*n,b.read(4*n))
assert b.read(4)==b'TBI\x01'
n,fmt,cs,cb,ce,meta,skip,ln=ints(8);print('references',n,'names',b.read(ln))
beg,end=10455675,10495676
bins={0}
for offset,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
 bins.update(range(offset+(beg>>shift),offset+((end-1)>>shift)+1))
chunks=[]
for _ in range(n):
 nb=ints(1)[0]
 for j in range(nb):
  binid,nc=ints(2)
  vals=[struct.unpack('<QQ',b.read(16)) for k in range(nc)]
  if binid in bins:chunks.extend(vals)
 nl=ints(1)[0];b.read(nl*8)
lo=min(x[0] for x in chunks)>>16;hi=(max(x[1] for x in chunks)>>16)+65536
import os
if not os.path.exists('/app/data/raw/region.bgz'):
 r=requests.get(u,headers={'Range':f'bytes={lo}-{hi}'},timeout=30)
 print('range',r.status_code,len(r.content),lo,hi);assert r.status_code==206
 open('/app/data/raw/region.bgz','wb').write(r.content)
class R: pass
r=R();r.content=open('/app/data/raw/region.bgz','rb').read()
raw=gzip.decompress(r.content[:]) if False else None
# BGZF blocks are independently gzip compressed. Trim incomplete trailing block.
data=r.content;pos=0;parts=[]
while pos+18<=len(data):
 size=struct.unpack_from('<H',data,pos+16)[0]+1
 if pos+size>len(data):break
 parts.append(gzip.decompress(data[pos:pos+size]));pos+=size
lines=b''.join(parts).decode().splitlines()
panel=pd.read_csv('https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel',sep='\t')
# header sample order from first BGZF block
if not os.path.exists('/app/data/raw/header.bgz'):
 r0=requests.get(u,headers={'Range':'bytes=0-1000000'},timeout=30)
 open('/app/data/raw/header.bgz','wb').write(r0.content)
r0=R();r0.content=open('/app/data/raw/header.bgz','rb').read()
d=r0.content;pos=0;parts=[]
while pos+18<=len(d):
 size=struct.unpack_from('<H',d,pos+16)[0]+1
 if pos+size>len(d):break
 parts.append(gzip.decompress(d[pos:pos+size]));pos+=size
header=next(l for l in b''.join(parts).decode().splitlines() if l.startswith('#CHROM')).split('\t')
eur=set(panel[panel.super_pop=='EUR'].sample if False else panel.loc[panel.super_pop=='EUR','sample'])
idx=[i for i,s in enumerate(header) if i>=9 and s in eur];print('EUR samples',len(idx))
print('lines',len(lines),'firstlast',[(l.split('\t')[:3]) for l in lines[:2]+lines[-2:]]);
wanted={10352442+110676:'rs34536443',10349293+110676:'rs35251378',10355447+110676:'rs11085727',10364976+110676:'rs2304256',10359299+110676:'rs12720356'}
g={}
for l in lines:
 f=l.split('\t')
 if len(f)<10 or not f[1].isdigit() or int(f[1]) not in wanted:continue
 print('record',f[:5])
 fmt=f[8].split(':');gt=fmt.index('GT')
 v=[]
 for i in idx:
  alleles=f[i].split(':')[gt].replace('|','/').split('/')
  v.append(sum(int(x) for x in alleles) if all(x in ['0','1'] for x in alleles) else np.nan)
 g[wanted[int(f[1])]]=v
df=pd.DataFrame(g);print('variants',list(df));print('dosage r squared\n',df.corr().pow(2).round(3))
df.to_csv('/app/analysis/tables/eur_dosage.tsv',sep='\t',index=False)
