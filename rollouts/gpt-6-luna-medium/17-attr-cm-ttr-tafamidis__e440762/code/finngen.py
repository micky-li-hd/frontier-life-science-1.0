import requests,gzip,struct,pathlib,io
base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_E4_AMYLNAS.gz'
p=pathlib.Path('/app/data/raw/finngen_full.tbi')
if not p.exists():
 r=requests.get(base+'.tbi',timeout=60);r.raise_for_status();p.write_bytes(r.content)
f=io.BytesIO(gzip.decompress(p.read_bytes()))
def unpack(fmt):return struct.unpack(fmt,f.read(struct.calcsize(fmt)))
assert f.read(4)==b'TBI\x01'
n,fmt,seq,beg,end,meta,skip,l=unpack('<8i')
names=f.read(l).rstrip(b'\0').decode().split('\0')
print('index chromosomes',names,'format',fmt)
lo,hi=31557008-1,31606585
def bins(b,e):
 e-=1
 out={0}
 for off,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
  out.update(range(off+(b>>shift),off+(e>>shift)+1))
 return out
wanted=bins(lo,hi);chunks=[]
for name in names:
 nb,=unpack('<i')
 for _ in range(nb):
  binid,nc=unpack('<Ii')
  cs=[unpack('<QQ') for j in range(nc)]
  if name in ['18','chr18'] and binid in wanted:chunks.extend(cs)
 ni,=unpack('<i');linear=[unpack('<Q')[0] for j in range(ni)]
 if name in ['18','chr18'] and chunks:
  minoff=linear[lo>>14] if (lo>>14)<len(linear) else 0
  chunks=[(max(a,minoff),b) for a,b in chunks if b>minoff]
print('chunks',len(chunks))
# Merge virtual intervals
merged=[]
for a,b in sorted(chunks):
 if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
 else:merged.append((a,b))
print('merged',len(merged))
def blockdata(a,b):
 start=a>>16;end=(b>>16)+65536
 r=requests.get(base,headers={'Range':f'bytes={start}-{end-1}'},timeout=90);assert r.status_code==206
 data=r.content
 # gzip handles concatenated BGZF blocks; trim virtual offset in decompressed first block
 out=gzip.decompress(data[:]) if False else None
 pos=0;parts=[]
 while pos+18<=len(data):
  size=struct.unpack_from('<H',data,pos+16)[0]+1
  if pos+size>len(data):break
  block=gzip.decompress(data[pos:pos+size])
  absolute=start+pos
  if absolute==(a>>16):block=block[a&65535:]
  if absolute==(b>>16):
   block=block[:b&65535];parts.append(block);break
  parts.append(block);pos+=size
 return b''.join(parts)
lines=set()
for a,b in merged:
 for line in blockdata(a,b).decode().splitlines():
  cols=line.split('\t')
  if len(cols)>4 and cols[0] in ['18','chr18']:
   try:
    if lo<int(cols[1])<=hi:lines.add(line)
   except ValueError:pass
path=pathlib.Path('/app/analysis/tables/finngen_ttr.tsv')
path.write_text('\n'.join(sorted(lines,key=lambda l:int(l.split('\t')[1])))+'\n')
print('region rows',len(lines))
head=gzip.decompress(open('/app/data/raw/finngen_head.bgz','rb').read()) if False else None
# Read first complete BGZF block for header
hp=pathlib.Path('/app/data/raw/finngen_head.bgz')
if not hp.exists():
 r=requests.get(base,headers={'Range':'bytes=0-65535'},timeout=60);assert r.status_code==206;hp.write_bytes(r.content)
b=hp.read_bytes();size=struct.unpack_from('<H',b,16)[0]+1
print('header',gzip.decompress(b[:size]).decode().splitlines()[0])
print('lowest p rows')
def pv(l):
 try:return float(l.split('\t')[6])
 except:return 1
for l in sorted(lines,key=pv)[:8]:print(l[:300])

import csv
records=list(csv.reader(path.open(),delimiter='\t'))
print('region minimum p',min(float(r[6]) for r in records),'genome-wide threshold count',sum(float(r[6])<5e-8 for r in records))
for pos in [31592974,31598655]:
 print('rows at queried position',pos,sum(int(r[1])==pos for r in records))
