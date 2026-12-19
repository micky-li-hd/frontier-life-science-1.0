import gzip,struct,requests,io
b=io.BytesIO(gzip.open('/app/data/raw/asthma.tbi','rb').read())
def read(fmt):return struct.unpack('<'+fmt,b.read(struct.calcsize('<'+fmt)))
assert b.read(4)==b'TBI\x01'
n,fmt,cs,cb,ce,meta,skip,ln=read('8i');names=b.read(ln).rstrip(b'\0').decode().split('\0')
lo,hi=27280000,27410000
hi-=1
bins={0}
for offset,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
 bins.update(range(offset+(lo>>shift),offset+(hi>>shift)+1))
chunks=[]
for name in names:
 nb,=read('i')
 for _ in range(nb):
  bin,nc=read('Ii')
  ch=[read('QQ') for j in range(nc)]
  if name=='16' and bin in bins:chunks.extend(ch)
 ni,=read('i');b.read(8*ni)
print('chunks',len(chunks),flush=True)
start=min(x[0]>>16 for x in chunks);end=max(x[1]>>16 for x in chunks)+65536
print('range',start,end,end-start,flush=True)
u='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-495-both_sexes.tsv.bgz'
r=requests.get(u,headers={'Range':f'bytes={start}-{end-1}'},timeout=90);print(r.status_code,len(r.content),flush=True);r.raise_for_status()
assert r.status_code==206
# gzip supports concatenated BGZF members; last block may be truncated
z=gzip.GzipFile(fileobj=io.BytesIO(r.content));out=open('/app/analysis/tables/asthma_region.tsv','w');count=0
try:
 for raw in z:
  v=raw.decode().rstrip().split('\t')
  try:
   if v[0]=='16' and lo<=int(v[1])<=hi:
    out.write(raw.decode());count+=1
  except (ValueError,IndexError):pass
except EOFError:pass
out.close();print('rows',count)
