import gzip,struct,requests,zlib,io
base='https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_G6_MIGRAINE.gz'
f=io.BytesIO(gzip.open('/app/data/raw/migraine.tbi','rb').read())
def ints(n): return struct.unpack('<'+'i'*n,f.read(4*n))
magic=f.read(4); n,fmt,sc,bc,ec,meta,skip,ln=ints(8)
names=f.read(ln).rstrip(b'\0').decode().split('\0')
index={}
for name in names:
 nb,=ints(1); bins={}
 for _ in range(nb):
  b,=struct.unpack('<I',f.read(4)); nc,=ints(1)
  bins[b]=[struct.unpack('<QQ',f.read(16)) for j in range(nc)]
 ni,=ints(1); f.read(8*ni); index[name]=bins
print('index',magic,n,names)
def bins_for(a,b):
 b-=1
 return [0]+[v for off,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)] for v in range(off+(a>>shift),off+(b>>shift)+1)]
def fetch(chrom,a,b):
 chunks=sorted(set(c for k in bins_for(a-1,b) for c in index[chrom].get(k,[]) if c[0]>>16 != 37450))
 merged=[]
 for x,y in chunks:
  if merged and x>>16 <= merged[-1][1]>>16:
   merged[-1]=(merged[-1][0],max(y,merged[-1][1]))
  else: merged.append((x,y))
 out=[]
 for x,y in merged:
  start=x>>16; end=(y>>16)+65536
  r=requests.get(base,headers={'Range':f'bytes={start}-{end}'},timeout=90); r.raise_for_status()
  assert r.status_code==206,(r.status_code,len(r.content))
  data=r.content; pos=0; raw=b''
  while pos+18<=len(data):
   size=struct.unpack_from('<H',data,pos+16)[0]+1
   if pos+size>len(data): break
   block=zlib.decompress(data[pos:pos+size],31)
   lo=(x&65535) if pos==0 else 0
   hi=(y&65535) if start+pos==y>>16 else len(block)
   if start+pos <= y>>16: raw+=block[lo:hi]
   pos+=size
  for line in raw.decode().splitlines():
   v=line.split('\t')
   try:
    if v[0]==chrom and a<=int(v[1])<=b: out.append(line)
   except (ValueError,IndexError): pass
 return list(dict.fromkeys(out))
for gene,ch,a,b in [('CALCA','11',14966622,14972357),('CALCRL','2',187341946,187448506),('RAMP1','2',237858893,237923438)]:
 rows=fetch(ch,a-100000,b+100000)
 open('/app/analysis/'+gene+'.tsv','w').write('\n'.join(rows)+'\n')
 print(gene,'rows',len(rows),'sample',rows[:1])
