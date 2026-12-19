import zlib,os,csv,collections,math
d=zlib.decompressobj(31);tail=b''; counts=collections.Counter(); selected=[];header=None
for i in range(60):
 p=f'/app/analysis/part{i:03}'
 if not os.path.exists(p):print('missing part',i);break
 b=tail+d.decompress(open(p,'rb').read())
 lines=b.split(b'\n');tail=lines.pop()
 for line in lines:
  a=line.decode().split('\t')
  if header is None: header=a;print('header',header);continue
  if len(a)<20:continue
  chrom=a[2];counts[chrom]+=1
  if chrom=='16' and 30983002<=int(a[3])<=31990860:
   selected.append(a)
print('chrom counts',counts)
print('regional',len(selected))
for lo,hi in [(31483002,31490860),(31433002,31540860),(30983002,31990860)]:
 rows=[a for a in selected if lo<=int(a[3])<=hi and a[19] not in ['NA','']]
 rows.sort(key=lambda a:float(a[19]))
 print(lo,hi,len(rows),'top',[(a[1],a[3],a[17],a[18],a[19]) for a in rows[:8]])
with open('/app/analysis/hf_region.tsv','w') as f:
 f.write('\t'.join(header)+'\n');f.writelines('\t'.join(a)+'\n' for a in selected)
