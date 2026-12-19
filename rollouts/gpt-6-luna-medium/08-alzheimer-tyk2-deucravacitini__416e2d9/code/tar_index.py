import requests,tarfile,io,json,time
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/suppl/GSE352490_RAW.tar'
s=requests.Session(); off=0; out=[]
for k in range(400):
 for retry in range(4):
  try:
   r=s.get(u,headers={'Range':f'bytes={off}-{off+511}'},timeout=30)
   if r.status_code!=206 or len(r.content)!=512: raise ValueError((r.status_code,len(r.content)))
   if not any(r.content): break
   t=tarfile.TarInfo.frombuf(r.content,'utf-8','replace'); break
  except Exception as e:
   if retry==3: raise
   time.sleep(2)
 if not any(r.content): break
 out.append(dict(name=t.name,size=t.size,offset=off+512))
 off+=512+((t.size+511)//512)*512
json.dump(out,open('/app/analysis/tables/tar_index.json','w'),indent=2)
print('members',len(out));print(*out[:15],sep='\n')
