import xml.etree.ElementTree as ET, requests, time, json, os
root=ET.parse('data/raw/clinvar/esearch_KLKB1.xml').getroot()
ids=[x.text for x in root.findall('./IdList/Id')]
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'
allres={}
for i in range(0,len(ids),100):
    chunk=ids[i:i+100]
    for attempt in range(5):
        r=requests.get(base,params={'db':'clinvar','id':','.join(chunk),'retmode':'json'},timeout=120)
        if r.status_code==200:
            try:
                j=r.json(); break
            except Exception: pass
        print('retry',i,attempt,r.status_code,r.text[:100]); time.sleep(3)
    else: raise RuntimeError('failed')
    fn=f'data/raw/clinvar/esummary_KLKB1_{i}.json'
    open(fn,'w').write(json.dumps(j,indent=2))
    res=j['result']; allres.update({k:v for k,v in res.items() if k!='uids'})
    print(i,len(chunk),len(j['result']['uids']))
    time.sleep(.4)
json.dump(allres,open('data/raw/clinvar/KLKB1_esummary_all.json','w'),indent=2)
print('total',len(allres))
