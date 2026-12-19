import xml.etree.ElementTree as ET, requests, time, json
root=ET.parse('data/raw/clinvar/esearch_KLKB1.xml').getroot()
ids=[x.text for x in root.findall('./IdList/Id')]
print('ids',len(ids))
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
out=[]
for i in range(0,len(ids),200):
    chunk=ids[i:i+200]
    for attempt in range(4):
        r=requests.get(base,params={'db':'clinvar','id':','.join(chunk),'retmode':'xml'},timeout=120)
        if r.status_code==200 and r.text.lstrip().startswith('<?xml'):
            break
        print('retry',i,attempt,r.status_code,r.text[:100]); time.sleep(3)
    r.raise_for_status()
    fn=f'data/raw/clinvar/efetch_KLKB1_{i}.xml'
    open(fn,'wb').write(r.content)
    print(fn,len(r.content))
    time.sleep(.5)
