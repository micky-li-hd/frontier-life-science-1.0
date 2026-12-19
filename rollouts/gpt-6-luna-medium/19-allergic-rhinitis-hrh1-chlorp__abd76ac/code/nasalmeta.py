import requests,concurrent.futures
def f(n):
 t=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':'GSM'+str(n),'targ':'self','form':'text','view':'full'},timeout=25).text
 lines=[l.split(' = ',1)[1] for l in t.splitlines() if l.startswith('!Sample_supplementary_file_1 = ')]
 return lines[0] if lines and 'Nas' in lines[0] else ''
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: urls=[x for x in ex.map(f,range(4275611,4275646)) if x]
open('/app/analysis/nasal_urls.txt','w').write('\n'.join(urls))
print('\n'.join(urls))
