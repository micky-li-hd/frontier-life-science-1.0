import requests,concurrent.futures
s=requests.Session()
r=s.get('https://api.github.com/search/repositories',params={'q':'depmap','sort':'size','order':'desc','per_page':35},timeout=15)
repos=[x['full_name'] for x in r.json().get('items',[])]
def f(repo):
 try:
  j=requests.get('https://api.github.com/repos/'+repo+'/git/trees/HEAD',params={'recursive':1},timeout=20).json()
  hits=[(x['path'],x.get('size')) for x in j.get('tree',[]) if any(t in x['path'].lower() for t in ['gene_effect','geneeffect','crispr','achilles','model.csv']) and x.get('size',0)>10000 and not x['path'].endswith(('.png','.ipynb','.pdf','.html'))]
  if hits: print(repo,hits[:15],flush=True)
 except Exception as e: pass
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as e:list(e.map(f,repos))
