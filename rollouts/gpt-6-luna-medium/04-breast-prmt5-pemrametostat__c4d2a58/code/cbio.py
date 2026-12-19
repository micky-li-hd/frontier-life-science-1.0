import requests,json,pathlib
base='https://www.cbioportal.org/api'
def post(path,body,file):
 r=requests.post(base+path,params={'projection':'DETAILED'},json=body,timeout=120); print(file,r.status_code,len(r.content));r.raise_for_status(); pathlib.Path('data/raw/'+file).write_bytes(r.content);return r.json()
for profile,genes,file in [('ccle_broad_2019_rna_seq_mrna',[2099,5925,10419],'ccle_rna.json'),('ccle_broad_2019_cna',[5925],'ccle_cna.json'),('ccle_broad_2019_protein_quantification',[5925,2099],'ccle_protein.json')]:
 post(f'/molecular-profiles/{profile}/molecular-data/fetch',{'entrezGeneIds':genes,'sampleListId':'ccle_broad_2019_all'},file)
post('/molecular-profiles/ccle_broad_2019_mutations/mutations/fetch',{'entrezGeneIds':[5925],'sampleListId':'ccle_broad_2019_sequenced'},'ccle_mut.json')
