exec(open('analysis/cbio.py').read().split('for profile,genes,file')[0])
for profile,genes,file in [('ccle_broad_2025_rna_seq_mrna',[2099,5925,10419],'ccle25_rna.json'),('ccle_broad_2025_log2CNA',[5925],'ccle25_cna.json')]:
 post(f'/molecular-profiles/{profile}/molecular-data/fetch',{'entrezGeneIds':genes,'sampleListId':'ccle_broad_2025_all'},file)
post('/molecular-profiles/ccle_broad_2025_mutations/mutations/fetch',{'entrezGeneIds':[5925],'sampleListId':'ccle_broad_2025_sequenced'},'ccle25_mut.json')
