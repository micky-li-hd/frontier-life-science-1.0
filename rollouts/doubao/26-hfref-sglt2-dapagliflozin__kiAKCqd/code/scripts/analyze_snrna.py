import gzip,re,csv,pandas as pd,numpy as np
genes=['SLC5A2','SLC5A1','NPPB','NPPA','MYH7','MYH6','PECAM1','DCN','CD68','RGS5','PTPRC','GAPDH']
allcell=[]; summary=[]
for group in ['Control','HF']:
    metap=f'/app/data/raw/geo/GSE161470_cell.metadata.{group}.csv.gz'
    if group=='HF': meta=pd.read_csv(metap,sep=r'\s+',quotechar='"')
    else: meta=pd.read_csv(metap)
    bcol='Barcode' if 'Barcode' in meta else 'barcode'
    meta=meta.set_index(bcol,drop=False)
    p=f'/app/data/raw/geo/GSE161470_cell.counts.{group}.txt.gz'
    found={}
    with gzip.open(p,'rt') as f:
        header=f.readline().rstrip('\n')
        if group=='Control':
            cells=next(csv.reader([header],delimiter='\t',quotechar='"'))
            cells=[x.replace('.','-',1) for x in cells]
        else:
            cells=re.findall(r'"([^"]*)"',header)
        print(group,'header cells',len(cells),'metadata',len(meta),'matched',sum(c in meta.index for c in cells),flush=True)
        missing=[c for c in cells if c not in meta.index]
        if missing: print('missing examples',missing[:5],flush=True)
        for line in f:
            if not line.startswith('"'): continue
            if group=='Control':
                parts=next(csv.reader([line],delimiter='\t',quotechar='"'))
                gene=parts[0]; vals=parts[1:]
            else:
                parts=line.replace('"','').split()
                gene=parts[0]; vals=parts[1:]
            if gene not in genes: continue
            if len(vals)!=len(cells):
                print('length mismatch',gene,len(vals),len(cells)); continue
            arr=np.array([int(float(x)) for x in vals],dtype=np.int32)
            found[gene]=arr
            for c,v in zip(cells,arr):
                if c in meta.index and v>0:
                    allcell.append({'group':group,'cell':c,'gene':gene,'count':v,'CellType':meta.loc[c,'CellType']})
    print(group,'found genes',sorted(found),flush=True)
    for gene,arr in found.items():
        for ct in meta.CellType.unique():
            idx=[i for i,c in enumerate(cells) if c in meta.index and meta.loc[c,'CellType']==ct]
            if not idx: continue
            v=arr[idx]; umi=meta.iloc[idx]['nCount_RNA'].astype(float).sum() if False else meta.loc[[cells[i] for i in idx],'nCount_RNA'].astype(float).sum()
            summary.append({'group':group,'gene':gene,'CellType':ct,'n_cells':len(idx),'total_UMI':int(v.sum()),
                'cells_positive':int((v>0).sum()),'fraction_positive':float((v>0).mean()),'max_count':int(v.max()),
                'CP10K':float(v.sum()/umi*10000) if umi>0 else np.nan})
pd.DataFrame(allcell).to_csv('/app/analysis/tables/GSE161470_positive_cell_gene_counts.tsv',sep='\t',index=False)
sdf=pd.DataFrame(summary); sdf.to_csv('/app/analysis/tables/GSE161470_snrna_by_celltype.tsv',sep='\t',index=False)
for gene in genes:
 print('\nGENE',gene)
 print(sdf[sdf.gene==gene].to_string(index=False))
