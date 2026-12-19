import pysam, pandas as pd, numpy as np, json, time
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654628/harmonised/GCST90654628.h.tsv.gz'
f=pysam.TabixFile(u,index=u+'.tbi')
print('header:',f.header)
print('contigs',f.contigs)
regions={'SLC5A2_gene':('16',31483002,31490860),'SLC5A2_500kb':('16',30983002,31990860),
         'SLC5A1_500kb':('22',31543050,32613029),'NPPA_NPPB_500kb':('1',11400000,12400000)}
# NPPA/B approximate chr1:11.9 Mb GRCh38; verify later
allout={}
for name,(chrom,start,end) in regions.items():
    t=time.time(); recs=[]
    for line in f.fetch(chrom,max(0,start),end):
        recs.append(line.rstrip('\n').split('\t'))
    print(name,chrom,start,end,'nrows',len(recs),'seconds',round(time.time()-t,1))
    if recs:
        ncol=len(recs[0]); cols=(f.header[-1].lstrip('#').split('\t') if f.header else [f'c{i}' for i in range(ncol)])
        print(' ncols',ncol,'header cols',len(cols),cols)
        if len(cols)!=ncol: cols=[f'c{i}' for i in range(ncol)]
        df=pd.DataFrame(recs,columns=cols)
        df.to_csv(f'/app/analysis/tables/GCST90654628_{name}.tsv',sep='\t',index=False)
        allout[name]=df
        # identify columns by expected order/name
        pcol='p_value' if 'p_value' in df else 'c7'
        bcol='beta' if 'beta' in df else 'c4'
        scol='standard_error' if 'standard_error' in df else 'c5'
        poscol='base_pair_location' if 'base_pair_location' in df else 'c1'
        for c in [pcol,bcol,scol,poscol]: df[c]=pd.to_numeric(df[c],errors='coerce')
        top=df.loc[df[pcol].idxmin()]
        print(' top_p',top[pcol],'position',top[poscol],'beta',top[bcol],'se',top[scol],'variant',top.iloc[8] if len(top)>8 else '')
        print(' p<5e-8',int((df[pcol]<5e-8).sum()),'p<1e-5',int((df[pcol]<1e-5).sum()),'min',df[pcol].min())
        # gene body subset if broad
        if name=='SLC5A2_500kb':
            gb=df[(df[poscol]>=31483002)&(df[poscol]<=31490860)]
            print(' gene body n',len(gb),'min p',gb[pcol].min())
            if len(gb): print(' gene top',gb.loc[gb[pcol].idxmin()].to_dict())
print('done')
