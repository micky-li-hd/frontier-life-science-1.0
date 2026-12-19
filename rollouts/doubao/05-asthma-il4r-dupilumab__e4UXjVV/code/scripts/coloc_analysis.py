import pandas as pd, numpy as np, json, glob, os
from scipy.special import logsumexp
from pathlib import Path

def logabf(beta,se,W):
    V=np.asarray(se,float)**2
    z=np.asarray(beta,float)/np.asarray(se,float)
    r=W/(V+W)
    return 0.5*(np.log(V/(V+W)) + z*z*r)

def coloc(b1,s1,b2,s2,W1=0.15**2,W2=0.2**2,p1=1e-4,p2=1e-4,p12=1e-5):
    l1=logabf(b1,s1,W1); l2=logabf(b2,s2,W2)
    a=logsumexp(l1); b=logsumexp(l2); ab=logsumexp(l1+l2)
    # log unnormalised hypothesis weights, H0=1
    terms=np.array([0.0,np.log(p1)+a,np.log(p2)+b,
                    np.log(p1)+np.log(p2)+logsumexp(l1) + logsumexp(l2+np.log1p(-np.exp(l1+l2-ab))),
                    np.log(p12)+ab])
    # H3 formula above can lose precision when one product dominates; use direct stable formula instead.
    # sum_i BF1_i * (sum_j BF2_j - BF2_i)
    bf1=np.exp(l1-logsumexp(l1)); bf2=np.exp(l2-logsumexp(l2))
    # scaled direct: sum_i exp(l1_i) * (sum_j exp(l2_j)-exp(l2_i))
    # use log-space pairwise via total minus matched with normalized scales
    logdiff=logsumexp(l2)+np.log1p(-np.exp(ab-(a+b))) if np.isfinite(ab) else -np.inf
    # This logdiff is not valid per-i; overwrite H3 with stable pairwise enumeration in normal scaled space.
    scale1=logsumexp(l1); scale2=logsumexp(l2)
    x=np.exp(l1-scale1); y=np.exp(l2-scale2)
    distinct=float(np.sum(x[:,None]*y[None,:])-np.sum(x*y))
    h3log=np.log(p1)+np.log(p2)+scale1+scale2+np.log(max(distinct,1e-300))
    terms[3]=h3log
    norm=logsumexp(terms); pp=np.exp(terms-norm)
    top1=int(np.argmax(l1+l2))
    return {'PP.H0':pp[0],'PP.H1':pp[1],'PP.H2':pp[2],'PP.H3':pp[3],'PP.H4':pp[4],
            'nsnps':len(l1),'top_shared_index':top1,'top_shared_logBF':float(l1[top1]+l2[top1]),
            'sum_lBF1':float(a),'sum_lBF2':float(b)}

def run(df,label,start,end,W1=0.15**2,W2=0.2**2):
    d=df[(df.position>=start)&(df.position<=end)].copy()
    d=d[np.isfinite(d.e_beta)&np.isfinite(d.e_se)&np.isfinite(d.g_beta)&np.isfinite(d.g_se)]
    d=d.drop_duplicates('position')
    if len(d)<20: return None
    r=coloc(d.e_beta,d.e_se,d.g_beta,d.g_se,W1,W2)
    i=r.pop('top_shared_index')
    row=d.iloc[i]
    r.update({'dataset':label,'start':start,'end':end,'top_shared_rsid':str(row.e_rsid),'top_shared_position':int(row.position),
              'top_shared_e_beta':float(row.e_beta),'top_shared_e_p':float(row.e_p),
              'top_shared_g_beta':float(row.g_beta),'top_shared_g_p':float(row.g_p)})
    return r

if __name__=='__main__':
    # Synthetic method controls: same vs distinct signals, one trait only, null.
    rng=np.random.default_rng(20261217); n=500; se1=np.full(n,.05); se2=np.full(n,.01)
    base1=rng.normal(0,.05,n); base2=rng.normal(0,.01,n)
    def control(name,b1,b2):
        r=coloc(b1,se1,b2,se2); print('CONTROL',name,{k:round(v,6) if isinstance(v,float) else v for k,v in r.items() if k.startswith('PP')})
    control('null',base1,base2)
    only1=base1.copy(); only1[100]+=.5; control('only_trait1',only1,base2)
    only2=base2.copy(); only2[200]+=.1; control('only_trait2',base1,only2)
    same1=base1.copy(); same2=base2.copy(); same1[100]+=.5; same2[100]+=.1; control('same_signal',same1,same2)
    diff1=base1.copy(); diff2=base2.copy(); diff1[100]+=.5; diff2[200]+=.1; control('distinct_signals',diff1,diff2)
    allres=[]
    windows=[(27000000,27700000,'tested_region'),(27213462,27465558,'IL4R_TSS_pm250kb'),(27200000,27330000,'eQTL_lead_side'),(27330001,27400000,'asthma_coding_side'),(27270000,27350000,'mixed_80kb')]
    for p in sorted(glob.glob('/app/analysis/data/merged_*.tsv')):
        label=os.path.basename(p).replace('merged_','').replace('.tsv','')
        df=pd.read_csv(p,sep='\t',low_memory=False)
        for start,end,wlabel in windows:
            r=run(df,label,start,end)
            if r:
                r['window']=wlabel; allres.append(r)
    res=pd.DataFrame(allres)
    cols=['dataset','window','start','end','nsnps','PP.H0','PP.H1','PP.H2','PP.H3','PP.H4','top_shared_rsid','top_shared_position','top_shared_e_p','top_shared_g_p']
    res[cols].to_csv('/app/analysis/results/coloc_windows.tsv',sep='\t',index=False)
    show=res[(res.dataset.str.contains('blood|CD4T|Th2'))][cols]
    print(show.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
    # Prior and prior-SD sensitivity for main blood windows.
    p='/app/analysis/data/merged_GTEx_v10_blood_QTD000356.tsv'; df=pd.read_csv(p,sep='\t')
    sens=[]
    for W1 in [0.1**2,0.15**2,0.3**2]:
      for W2 in [0.1**2,0.2**2,0.4**2]:
       for p12 in [5e-6,1e-5,5e-5]:
        for start,end,w in windows[1:4]:
         d=df[(df.position>=start)&(df.position<=end)].drop_duplicates('position')
         r=coloc(d.e_beta,d.e_se,d.g_beta,d.g_se,W1,W2,p12=p12)
         sens.append({'W1sqrt':np.sqrt(W1),'W2sqrt':np.sqrt(W2),'p12':p12,'window':w,'PPH3':r['PP.H3'],'PPH4':r['PP.H4']})
    pd.DataFrame(sens).to_csv('/app/analysis/results/coloc_blood_sensitivity.tsv',sep='\t',index=False)
