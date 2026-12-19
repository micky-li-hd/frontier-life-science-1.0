#!/usr/bin/env python3
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA=Path('/app/analysis/data')
RES=DATA.parent/'results'
RES.mkdir(exist_ok=True)

counts=pd.read_csv(DATA/'GSE216458_rawcounts.csv.gz')
counts=counts.groupby('Symbol',sort=False).sum(numeric_only=True)
print('raw genes',len(counts),'samples',counts.shape[1])

def parse_sample(name):
    patterns=[
        ('IL1B_IL23','_IL1b_2_5ng_ml_IL23_100ng_ml_'),
        ('IL12','_IL12_50ng_ml_'),
        ('IL1B','_IL1b_2_5ng_ml_'),
        ('IL23','_IL23_100ng_ml_'),
        ('UNSTIM','_Unstimulated_'),
    ]
    treatment=None
    for candidate,token in patterns:
        if token in name:
            treatment=candidate
            donor=name.split(token)[0]
            break
    if treatment is None:
        raise ValueError(name)
    if donor.startswith('HC'):
        genotype='HC'
    elif donor.startswith('TYK2_P1104A'):
        genotype='TYK2_P1104A'
    elif donor=='TYK2':
        genotype='TYK2_NULL'
    elif donor.startswith('IL23R_R381Q'):
        genotype='IL23R_R381Q'
    elif donor.startswith('IL12RB1'):
        genotype='IL12RB1_NULL'
    else:
        genotype='OTHER'
    return donor,genotype,treatment

ann=[]
for name in counts.columns:
    donor,genotype,treatment=parse_sample(name)
    sample_s=re.search(r'_S(\d+)$',name)
    ann.append({'column':name,'donor':donor,'genotype':genotype,'treatment':treatment,'lane_sample':sample_s.group(1) if sample_s else None})
ann=pd.DataFrame(ann)
ann.to_csv(DATA/'GSE216458_sample_annotation.tsv',sep='\t',index=False)
print(ann.groupby(['genotype','treatment']).size().unstack(fill_value=0).to_string())
assert ann.groupby('donor').treatment.nunique().max()==5

# DESeq-style median-ratio size factors on genes positive in every sample.
positive=(counts>0).all(axis=1)
gm=np.exp(np.log(counts.loc[positive]).mean(axis=1))
ratios=counts.loc[positive].div(gm,axis=0)
sf=ratios.median(axis=0)
print('size factors',sf.describe().to_dict())
norm=counts.div(sf,axis=1)
lib=norm.sum(axis=0)
logcpm=np.log2(norm.div(lib,axis=1)*1e6+1)
logcpm=logcpm.loc[(counts.div(counts.sum(axis=0),axis=1)*1e6>1).sum(axis=1)>=5]
print('filtered genes',len(logcpm))
logcpm.to_csv(DATA/'GSE216458_log2cpm_median_ratio.tsv',sep='\t')

# donor x treatment response matrices
responses={}
for treatment in ['IL23','IL12','IL1B','IL1B_IL23']:
    recs=[]
    for donor,g in ann.groupby('donor'):
        columns={r.treatment:r.column for r in g.itertuples()}
        if treatment not in columns or 'UNSTIM' not in columns:
            continue
        value=logcpm[columns[treatment]]-logcpm[columns['UNSTIM']]
        recs.append((donor,g.genotype.iloc[0],value))
    mat=pd.DataFrame({donor:value for donor,geno,value in recs})
    meta=pd.DataFrame({'donor':[d for d,g,v in recs],'genotype':[g for d,g,v in recs]}).set_index('donor')
    responses[treatment]=(mat,meta)

# IL23 effect incremental to IL1B: combination minus IL1B.
recs=[]
for donor,g in ann.groupby('donor'):
    columns={r.treatment:r.column for r in g.itertuples()}
    if 'IL1B_IL23' in columns and 'IL1B' in columns:
        value=logcpm[columns['IL1B_IL23']]-logcpm[columns['IL1B']]
        recs.append((donor,g.genotype.iloc[0],value))
mat=pd.DataFrame({donor:value for donor,geno,value in recs})
meta=pd.DataFrame({'donor':[d for d,g,v in recs],'genotype':[g for d,g,v in recs]}).set_index('donor')
responses['IL23_INCREMENT_IL1B']=(mat,meta)

summary=[]
signature_rows=[]
for treatment,(mat,meta) in responses.items():
    hc=meta.index[meta.genotype=='HC']
    variant=meta.index[meta.genotype=='TYK2_P1104A']
    null=meta.index[meta.genotype=='TYK2_NULL']
    hc_values=mat[hc]
    mean=hc_values.mean(axis=1)
    tstat,pval=stats.ttest_1samp(hc_values,0,axis=1)
    # BH
    order=np.argsort(pval)
    q=np.empty_like(pval)
    ranked=pval[order]*len(pval)/np.arange(1,len(pval)+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1]
    q[order]=np.minimum(ranked,1)
    stat=pd.DataFrame({'gene':mat.index,'hc_mean_logFC':mean.values,'hc_t':tstat,'hc_p':pval,'hc_q':q})
    # Induced control signatures; vary size and effect threshold.
    induced=stat[(stat.hc_q<0.01)&(stat.hc_mean_logFC>0.5)].sort_values('hc_t',ascending=False)
    for ntop in [20,50,100]:
        genes=induced.head(ntop).gene.tolist()
        if len(genes)<5:
            continue
        hc_score=mat.loc[genes,hc].mean(axis=0)
        var_score=mat.loc[genes,variant].mean(axis=0)
        null_score=mat.loc[genes,null].mean(axis=0) if len(null) else pd.Series(dtype=float)
        if len(variant)>=2:
            test=stats.ttest_ind(var_score.values,hc_score.values,equal_var=False)
            vp=test.pvalue
        else:
            vp=np.nan
        hc_mu=hc_score.mean(); hc_sd=hc_score.std(ddof=1)
        summary.append({
            'contrast':treatment,'signature_n':ntop,'genes_available':len(genes),
            'HC_n':len(hc),'P1104A_n':len(variant),
            'HC_score_mean':hc_mu,'HC_score_sd':hc_sd,
            'P1104A_score_mean':var_score.mean(),'P1104A_min':var_score.min(),'P1104A_max':var_score.max(),
            'P1104A_minus_HC':var_score.mean()-hc_mu,'P1104A_vs_HC_p':vp,
            'NULL_score_mean':null_score.mean() if len(null_score) else np.nan,
            'NULL_z_vs_HC':(null_score.mean()-hc_mu)/hc_sd if len(null_score) else np.nan,
        })
        if ntop==50:
            for gene in genes:
                vv=mat.loc[gene,variant]
                hh=mat.loc[gene,hc]
                signature_rows.append({'contrast':treatment,'ntop':ntop,'gene':gene,
                    'hc_mean_response':hh.mean(),'P1104A_mean_response':vv.mean(),
                    'difference':vv.mean()-hh.mean(),
                    'NULL_response':mat.loc[gene,null].mean() if len(null) else np.nan})
    stat.to_csv(RES/f'GSE216458_{treatment}_control_gene_stats.tsv',sep='\t',index=False)
    print('\nCONTRAST',treatment,'control induced genes q<0.01 & mean>0.5:',len(induced))
    print(induced.head(15).to_string(index=False))

summary=pd.DataFrame(summary)
summary.to_csv(RES/'GSE216458_response_signature_summary.tsv',sep='\t',index=False)
pd.DataFrame(signature_rows).to_csv(RES/'GSE216458_signature_gene_responses.tsv',sep='\t',index=False)
print('\nSIGNATURE SUMMARY')
print(summary.to_string(index=False))
