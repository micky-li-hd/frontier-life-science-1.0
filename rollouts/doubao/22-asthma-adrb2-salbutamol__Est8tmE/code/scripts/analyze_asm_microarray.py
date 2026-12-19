#!/usr/bin/env python3
"""Summarize receptor probe expression in E-MTAB-7346 primary bronchial ASM."""
from pathlib import Path
import csv,json
import numpy as np
import pandas as pd
from scipy import stats

DATA=Path('/app/analysis/data'); OUT=Path('/app/analysis/results')
rows=list(csv.reader(open(DATA/'E-MTAB-7346.condensed-sdrf.tsv'),delimiter='\t'))
long=pd.DataFrame([r+['']*(7-len(r)) if len(r)<7 else r for r in rows])
factors=long[long[3]=='factor']
disease=factors[factors[4]=='disease'].set_index(2)[5].to_dict()
expr=pd.read_csv(DATA/'E-MTAB-7346_A-AFFY-44-normalized-expressions.tsv',sep='\t')
samples=list(expr.columns[3:])
missing=[s for s in samples if s not in disease]
assert not missing, missing
expr.to_pickle(OUT/'E-MTAB-7346_expression.pkl')
probe_rows=[]
all_gene_means=expr[samples].mean(axis=1)
for gene in ['ADRB1','ADRB2','ADRB3','ACTA2','TAGLN','MYH11','CNN1','PTPRC','EPCAM']:
    sub=expr[expr['Gene Name']==gene]
    for row in sub.itertuples(index=False, name=None):
        probe = row[2]
        values=np.array(row[3:],dtype=float)
        probe_rows.append({
            'gene':gene,'probe':probe,
            **{s:float(v) for s,v in zip(samples,values)},
            'mean_log2_rma':float(values.mean()),
            'percentile_among_all_rows':float(100*(all_gene_means<values.mean()).mean()),
        })
probe_df=pd.DataFrame(probe_rows)
probe_df.to_csv(OUT/'asm_microarray_receptor_and_marker_expression.csv',index=False)

receptor_tests=[]
for gene in ['ADRB1','ADRB2','ADRB3']:
    sub=expr[expr['Gene Name']==gene]
    if len(sub)!=1: continue
    values=sub.iloc[0][samples].astype(float)
    asthma=[values[s] for s in samples if disease[s]=='asthma']
    normal=[values[s] for s in samples if disease[s]=='normal']
    test=stats.ttest_ind(asthma,normal,equal_var=False)
    diff=np.mean(asthma)-np.mean(normal)
    se=np.sqrt(np.var(asthma,ddof=1)/len(asthma)+np.var(normal,ddof=1)/len(normal))
    # Welch-Satterthwaite df
    va=np.var(asthma,ddof=1)/len(asthma); vn=np.var(normal,ddof=1)/len(normal)
    df=(va+vn)**2/(va**2/(len(asthma)-1)+vn**2/(len(normal)-1))
    crit=stats.t.ppf(.975,df)
    receptor_tests.append({
        'gene':gene,'probe':sub.iloc[0]['DesignElementAccession'],
        'asthma_n':len(asthma),'normal_n':len(normal),
        'asthma_mean_log2rma':float(np.mean(asthma)),
        'normal_mean_log2rma':float(np.mean(normal)),
        'difference_asthma_minus_normal_log2':float(diff),
        'difference_95ci':[float(diff-crit*se),float(diff+crit*se)],
        'welch_t':float(test.statistic),'welch_p':float(test.pvalue),
        'asthma_values':{s:float(values[s]) for s in samples if disease[s]=='asthma'},
        'normal_values':{s:float(values[s]) for s in samples if disease[s]=='normal'},
    })
# BH across the three prespecified adrenergic receptors.
p=np.array([x['welch_p'] for x in receptor_tests])
order=np.argsort(p); q=np.empty_like(p); ranked=p[order]*len(p)/np.arange(1,len(p)+1)
ranked=np.minimum.accumulate(ranked[::-1])[::-1]; q[order]=np.clip(ranked,0,1)
for x,qv in zip(receptor_tests,q): x['bh_q_across_3_receptors']=float(qv)
summary={
    'accession':'E-MTAB-7346',
    'normalization':'Expression Atlas RMA; downloaded normalized expression matrix, not raw CEL',
    'n_samples':len(samples),
    'disease_counts':{g:sum(v==g for v in disease.values()) for g in sorted(set(disease.values()))},
    'n_rows':int(len(expr)),
    'receptor_tests':receptor_tests,
    'marker_summary':probe_df.groupby('gene').agg(
        n_probes=('probe','size'),mean_log2_rma=('mean_log2_rma','mean'),
        min_log2_rma=('mean_log2_rma','min'),max_log2_rma=('mean_log2_rma','max')
    ).reset_index().to_dict('records'),
}
(OUT/'asm_microarray_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
