import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 exec(open('analysis/analyze.py').read())
# d is stage data, x is 48350; reload 33000 probe data
with contextlib.redirect_stdout(io.StringIO()):
 m,x=read('GSE33000','GPL4372')
d=pd.read_csv('analysis/tables/33000_samples.csv',index_col=0)
for (probe,gene),v in x.iterrows():
 if gene!='MAPT':continue
 z=d.copy();z['value']=v.reindex(z.index)
 f=smf.ols('value ~ C(group, Treatment(reference="control")) + age + C(sex)',z).fit(cov_type='HC3')
 print(probe,[(k,round(v,5)) for k,v in f.params.items() if 'T.AD' in k or 'T.HD' in k])
f=smf.ols('MAPT ~ C(group, Treatment(reference="HD")) + age + C(sex)',d).fit(cov_type='HC3')
k=next(k for k in f.params.index if 'T.AD' in k)
print('AD minus HD',f.params[k],f.conf_int().loc[k].tolist(),f.pvalues[k])
d=pd.read_csv('analysis/tables/48350_stage_samples.csv',index_col=0)
d=d[d.stage>=3]
f=smf.ols('MAPT ~ stage + age + C(sex) + C(region)',d).fit(cov_type='cluster',cov_kwds={'groups':d.donor})
print('stage >=3',len(d),d.donor.nunique(),f.params['stage'],f.conf_int().loc['stage'].tolist(),f.pvalues['stage'])
