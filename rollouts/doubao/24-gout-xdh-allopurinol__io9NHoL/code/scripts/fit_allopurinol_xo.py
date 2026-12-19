import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import t as student_t, spearmanr
import matplotlib.pyplot as plt

root=Path('/app/analysis')
source=root/'raw/zenodo_21105933_Dataset_S1_v2.xlsx'
frame=pd.read_excel(source,sheet_name='IC50-DoseResponse')
allo=frame.loc[frame['Compound'].astype(str).str.strip().eq('Allopurinol')].copy()
allo=allo.rename(columns={'Concentration (µM)':'concentration_uM','Mean XO Inhibition (%)':'mean_inhibition_pct','SD':'sd_pct'})
allo=allo[['concentration_uM','mean_inhibition_pct','sd_pct']].dropna().sort_values('concentration_uM')
concentration=allo['concentration_uM'].to_numpy(float)
response=allo['mean_inhibition_pct'].to_numpy(float)
sd=allo['sd_pct'].to_numpy(float)
print(allo.to_string(index=False))
print('Spearman concentration vs inhibition',spearmanr(concentration,response))

def predict(theta, x, free_top):
    log_ic50, log_hill = theta[:2]
    hill=np.exp(log_hill)
    ic50=np.exp(log_ic50)
    top=theta[2] if free_top else 100.0
    return top/(1.0+(ic50/x)**hill)

def fit_model(free_top, weighted=False):
    x=concentration; y=response
    initial=[np.log(7.0),np.log(0.8)] + ([85.0] if free_top else [])
    lower=[np.log(0.01),np.log(0.05)] + ([50.0] if free_top else [])
    upper=[np.log(1000.0),np.log(5.0)] + ([100.0] if free_top else [])
    weights=1.0/np.maximum(sd,0.1) if weighted else np.ones_like(y)
    def residual(theta): return (predict(theta,x,free_top)-y)*weights
    result=least_squares(residual,initial,bounds=(lower,upper),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=100000)
    params=result.x
    fitted=predict(params,x,free_top)
    ss_res=float(np.sum((y-fitted)**2)); ss_tot=float(np.sum((y-y.mean())**2))
    n=len(y); p=len(params); df=n-p
    mse=ss_res/df
    jac=result.jac
    covariance=np.linalg.pinv(jac.T@jac)*mse
    log_se=np.sqrt(np.diag(covariance))[0]
    critical=student_t.ppf(0.975,df)
    ic50=float(np.exp(params[0]))
    ci=[float(np.exp(params[0]-critical*log_se)),float(np.exp(params[0]+critical*log_se))]
    output={'free_top':free_top,'weighted_by_1_over_SD':weighted,'n_points':n,'parameters':{
        'IC50_uM':ic50,'hill':float(np.exp(params[1])),'top_pct':float(params[2]) if free_top else 100.0},
        'IC50_95CI_uM_wald':ci,'df_residual':df,'SSE':ss_res,'R2':1-ss_res/ss_tot,
        'fitted':fitted.tolist(),'residuals':(y-fitted).tolist()}
    print('\nMODEL',output['parameters'],'weighted',weighted,'R2',output['R2'],'SSE',ss_res,'CI',ci)
    return output

models=[fit_model(False,False),fit_model(True,False),fit_model(False,True),fit_model(True,True)]
result={'source_file':str(source),'sheet':'IC50-DoseResponse','ignored_reported_IC50_sheet':'IC50-SingleCompound','points':allo.to_dict(orient='records'),'spearman_rho':float(spearmanr(concentration,response).statistic),'models':models}
(root/'results/allopurinol_xo_dose_response_fit.json').write_text(json.dumps(result,indent=2))
allo.to_csv(root/'results/allopurinol_xo_dose_response.csv',index=False)

fig,ax=plt.subplots(figsize=(7,4.5))
ax.errorbar(concentration,response,yerr=sd,fmt='o',capsize=4,label='Posted mean ± SD')
grid=np.logspace(np.log10(concentration.min()),np.log10(concentration.max()),300)
for model,color,label in [(models[0],'C0','Top=100%, bottom=0'),(models[1],'C1','Top free, bottom=0')]:
    theta=[np.log(model['parameters']['IC50_uM']),np.log(model['parameters']['hill'])]
    if model['free_top']: theta.append(model['parameters']['top_pct'])
    ax.plot(grid,predict(theta,grid,model['free_top']),color=color,label=label)
ax.set_xscale('log'); ax.set_xlabel('Allopurinol concentration (µM)'); ax.set_ylabel('XO inhibition (%)')
ax.set_ylim(0,100); ax.legend(); ax.grid(alpha=.25)
fig.tight_layout(); fig.savefig(root/'figures/allopurinol_xo_dose_response.png',dpi=160)
