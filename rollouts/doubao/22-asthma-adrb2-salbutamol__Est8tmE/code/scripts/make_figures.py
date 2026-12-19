#!/usr/bin/env python3
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path('/app/analysis'); R=ROOT/'results'; F=ROOT/'figures'; F.mkdir(exist_ok=True)
subject=pd.read_csv(R/'salbutamol_fev1_subject_means.csv')
summary=json.loads((R/'salbutamol_fev1_summary.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(11,4.4))
ax=axes[0]
for row in subject.itertuples():
    ax.plot([0,1],[row.pre_fev1_L,row.post_fev1_L],color='#9aa4b2',lw=.8,alpha=.75)
ax.scatter(np.zeros(len(subject)),subject.pre_fev1_L,s=24,color='#3568a8',zorder=3,label='pre')
ax.scatter(np.ones(len(subject)),subject.post_fev1_L,s=24,color='#b84a4a',zorder=3,label='post')
ax.set_xticks([0,1],['before','after salbutamol']); ax.set_ylabel('FEV1 (L), subject mean')
ax.set_title(f"34 subjects; mean Δ={summary['subject_means_primary']['delta_L']['mean']:.3f} L")
ax.legend(frameon=False,loc='upper left'); ax.spines[['top','right']].set_visible(False)
ax=axes[1]
low=subject['pre_pct_pred']<80
ax.scatter(subject.loc[~low,'pre_pct_pred'],subject.loc[~low,'delta_pct_of_baseline'],s=30,color='#3568a8',label='baseline ≥80% predicted')
ax.scatter(subject.loc[low,'pre_pct_pred'],subject.loc[low,'delta_pct_of_baseline'],s=34,color='#b84a4a',label='baseline <80% predicted')
ax.axhline(0,color='black',lw=.8); ax.axvline(80,color='#777',lw=.8,ls='--')
ax.set_xlabel('Pre-salbutamol FEV1 (% predicted)'); ax.set_ylabel('FEV1 change (% baseline)')
rho=summary['baseline_pct_pred_vs_delta_pct']['spearman_rho']
p=summary['baseline_pct_pred_vs_delta_pct']['spearman_p']
ax.set_title(f'Exploratory association: Spearman ρ={rho:.2f}, p={p:.4f}')
ax.legend(frameon=False,fontsize=8,loc='upper right'); ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig(F/'salbutamol_fev1.png',dpi=180); plt.close(fig)

markers=pd.read_csv(R/'asm_microarray_receptor_and_marker_expression.csv')
order=['ACTB','TAGLN','ACTA2','CNN1','MYH11','ADRB3','ADRB2','ADRB1','PTPRC','EPCAM']
fig,ax=plt.subplots(figsize=(8,4.2))
positions=np.arange(len(order))
for pos,gene in zip(positions,order):
    vals=markers.loc[markers.gene==gene,'mean_log2_rma'].to_numpy()
    # mean_log2_rma is one value per probe; show individual sample values from original matrix instead.
# Re-read sample-level expression for receptor/background genes.
expr=pd.read_pickle(R/'E-MTAB-7346_expression.pkl')
samples=list(expr.columns[3:])
for pos,gene in zip(positions,order):
    sub=expr[expr['Gene Name']==gene]
    vals=sub.iloc[0][samples].astype(float).to_numpy()
    jitter=np.linspace(-.12,.12,len(vals))
    ax.scatter(np.full(len(vals),pos)+jitter,vals,s=18,alpha=.8,color='#3568a8')
    ax.hlines(vals.mean(),pos-.22,pos+.22,color='#b84a4a',lw=2)
ax.set_xticks(positions,order,rotation=35,ha='right'); ax.set_ylabel('Affymetrix RMA log2 expression')
ax.set_title('Primary bronchial ASM (E-MTAB-7346, n=11); red bars = probe means')
ax.spines[['top','right']].set_visible(False); fig.tight_layout()
fig.savefig(F/'asm_receptor_expression.png',dpi=180); plt.close(fig)
print('wrote',F/'salbutamol_fev1.png',F/'asm_receptor_expression.png')
