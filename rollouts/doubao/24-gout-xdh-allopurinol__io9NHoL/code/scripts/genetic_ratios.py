import json,math
from pathlib import Path
import pandas as pd
from scipy.stats import norm

root=Path('/app/analysis')
candidates={
 'rs139515054':{'group':'coding_I1179T','grch38':31341378},
 'rs140136459':{'group':'lowfreq_intronic_LD1','grch38':31394152},
 'rs28493055':{'group':'lowfreq_intronic_LD1','grch38':31350524},
 'rs45461698':{'group':'lowfreq_intronic_unresolved_LD','grch38':31348051},
 'rs2070293':{'group':'common_intronic_LD2','grch38':31370029},
 'rs1366817':{'group':'common_intronic_LD2','grch38':31369537},
}
exposure_files={'urate_2021':'urate_2021_xdh_locus.tsv.gz','urate_2024':'urate_xdh_locus.tsv.gz','urate_cross_2024':'urate_cross_xdh_locus.tsv.gz'}
outcome_files={'gout_2022':'gout_xdh_locus.tsv.gz','gout_2023':'gout_2023_xdh_locus.tsv.gz','gout_2025':'gout_2025_xdh_gene.tsv.gz','gout_ukb_2025':'gout_ukb_2025_xdh_gene.tsv.gz'}

def load(filename):
 frame=pd.read_csv(root/'raw/gwas'/filename,sep='\t')
 for column in ['beta','standard_error','p_value','effect_allele_frequency']:
  if column in frame: frame[column]=pd.to_numeric(frame[column],errors='coerce')
 return frame.set_index('rsid',drop=False)

exposures={name:load(filename) for name,filename in exposure_files.items()}
outcomes={name:load(filename) for name,filename in outcome_files.items()}
rows=[]
for rsid,info in candidates.items():
 for exposure_name,frame in exposures.items():
  if rsid not in frame.index: continue
  exposure=frame.loc[rsid]
  if isinstance(exposure,pd.DataFrame): exposure=exposure.iloc[0]
  f_stat=float(exposure.beta**2/exposure.standard_error**2)
  for outcome_name,outframe in outcomes.items():
   if rsid not in outframe.index: continue
   outcome=outframe.loc[rsid]
   if isinstance(outcome,pd.DataFrame): outcome=outcome.iloc[0]
   aligned=(exposure.effect_allele==outcome.effect_allele and exposure.other_allele==outcome.other_allele)
   if not aligned:
    print('ALLELE MISMATCH',rsid,exposure_name,outcome_name,exposure.effect_allele,exposure.other_allele,outcome.effect_allele,outcome.other_allele)
    continue
   ratio=float(outcome.beta/exposure.beta)
   variance=float(outcome.standard_error**2/exposure.beta**2 + outcome.beta**2*exposure.standard_error**2/exposure.beta**4)
   se=math.sqrt(variance)
   z=ratio/se
   row={'rsid':rsid,'signal':info['group'],'exposure':exposure_name,'outcome':outcome_name,'EA':exposure.effect_allele,'OA':exposure.other_allele,
        'urate_beta':float(exposure.beta),'urate_se':float(exposure.standard_error),'urate_p':float(exposure.p_value),'urate_EAF':float(exposure.effect_allele_frequency),
        'urate_F':f_stat,'gout_beta_logOR':float(outcome.beta),'gout_se':float(outcome.standard_error),'gout_p':float(outcome.p_value),'gout_EAF':float(outcome.effect_allele_frequency),
        'wald_ratio':ratio,'ratio_delta_se':se,'ratio_CI95':[ratio-1.96*se,ratio+1.96*se],'ratio_p':float(2*norm.sf(abs(z)))}
   rows.append(row)

table=pd.DataFrame(rows)
table.to_csv(root/'results/xdh_gout_wald_ratios.csv',index=False)
(root/'results/xdh_gout_wald_ratios.json').write_text(json.dumps(rows,indent=2))
for rsid in candidates:
 print('\n',rsid,candidates[rsid]['group'])
 subset=table[(table.rsid==rsid)&(table.exposure=='urate_2021')]
 for _,row in subset.iterrows():
  print(row['outcome'],'urate beta',row['urate_beta'],'p',row['urate_p'],'gout beta',row['gout_beta_logOR'],'p',row['gout_p'],'ratio',row['wald_ratio'],'CI',row['ratio_CI95'],'ratio p',row['ratio_p'])
print('\nrows',len(table),'written')
