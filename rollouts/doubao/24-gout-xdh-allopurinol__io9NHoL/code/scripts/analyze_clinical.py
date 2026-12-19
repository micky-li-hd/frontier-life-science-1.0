import json,math
from pathlib import Path
import pandas as pd
from scipy.stats import t as student_t

root=Path('/app/analysis')
archive=json.loads((root/'raw/clinicaltrials_allopurinol_gout_results.json').read_text())
studies={study['protocolSection']['identificationModule']['nctId']:study for study in archive['studies']}

def outcomes(nct):
 return studies[nct]['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']

def measurements(outcome):
 groups={group['id']:group['title'] for group in outcome.get('groups',[])}
 rows=[]
 for cls in outcome.get('classes',[]):
  for category in cls.get('categories',[]):
   for measurement in category.get('measurements',[]):
    rows.append({'class':cls.get('title'),'category':category.get('title'),'group_id':measurement['groupId'],'group':groups.get(measurement['groupId']),'value':float(measurement['value']) if measurement.get('value') not in (None,'') else None,'spread':float(measurement['spread']) if measurement.get('spread') not in (None,'') else None,'lower':measurement.get('lowerLimit'),'upper':measurement.get('upperLimit')})
 return rows

def welch(mean1,spread1,n1,mean2,spread2,n2,spread_is_sd=True):
 var1=spread1**2/n1 if spread_is_sd else spread1**2
 var2=spread2**2/n2 if spread_is_sd else spread2**2
 difference=mean1-mean2
 se=math.sqrt(var1+var2)
 df=(var1+var2)**2/(var1**2/(n1-1)+var2**2/(n2-1))
 critical=student_t.ppf(.975,df)
 return {'difference_group1_minus_group2':difference,'SE':se,'df':df,'CI95':[difference-critical*se,difference+critical*se],'p_two_sided':2*student_t.sf(abs(difference/se),df)}

results={}
# NCT02078219: allopurinol 200 mg vs placebo; posted means and SD at each visit.
outcome=next(o for o in outcomes('NCT02078219') if o['title'].startswith('Absolute Change of Serum Uric Acid'))
rows=measurements(outcome)
denoms={x['groupId']:int(x['value']) for x in outcome['denoms'][0]['counts']}
week_results=[]
for visit in dict.fromkeys(row['class'] for row in rows):
 subset=[row for row in rows if row['class']==visit and row['group_id'] in ('OG003','OG004')]
 by_group={row['group_id']:row for row in subset}
 if len(by_group)==2:
  contrast=welch(by_group['OG004']['value'],by_group['OG004']['spread'],denoms['OG004'],by_group['OG003']['value'],by_group['OG003']['spread'],denoms['OG003'])
  week_results.append({'visit':visit,'allopurinol_mean_change_mg_dL':by_group['OG004']['value'],'allopurinol_SD':by_group['OG004']['spread'],'placebo_mean_change_mg_dL':by_group['OG003']['value'],'placebo_SD':by_group['OG003']['spread'],'n_allopurinol':denoms['OG004'],'n_placebo':denoms['OG003'],**contrast})
results['NCT02078219_urate_change']=week_results
for row in week_results:
 if row['visit'] in ('Week 1','Week 6','Week 24'):
  print('URATE',row['visit'],'allo',row['allopurinol_mean_change_mg_dL'],'placebo',row['placebo_mean_change_mg_dL'],'diff',row['difference_group1_minus_group2'],'CI',row['CI95'],'p',row['p_two_sided'])

# NCT01988402: randomized allopurinol vs sugar pill during an acute flare.
acute={}
for title_key,kind in [('Resolution of the Acute Gout Attack','resolution'),('Serum Uric Acid Level','urate_day28')]:
 outcome=next(o for o in outcomes('NCT01988402') if o['title']==title_key)
 rows=measurements(outcome)
 denoms={x['groupId']:int(x['value']) for x in outcome['denoms'][0]['counts']}
 by_group={row['group_id']:row for row in rows}
 spread_is_sd=outcome.get('dispersionType')=='Standard Deviation'
 contrast=welch(by_group['OG000']['value'],by_group['OG000']['spread'],denoms['OG000'],by_group['OG001']['value'],by_group['OG001']['spread'],denoms['OG001'],spread_is_sd)
 acute[kind]={'units':outcome.get('unitOfMeasure'),'dispersion':outcome.get('dispersionType'),'allopurinol':by_group['OG000']['value'],'allopurinol_spread':by_group['OG000']['spread'],'placebo':by_group['OG001']['value'],'placebo_spread':by_group['OG001']['spread'],'n_allopurinol':denoms['OG000'],'n_placebo':denoms['OG001'],**contrast}
 print('ACUTE',kind,json.dumps(acute[kind]))
results['NCT01988402_acute']=acute

# NCT00819585: cumulative flare percentages during allopurinol initiation; colchicine arm only.
outcome=next(o for o in outcomes('NCT00819585') if 'Different Time Points' in o['title'])
flare_rows=[row for row in measurements(outcome) if row['group_id']=='OG006']
results['NCT00819585_colchicine_arm_cumulative_flares']=flare_rows
print('FLARE TIME COURSE',[(row['class'],row['value'],row['lower'],row['upper']) for row in flare_rows])

# NCT01451645: all participants started allopurinol; randomized colchicine vs placebo prophylaxis.
outcome=next(o for o in outcomes('NCT01451645') if o['title'].startswith('Percentage of Participants With at Least 1 Gout Flare'))
prophylaxis=measurements(outcome)
results['NCT01451645_week16']=prophylaxis
print('PROPHYLAXIS WEEK16',prophylaxis)

# NCT02956278: oxypurinol exposure measured after a single 300 mg allopurinol dose.
outcome=next(o for o in outcomes('NCT02956278') if o['title']=='Oxypurinol AUC')
pk=measurements(outcome)
results['NCT02956278_oxypurinol_AUC']={'units':outcome.get('unitOfMeasure'),'rows':pk}
print('OXYPURINOL AUC',[(row['group'],row['value'],row['spread']) for row in pk])

(root/'results/clinical_contrasts.json').write_text(json.dumps(results,indent=2))
pd.DataFrame(week_results).to_csv(root/'results/clinical_urate_timecourse.csv',index=False)
pd.DataFrame(flare_rows).to_csv(root/'results/clinical_flare_timecourse.csv',index=False)
