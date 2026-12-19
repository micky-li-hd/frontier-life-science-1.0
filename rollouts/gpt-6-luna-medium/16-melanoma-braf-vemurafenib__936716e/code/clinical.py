import json
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import confint_proportions_2indep
j=json.load(open('/app/data/raw/NCT01006980_results.json'))
o=next(o for o in j['outcomeMeasuresModule']['outcomeMeasures'] if 'Best Overall Response' in o['title'])
print('groups',[(x['id'],x['title']) for x in o['groups']])
print('denoms',o['denoms'])
print('classes',o['classes'])
a,b=map(lambda x:int(x['value']),o['classes'][0]['categories'][0]['measurements'])
c,d=map(lambda x:int(x['value']),o['classes'][1]['categories'][0]['measurements'])
print('rates',a/(a+c),b/(b+d),'difference',a/(a+c)-b/(b+d))
print('Fisher OR,p',fisher_exact([[a,c],[b,d]]))
print('Newcombe difference CI',confint_proportions_2indep(a,a+c,b,b+d,method='newcomb',compare='diff'))
