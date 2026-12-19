import openpyxl,numpy as np
from scipy import stats
w=openpyxl.load_workbook('analysis/measurements.xlsx',data_only=False)
def row(s,r,start=2,end=9):
 return np.array([s.cell(r,c).value for c in range(start,end+1) if isinstance(s.cell(r,c).value,(int,float))],float)
def desc(label,x):
 print(label,'n',len(x),'mean',round(x.mean(),6),'SD',round(x.std(ddof=1),6))
def diff(a,b):
 d=a.mean()-b.mean()
 v=a.var(ddof=1)/len(a); u=b.var(ddof=1)/len(b)
 df=(v+u)**2/(v*v/(len(a)-1)+u*u/(len(b)-1))
 h=stats.t.ppf(.975,df)*np.sqrt(v+u)
 print('difference',round(d,6),'Welch 95% CI',np.round([d-h,d+h],6),'p',stats.ttest_ind(a,b,equal_var=False).pvalue)
s=w.worksheets[1]
for label,r1,r2 in [('amplitude',6,7),('Po',15,16),('MBD',24,25),('IBI',33,34)]:
 a,b=row(s,r1),row(s,r2)
 print(label);desc('WT',a);desc('F312del',b);diff(b,a)
s=w.worksheets[2]
for label,rs in [('amplitude',range(6,11)),('Po',range(18,23))]:
 xs=[row(s,r) for r in rs]
 print('VX',label)
 for r,x in zip(rs,xs):desc(str(s.cell(r,1).value),x)
 print('ANOVA',stats.f_oneway(*xs))
 for x in xs[1:]:diff(x,xs[0])
s=w.worksheets[3]
for r in [6,7,8,21,22,23]:desc(str(s.cell(r,1).value),row(s,r,2,4))
s=w.worksheets[4]
for lo,hi in [(57,68),(70,73),(75,77),(79,82),(84,87)]:
 x=np.array([s.cell(r,3).value for r in range(lo,hi+1)],float)
 desc('Isc rows '+str((lo,hi)),x)
s=w.worksheets[0]
for c in [2,4,6]:
 x=np.array([s.cell(r,c).value for r in range(7,19) if isinstance(s.cell(r,c).value,(int,float))])
 desc(s.cell(4,c).value,x)
