import openpyxl,numpy as np
a=openpyxl.load_workbook('analysis/A.xlsx',data_only=True)
b=openpyxl.load_workbook('analysis/B.xlsx',data_only=True)
def groups(s,row,starts,n=3):
 v=list(s.values)[row-1]
 return [np.array(v[k-1:k-1+n],float) for k in starts]
def show(label,g):
 print(label,'means',np.round([x.mean() for x in g],4),'ratios to first',np.round([x.mean()/g[0].mean() for x in g],4))
s=a['Figure 1']
for row in [3,4,5]:
 show(str(s.cell(row,1).value),groups(s,row,[2,5,8,11,14]))
for row in range(8,13):
 v=list(s.values)[row-1]
 show('Fig1L '+str(v[0]),[np.array(v[1:4]),np.array(v[4:7])])
for row in [11,15,19]:
 show('Fig3 row '+str(row),groups(a['Figure 3'],row,[2,5,8,11]))
s=b['Fig S2B']
for row in [2,3,4,5,6,7]:
 show('S2B '+str(s.cell(row,1).value),groups(s,row,[2,5,8,11,14,17,20]))
s=b['Fig S7B']
for k in [2,3,5,6]:
 print('S7B col',k,'mean',np.mean([s.cell(i,k).value for i in range(3,6)]))
