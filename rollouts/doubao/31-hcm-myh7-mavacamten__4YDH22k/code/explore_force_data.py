#!/usr/bin/env python3
import pandas as pd
p='data/raw/figshare_27214230/Donor_Mava_Isometric_Force_pCa.xlsx'
df=pd.read_excel(p,sheet_name='Sheet1')
df=df.loc[:,~df.columns.str.startswith('Unnamed')]
print('shape',df.shape)
print('columns',list(df.columns))
print('non-null per column',df.notna().sum().to_dict())
for c in ['Heart condition','Cardiomyopathy Type','Treatment','Temperature','Fiber Quality',' SL','Sex','ATP (mM)','Pi (mM)','pCa']:
 print('\n',c,df[c].value_counts(dropna=False).to_dict())
print('\nfiber counts by condition/treatment/SL/quality')
fib=df.drop_duplicates(['Patient ID','Fiber'])
print(fib.groupby(['Heart condition','Cardiomyopathy Type','Treatment',' SL','Fiber Quality'],dropna=False).size().to_string())
print('\npatient/fiber/treatment table')
print(fib.groupby(['Patient ID','Heart condition','Cardiomyopathy Type','Treatment'],dropna=False)['Fiber'].nunique().to_string())
print('\nmeasurement counts per fiber')
print(df.groupby(['Patient ID','Fiber']).size().value_counts().to_dict())
print('\nlast rows')
print(df.tail(10).iloc[:,:15].to_string(index=False))
