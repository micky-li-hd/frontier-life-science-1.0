import pandas as pd, numpy as np, re, json, collections, math
from scipy.stats import fisher_exact
import gemmi

AA3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
seq=''.join(line.strip() for line in open('analysis/data/P06280.fasta') if not line.startswith('>'))
assert len(seq)==429

def parse_title(title):
    # canonical protein HGVS is the first p. item; accept parentheses
    m=re.search(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)?',title)
    if not m: return None
    ref=AA3.get(m.group(1)); pos=int(m.group(2)); alt3=m.group(3)
    if not ref or pos<1 or pos>len(seq): return None
    alt=AA3.get(alt3 or '', alt3)
    return ref,pos,alt

def consequence(row,parsed):
    title=row.title
    if 'fs' in title or 'frameshift_variant' in row.molecular_consequence: return 'frameshift'
    if re.search(r'p\.\(?[A-Z][a-z]{2}\d+(Ter|\*)',title) or 'nonsense' in row.molecular_consequence: return 'nonsense'
    if 'splice acceptor variant' in row.molecular_consequence: return 'splice_acceptor'
    if 'splice donor variant' in row.molecular_consequence: return 'splice_donor'
    if parsed and parsed[2] in AA3.values() and parsed[0]!=parsed[2]: return 'missense'
    if parsed and parsed[2]=='=': return 'synonymous'
    if row.variant_type in ('copy number loss','copy number gain'): return row.variant_type
    if any(x in title for x in ['del','dup','ins','delins']): return 'inframe/indel-other'
    return 'other/noncoding'

df=pd.read_csv('analysis/out/clinvar_gla_flat.csv',dtype=str).fillna('')
parsed=df.title.map(parse_title)
df['ref']=[p[0] if p else '' for p in parsed]
df['pos']=[p[1] if p else np.nan for p in parsed]
df['alt']=[p[2] if p else '' for p in parsed]
df['ref_match']=[bool(p and seq[p[1]-1]==p[0]) for p in parsed]
df['consequence']=[consequence(r,p) for r,p in zip(df.itertuples(),parsed)]
df['group']=np.select([df.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']),df.classification.isin(['Benign','Likely benign','Benign/Likely benign','Benign/Likely benign; other']),df.classification.eq('Uncertain significance'),df.classification.eq('Conflicting classifications of pathogenicity')],['P/LP','B/LB','VUS','conflicting'],default='other')
df['high_review']=df.review_status.isin(['criteria provided, multiple submitters, no conflicts','reviewed by expert panel','practice guideline'])
df['gnomad_max']=np.nan
for i,s in enumerate(df.allele_freq):
    try: vals=json.loads(s)
    except Exception: vals=[]
    gs=[]
    for v in vals:
        if 'gnomAD' in v.get('source',''):
            try: gs.append(float(v.get('value','nan')))
            except Exception: pass
    if gs: df.iloc[i,df.columns.get_loc('gnomad_max')]=max(gs)

print('UniProt P06280 length',len(seq))
print('parsed protein HGVS',sum(p is not None for p in parsed),'reference-matching',df.ref_match.sum(),'reference mismatch',sum(p is not None and not m for p,m in zip(parsed,df.ref_match)))
print('mismatch examples')
print(df[[p is not None and not m for p,m in zip(parsed,df.ref_match)]][['accession','title','ref','pos']].head(15).to_string(index=False))
print('\nConsequence by group (all records)')
print(pd.crosstab(df.consequence,df.group).to_string())
fab=df[df.fabry=='True']
print('\nFabry-trait records',len(fab))
print(pd.crosstab(fab.consequence,fab.group).to_string())
plp=fab[fab.group=='P/LP']
print('\nFabry P/LP',len(plp),'high review',plp.high_review.sum())
print(pd.crosstab(plp.consequence,plp.high_review).to_string())
print('unique accession',plp.accession.nunique(),'unique nucleotide/title',plp.title.nunique())
print('P/LP truncating(nonsense+frameshift)',plp.consequence.isin(['nonsense','frameshift']).sum(),'high review',plp[plp.consequence.isin(['nonsense','frameshift'])].high_review.sum())
print('P/LP splice donor/acceptor',plp.consequence.str.startswith('splice').sum())

# gnomAD summaries among records with values
for group in ['P/LP','B/LB','VUS']:
 s=df[(df.group==group)&df.gnomad_max.notna()]
 if len(s):
  print(f'gnomAD {group}: n={len(s)} median_max={s.gnomad_max.median():.8g} max={s.gnomad_max.max():.8g} frac<1e-4={np.mean(s.gnomad_max<1e-4):.3f}')

# Structure distance from each residue to DGJ in 3S5Y A
st=gemmi.read_structure('analysis/data/3S5Y.cif.gz'); model=st[0]
chain=next(c for c in model if c.name=='A')
lig=next(r for r in chain if r.name=='DGJ')
ligpos=[np.array([a.pos.x,a.pos.y,a.pos.z]) for a in lig if a.element!=gemmi.Element('H')]
resinfo={}
for r in chain:
 if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
 nums=[a for a in r if a.element!=gemmi.Element('H')]
 if not nums: continue
 rp=[np.array([a.pos.x,a.pos.y,a.pos.z]) for a in nums]
 d=min(np.linalg.norm(a-b) for a in rp for b in ligpos)
 ca=next((a for a in r if a.name=='CA'),None)
 resinfo[r.seqid.num]={'min_atom_dist':d,'ca_present':ca is not None}
print('\nResolved residues',len(resinfo),'range',min(resinfo),max(resinfo))
first=sorted([p for p,v in resinfo.items() if v['min_atom_dist']<=4.0])
prox8=sorted([p for p,v in resinfo.items() if v['min_atom_dist']<=8.0])
print('first-shell <=4A',first)
print('proximal <=8A',prox8)

# unique exact missense substitutions
mis=df[(df.consequence=='missense')&df.ref_match].copy()
mis['protein_variant']=mis.ref+mis.pos.astype(int).astype(str)+mis.alt
print('\nMissense records exact',len(mis),'unique protein variants',mis.protein_variant.nunique(),'positions',mis.pos.nunique())
for group in ['P/LP','B/LB','VUS','conflicting']:
 s=mis[mis.group==group]
 print(group,'records',len(s),'unique variants',s.protein_variant.nunique(),'positions',s.pos.nunique(),'in structure',s.pos.isin(resinfo).sum())
 # unique variant-level, classify proximal if any record group
 uv=s.drop_duplicates('protein_variant')
 for cutoff,arr in [(4,first),(8,prox8)]:
  n=uv.pos.isin(arr).sum(); denom=uv.pos.isin(resinfo).sum()
  print(f'  unique variants <= {cutoff}A: {n}/{denom} resolved ({n/denom:.3f})')

# Compare unique P/LP vs B/LB variant positions proximal; restrict resolved and Fabry for P/LP
plp_uv=mis[(mis.group=='P/LP')&(mis.fabry=='True')].drop_duplicates('protein_variant')
blb_uv=mis[mis.group=='B/LB'].drop_duplicates('protein_variant')
for cutoff,arr in [(4,set(first)),(8,set(prox8))]:
 a=plp_uv[plp_uv.pos.isin(resinfo)]; b=blb_uv[blb_uv.pos.isin(resinfo)]
 table=[[a.pos.isin(arr).sum(),(~a.pos.isin(arr)).sum()],[b.pos.isin(arr).sum(),(~b.pos.isin(arr)).sum()]]
 print('Fisher',cutoff,table,'OR,p',fisher_exact(table))

# per-position table
rows=[]
for pos in range(1,len(seq)+1):
 row={'pos':pos,'ref':seq[pos-1],'resolved':pos in resinfo,'min_atom_dist_to_DGJ':resinfo.get(pos,{}).get('min_atom_dist',np.nan)}
 for group in ['P/LP','B/LB','VUS','conflicting']:
  s=mis[(mis.group==group)&(mis.pos==pos)]
  if group=='P/LP': s=s[s.fabry=='True']
  row[group+'_records']=len(s); row[group+'_unique_alt']=s.alt.nunique()
  row[group+'_alts']=','.join(sorted(set(s.alt)))
 rows.append(row)
pd.DataFrame(rows).to_csv('analysis/out/variant_structure_map.csv',index=False)
# detailed exact missense records
mis.to_csv('analysis/out/clinvar_missense_mapped.csv',index=False)
# active site variant listing
active=pd.DataFrame(rows)
active=active[(active.pos.isin(first))&((active['P/LP_records']>0)|(active['B/LB_records']>0)|(active['VUS_records']>0))]
print('\nVariants at first-shell positions')
print(active[['pos','ref','min_atom_dist_to_DGJ','P/LP_records','P/LP_alts','B/LB_records','B/LB_alts','VUS_records','VUS_alts']].to_string(index=False))
# recurrent P/LP positions
rec=pd.DataFrame(rows).sort_values(['P/LP_records','pos'],ascending=[False,True])
print('\nTop P/LP missense positions')
print(rec[['pos','ref','P/LP_records','P/LP_unique_alt','P/LP_alts','min_atom_dist_to_DGJ']].head(25).to_string(index=False))
# save summary JSON with key counts
summary={'n_records':len(df),'n_fabry':len(fab),'n_fabry_plp':len(plp),'fabry_plp_high_review':int(plp.high_review.sum()),'fabry_plp_nonsense_frameshift':int(plp.consequence.isin(['nonsense','frameshift']).sum()),'fabry_plp_splice':int((plp.molecular_consequence.str.contains('splice acceptor variant',regex=False)|plp.molecular_consequence.str.contains('splice donor variant',regex=False)).sum()),
'fabry_plp_splice_exclusive_partition':int(plp.consequence.str.startswith('splice').sum()),
'fabry_plp_splice_acceptor_exact':int(plp.molecular_consequence.str.contains('splice acceptor variant',regex=False).sum()),
'fabry_plp_splice_donor_exact':int(plp.molecular_consequence.str.contains('splice donor variant',regex=False).sum()),
'fabry_plp_splice_either_exact':int((plp.molecular_consequence.str.contains('splice acceptor variant',regex=False)|plp.molecular_consequence.str.contains('splice donor variant',regex=False)).sum()),'fabry_plp_missense':int((plp.consequence=='missense').sum()),'missense_exact':len(mis),'missense_unique':int(mis.protein_variant.nunique()),'resolved':len(resinfo),'first_shell':first,'proximal8':prox8}
json.dump(summary,open('analysis/out/variant_summary.json','w'),indent=2)
