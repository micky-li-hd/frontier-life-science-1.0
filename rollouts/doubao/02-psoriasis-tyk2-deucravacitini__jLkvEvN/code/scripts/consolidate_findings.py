#!/usr/bin/env python3
import hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np

ROOT=Path('/app/analysis')
D=ROOT/'data'; R=ROOT/'results'
findings={}
study=json.load(open(D/'gwas_v2_psoriasis_studies.json'))
s=[x for x in study['_embedded']['studies'] if x['accession_id']=='GCST90472771'][0]
findings['gwas']={'accession':'GCST90472771','initial_sample_size':s['initial_sample_size'],
                  'variant_count':s['snp_count'],
                  'harmonized_md5':hashlib.md5(open(D/'GCST90472771.h.tsv.gz','rb').read()).hexdigest(),
                  'hg38_region_variants':sum(1 for _ in open(D/'GCST90472771_TYK2_region_hg38.tsv'))-1,
                  'finnGen_region_variants':sum(1 for _ in open(D/'finngen_R10_psoriasis_TYK2_region.tsv'))-1}
assoc=pd.read_csv(R/'association_or_ci.tsv',sep='\t')
findings['associations']=assoc.to_dict(orient='records')
ld=json.load(open(R/'ld_targets_1000G_EUR.json'))
findings['ld']=[x for x in ld if {x['variant1'],x['variant2']} in [
    {'rs34536443','rs35251378'},{'rs12720356','rs35251378'},{'rs34536443','rs12720356'}]]
pip=pd.read_csv(R/'susie_gwas_pip.tsv',sep='\t')
findings['susie']={'tested_variants':len(pip),
  'P1104A':pip[pip.pos==10463118].iloc[0].to_dict(),
  'I684S':pip[pip.pos==10469975].iloc[0].to_dict(),
  'rs35251378':pip[pip.pos==10459969].iloc[0].to_dict()}
coloc=pd.read_csv(R/'coloc_summary.tsv',sep='\t')
findings['coloc']=coloc[coloc.dataset.str.endswith('gene100kb')].to_dict(orient='records')
mr=pd.read_csv(R/'mr_wald_ratios.tsv',sep='\t')
findings['P1104A_expression']=mr[(mr.window=='gene100kb')&(mr.variant=='rs34536443')][
    ['qtd','tissue','eqtl_beta','eqtl_se','eqtl_p','gwas_beta','gwas_p']].to_dict(orient='records')
findings['ivw_INTERVAL']=json.load(open(R/'mr_ivw_INTERVAL.json'))
limma=pd.read_csv(R/'limma_P1104A_summary.tsv',sep='\t')
findings['perturbation']={'samples':75,'HC_donors':9,'P1104A_donors':2,'TYK2_null_donors':1,
                          'contrasts':limma.to_dict(orient='records')}
contacts=json.load(open(R/'tyk2_6NZP_contacts.json'))
findings['structure']={'pdb':'6NZP','resolution_A':2.35,'modeled_chain_A_min':580,'modeled_chain_A_max':869,
                       'contact_residues_4.5A':len(contacts),
                       'selected_contacts':[x for x in contacts if x['auth_seq'] in [642,688,690,758]]}
orth=json.load(open(R/'jak_jh2_contact_orthologs.json'))
findings['structure']['ortholog_identity']={g:sum(x[g+'_same'] for x in orth) for g in ['JAK1','JAK2','JAK3']}
findings['structure']['ortholog_total']=len(orth)
findings['structure']['selected_orthologs']=[x for x in orth if x['TYK2_pos'] in [671,687,692]]
findings['ligand_validation']={'A':{'occupancy':1.0,'RSCC':0.964,'RSR':0.07},
                               'B':{'occupancy':1.0,'RSCC':0.955,'RSR':0.08}}
findings['vep_canonical']=pd.read_csv(R/'vep_canonical_summary.tsv',sep='\t').to_dict(orient='records')
findings['ligand_identity']=json.load(open(R/'ligand_identity.json'))

def clean(value):
    if isinstance(value,dict): return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,list): return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value): return None
    return value
findings=clean(findings)
out=R/'key_findings.json'
out.write_text(json.dumps(findings,indent=2,allow_nan=False))
print(json.dumps(findings,indent=2,allow_nan=False))
