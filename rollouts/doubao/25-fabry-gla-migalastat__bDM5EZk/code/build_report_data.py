import json,glob,os
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

# Chemical identity
mol=Chem.MolFromMolFile('analysis/data/migalastat_3d.sdf',removeHs=False)
chem={'pubchem_cid':176077,'sdf_formula':rdMolDescriptors.CalcMolFormula(mol),'sdf_inchikey':Chem.MolToInchiKey(mol)}
assert chem['sdf_inchikey']=='LXBIFEVIBLOUGU-DPYQTVNSSA-N'

variants=json.load(open('analysis/out/variant_final_counts.json'))
variant_all=json.load(open('analysis/out/variant_summary.json'))
gnomad_gene=json.load(open('analysis/out/gnomad_gene_constraint.json'))['data']['gene']
gnomad=dict(gnomad_gene['gnomad_constraint']); gnomad.update({k:gnomad_gene[k] for k in ['gene_id','symbol','chrom','start','stop']})
naga=json.load(open('analysis/out/gla_naga_alignment.json'))
conf=json.load(open('analysis/out/conformation_detailed.json'))
apo=[r for r in conf if r['pdb'] in ('3HG2','3GXN')]
gal=[r for r in conf if r['pdb']=='3S5Z']
conf_summary={
 'apo_entries':['3HG2','3GXN'],
 'apo_core_ca_range':[min(r['core_ca_rmsd'] for r in apo),max(r['core_ca_rmsd'] for r in apo)],
 'apo_pocket8_ca_range':[min(r['pocket8_ca_localfit_rmsd'] for r in apo),max(r['pocket8_ca_localfit_rmsd'] for r in apo)],
 'apo_firstshell_sidechain_range':[min(r['firstshell_sidechain_rmsd'] for r in apo),max(r['firstshell_sidechain_rmsd'] for r in apo)],
 '3S5Z_gal_core_ca_range':[min(r['core_ca_rmsd'] for r in gal),max(r['core_ca_rmsd'] for r in gal)],
 '3S5Z_gal_pocket8_ca_range':[min(r['pocket8_ca_localfit_rmsd'] for r in gal),max(r['pocket8_ca_localfit_rmsd'] for r in gal)],
 'reference_crosschain':[r for r in conf if r['pdb']=='3S5Y'][0],
}
# DGJ human structures
ident=json.load(open('analysis/out/dgj_entry_identity.json'))
human=[]
for e in ident:
 ups={u for p in e['polymers'] for u in p['uniprot']}
 if ups & {'P06280','P17050','P16278','Q6NSJ0'}:
  human.append({'pdb':e['pdb'],'resolution':e['resolution'],'uniprot':sorted(ups),'description':[p['description'] for p in e['polymers']]})
# Assay table
rows=json.load(open('analysis/out/pubchem_migalastat_numeric_rows.json'))
meta={a['AID']:a for a in json.load(open('analysis/data/pubchem_assay_metadata.json'))}
short={
 240937:'GLA',488405:'GLA',1435344:'GLA, pH 4.6',1435345:'GLA, pH 7',1440004:'PBMC alpha-galactosidase',
 240897:'GLB1 beta-galactosidase',1330606:'Human lymphocyte beta-galactosidase',
 466670:'GBA1',466671:'GBA2',1330607:'Acid beta-glucosidase (GBA1)',
 466672:'Lysosomal alpha-glucosidase (GAA)',1330608:'Acid alpha-glucosidase (GAA)',
 466673:'Glycogen debranching enzyme',
 243638:'Alpha-L-fucosidase',243639:'Cytosolic beta-glucosidase (GBA3)',243640:'Beta-mannosidase',
 243650:'Maltase-glucoamylase',243651:'Lysosomal alpha-mannosidase'}
selected=set(short)
assay_table=[]
for r in rows:
 if r['AID'] not in selected: continue
 a=meta[r['AID']]
 val=float(r['value'])
 display=f"{r['relation']}{val:g} {r['units']}"
 ratio=None
 if r['type']=='IC50' and r['units']=='nM' and not short[r['AID']].startswith(('GLA','PBMC')):
  ratio=val/70.0
 assay_table.append({'AID':r['AID'],'enzyme':short[r['AID']],'assay_name':a['Name'],'numeric_result':display,'type':r['type'],'value':val,'units':r['units'],'nominal_ic50_ratio_vs_GLA70nM':ratio})
pd.DataFrame(assay_table).to_csv('analysis/out/selectivity_numeric_summary.csv',index=False)

# Figure: variant counts and distance to DGJ
vmap=pd.read_csv('analysis/out/variant_structure_map.csv')
fig,(ax1,ax2)=plt.subplots(2,1,figsize=(13,7.2),sharex=True,gridspec_kw={'height_ratios':[1,1.25]})
x=vmap.pos
ax1.bar(x,vmap['P/LP_records'],color='#b2182b',width=0.85,label='Fabry P/LP missense records')
ax1.set_ylabel('P/LP missense\nrecords')
ax1.set_title('GLA variants along P06280: clinical missense counts and distance to migalastat in 3S5Y chain A')
ax1.legend(loc='upper right',frameon=False)
ax1.axvspan(1,31,color='0.9',zorder=-1)
ax1.text(16,ax1.get_ylim()[1]*0.9,'signal\npeptide',ha='center',va='top',fontsize=8,color='0.35')
ax2.scatter(vmap.pos,vmap.min_atom_dist_to_DGJ,c=vmap['P/LP_records'],cmap='Reds',s=14+18*vmap['P/LP_records'],edgecolors='0.35',linewidths=0.25)
ax2.axhline(4,color='#2166ac',ls='--',lw=1,label='4 Å first shell')
ax2.axhline(8,color='#67a9cf',ls=':',lw=1.2,label='8 Å proximal shell')
ax2.set_ylabel('Minimum residue heavy-atom\ndistance to DGJ (Å)')
ax2.set_xlabel('GLA precursor residue (UniProt P06280 numbering)')
ax2.set_xlim(1,429); ax2.set_ylim(0,max(45,np.nanmax(vmap.min_atom_dist_to_DGJ)+3))
ax2.legend(loc='upper right',frameon=False)
for p in variant_all['first_shell']:
 row=vmap[vmap.pos==p].iloc[0]
 ax2.annotate(str(p),(p,row.min_atom_dist_to_DGJ),xytext=(0,5),textcoords='offset points',ha='center',fontsize=7)
ax2.text(33,43,'Residues 32–421 resolved; positions without coordinates omitted',fontsize=8,color='0.35')
fig.tight_layout()
fig.savefig('analysis/out/gla_variant_sequence_structure.png',dpi=180)
plt.close(fig)

key={'chemistry':chem,'clinvar':variant_all,'clinvar_final':variants,'gnomad_constraint':gnomad,
     'naga_alignment':naga,'conformation':conf_summary,'human_DGJ_PDB_entries':human,
     'assay_table':assay_table,
     'n_assay_summaries_for_cid':len(meta),
     'n_naga_named_assays':0}
json.dump(key,open('analysis/out/key_findings.json','w'),indent=2)
print('CHEM',chem)
print('CLINVAR',variant_all['n_records'],variant_all['n_fabry'],variant_all['n_fabry_plp'],'high review',variants['fabry_plp_high_review'],'LoF',variant_all['fabry_plp_nonsense_frameshift'],'splice',variant_all['fabry_plp_splice'],'missense',variant_all['fabry_plp_missense'])
print('MISSENSE unique',variants['fabry_plp_missense_unique_variants'],'positions',variants['fabry_plp_missense_positions'],'resolved',variants['missense_unique_resolved'],'first',variants['missense_unique_first_shell'],'8A',variants['missense_unique_prox8'])
print('GNOMAD LoF',gnomad['obs_lof'],gnomad['exp_lof'],gnomad['oe_lof'],gnomad['oe_lof_lower'],gnomad['oe_lof_upper'],'mis',gnomad['obs_mis'],gnomad['exp_mis'],gnomad['oe_mis'],'pLI',gnomad['pli'])
print('NAGA identity',naga['identity_over_aligned_GLA'],'pocket',naga['pocket_identical'],'/',naga['pocket_n'])
print('CONFORMATION apo core',conf_summary['apo_core_ca_range'],'pocket',conf_summary['apo_pocket8_ca_range'],'side',conf_summary['apo_firstshell_sidechain_range'])
print('HUMAN DGJ ENTRIES',[(x['pdb'],x['uniprot']) for x in human])
print('ASSAYS')
for a in assay_table: print(a['AID'],a['enzyme'],a['numeric_result'],'ratio',a['nominal_ic50_ratio_vs_GLA70nM'])
print('wrote key_findings.json, selectivity_numeric_summary.csv, figure')
