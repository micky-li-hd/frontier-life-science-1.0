import pandas as pd,numpy as np,json,math
from scipy import stats
R={}
# GTEx median
g=pd.read_csv('/app/analysis/tables/gtex_slc5a1_slc5a2_by_tissue.tsv',sep='\t')
s2=g[g.gene=='SLC5A2'].set_index('tissue').median_tpm
R['gtex_median_tpm']={k:float(s2[k]) for k in ['Kidney - Cortex','Kidney - Medulla','Heart - Left Ventricle','Heart - Atrial Appendage']}
R['gtex_kidney_cortex_to_lv_ratio']=float(s2['Kidney - Cortex']/s2['Heart - Left Ventricle'])
# sample distributions
long=pd.read_csv('/app/analysis/tables/gtex_selected_sample_tpm_long.tsv',sep='\t')
gd={}
for (t,gene),d in long.groupby(['tissue_file','gene']):
 if gene!='SLC5A2': continue
 v=d.tpm
 gd[t]={'n':int(len(v)),'median':float(v.median()),'mean':float(v.mean()),'max':float(v.max()),'n_gt0':int((v>0).sum()),'n_ge0.1':int((v>=.1).sum()),'n_ge1':int((v>=1).sum())}
R['gtex_sample_SLC5A2']=gd
# HFrEF bulk
bulk=pd.read_csv('/app/analysis/tables/GSE161472_target_expression_by_chamber.tsv',sep='\t')
sel=bulk[(bulk.row=='SLC5A2')&(bulk.chamber=='LV')]
R['hfref_bulk_slc5a2_lv']=sel.to_dict('records')
tests=pd.read_csv('/app/analysis/tables/GSE161472_LV_all_rows_tests.tsv',sep='\t')
for gene in ['SLC5A2','SLC5A1','NPPB','MYH7']:
 row=tests[tests.row==gene].iloc[0]
 R[f'hfref_lv_test_{gene}']={k:(float(row[k]) if pd.notna(row[k]) else None) for k in ['nf_n','hf_n','nf_median_fpkm','hf_median_fpkm','nf_detected_gt0','hf_detected_gt0','log2fc_means_logscale','welch_p','welch_q','mw_p']}
adj=pd.read_csv('/app/analysis/tables/GSE161472_LV_adjusted_models.tsv',sep='\t')
for gene in ['SLC5A2','NPPB']:
 row=adj[adj.row==gene].iloc[0]
 R[f'hfref_adjusted_{gene}']={k:float(row[k]) for k in ['beta_HF_log2','se_HF_HC3','p_HF_HC3','n']}
# snRNA
sn=pd.read_csv('/app/analysis/tables/GSE161470_snrna_by_celltype.tsv',sep='\t')
tot=sn.groupby(['group','gene'])[['n_cells','total_UMI','cells_positive']].sum().reset_index()
R['snrna']={}
for group in ['Control','HF']:
 R['snrna'][group]={}
 for gene in ['SLC5A2','SLC5A1']:
  r=tot[(tot.group==group)&(tot.gene==gene)].iloc[0]
  n=int(r.n_cells); pos=int(r.cells_positive)
  R['snrna'][group][gene]={'n_cells':n,'UMI':int(r.total_UMI),'positive_cells':pos,'fraction_positive':pos/n,
    'wilson95':list(stats.binomtest(pos,n).proportion_ci(confidence_level=.95,method='wilson'))}
# GWAS
cols=['chromosome','pos','effect_allele','other_allele','beta','se','eaf','p','rsid','n','hm_coord','hm_code','variant_id']
for scope in ['gene','500kb']:
 df=pd.read_csv(f'/app/analysis/tables/GCST90654628_SLC5A2_{"gene" if scope=="gene" else "500kb"}.tsv',sep='\t')
 # saved c0..c12
 df=df.rename(columns={f'c{i}':cols[i] for i in range(13)})
 for c in ['beta','se','eaf','p','pos']: df[c]=pd.to_numeric(df[c],errors='coerce')
 top=df.loc[df.p.idxmin()]
 rec={'n_variants':int(len(df)),'min_p':float(top.p),'top_rsid':top.rsid,'top_pos':int(top.pos),'beta':float(top.beta),'se':float(top.se),'eaf':float(top.eaf),
      'n_p_lt_5e-8':int((df.p<5e-8).sum()),'n_p_lt_1e-5':int((df.p<1e-5).sum()),'bonferroni_0.05':.05/len(df)}
 if scope=='gene':
  rec['OR_per_effect_allele']=float(math.exp(top.beta))
  rec['OR_95CI']=[float(math.exp(top.beta-1.96*top.se)),float(math.exp(top.beta+1.96*top.se))]
 if scope=='500kb':
  rec['top_distance_beyond_gene_end_bp']=int(top.pos-31490860)
 R[f'gwas_slc5a2_{scope}']=rec
# ClinVar
cv=json.load(open('/app/analysis/tables/clinvar_slc5a2_summary.json'))
R['clinvar']={'n_records':cv['n_records'],'plp_n':cv['plp_n'],'plp_trait_counts':cv['plp_trait_counts'],'hf_annotated_n':len(cv['hf_annotated'])}
# structure
ct=pd.read_csv('/app/analysis/tables/8HEZ_dapagliflozin_contacts_sglt1_map.tsv',sep='\t')
R['structure']={'resolution_A':2.8,'ligand':'LE6/dapagliflozin','contact_residues_le4.5':int(len(ct)),
 'conserved_contacts':int(ct.conserved.sum()),'substitutions':ct[~ct.conserved][['sglt2_resnum','sglt2_aa','sglt1_resnum','sglt1_aa','min_dist_A']].to_dict('records')}
aln=pd.read_csv('/app/analysis/tables/sglt2_to_sglt1_alignment_map.tsv',sep='\t')
aligned=aln.sglt1_resnum.notna()
R['sglt1_alignment']={'identical':int((aln.loc[aligned,'sglt2_aa']==aln.loc[aligned,'sglt1_aa']).sum()),
 'aligned':int(aligned.sum()),'pid':float((aln.loc[aligned,'sglt2_aa']==aln.loc[aligned,'sglt1_aa']).mean())}
# 6A shell from log not table: recompute quickly using text? hardcode parsed via regex executed previously? skip
rms=pd.read_csv('/app/analysis/tables/structure_ca_rmsd_vs_8HEZ.tsv',sep='\t')
R['structure']['tm_rmsd_vs_8HEZ']={r.other:float(r.rmsd_A) for r in rms[rms.subset=='TM'].itertuples()}
pore=pd.read_csv('/app/analysis/tables/pore_clearance_profiles.tsv',sep='\t')
R['pore']={}
for pdb in ['8HEZ','7YNJ','7YNK','9KKW']:
 d=pore[pore.pdb==pdb].set_index('z')['max_clearance_A']
 R['pore'][pdb]={'z45':float(d.loc[45]),'z48':float(d.loc[48]),'z51':float(d.loc[51]),'z81':float(d.loc[81])}
# GTEx eQTL no significant
R['gtex_eqtl']={}
for tissue in ['Kidney_Cortex','Heart_Left_Ventricle']:
 j=json.load(open(f'/app/data/raw/gtex/SLC5A2_eqtl_{tissue}.json'))
 R['gtex_eqtl'][tissue]=int(j.get('paging_info',{}).get('totalNumberOfItems',0))
print(json.dumps(R,indent=2))
json.dump(R,open('/app/analysis/tables/key_results.json','w'),indent=2)
