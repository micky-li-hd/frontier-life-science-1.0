#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DATA=Path('/app/analysis/data')
RES=DATA.parent/'results'
RES.mkdir(exist_ok=True)
GENE_START,GENE_END=10_350_528,10_380_608
WINDOWS={
    'gene100kb':(GENE_START-100_000,GENE_END+100_000),
    'gene200kb':(GENE_START-200_000,GENE_END+200_000),
    'P1104A_100kb':(10_352_442-100_000,10_352_442+100_000),
}
N_EQTL={'QTD000316':751,'QTD000356':800,'QTD001000':4729,'QTD000584':3301}
LABELS={'QTD000316':'GTEx_v10_skin','QTD000356':'GTEx_v10_whole_blood','QTD001000':'INTERVAL_blood','QTD000584':'Sun_plasma_TYK2_aptamer'}

gwas=pd.read_csv(DATA/'GCST90472771_TYK2_region_hg38.tsv',sep='\t')
gwas['gwas_beta_alt']=np.where(gwas.effect_allele==gwas.alt if 'alt' in gwas else False,0,np.nan)
# Parse ref/alt from variant id and orient effect to ALT.
parts=gwas.variant_id.str.split('_',expand=True)
gwas['chrom']=parts[0]; gwas['pos']=parts[1].astype(int); gwas['ref']=parts[2]; gwas['alt']=parts[3]
assert ((gwas.effect_allele==gwas.alt)|(gwas.effect_allele==gwas.ref)).all()
gwas['gwas_beta_alt']=np.where(gwas.effect_allele==gwas.alt,gwas.beta,-gwas.beta)
gwas['gwas_varbeta']=gwas.standard_error**2
gwas['gwas_p']=gwas.p_value

mr_rows=[]
merge_counts=[]
for qtd,n in N_EQTL.items():
    path=DATA/f'eqtl_{qtd}_TYK2.parquet'
    if not path.exists(): continue
    eq=pd.read_parquet(path)
    eq=eq.drop_duplicates('variant').copy()
    eq['variant_id']=eq.variant.str.replace('^chr','',regex=True)
    eq=eq.rename(columns={'beta':'eqtl_beta','se':'eqtl_se','pvalue':'eqtl_p','maf':'eqtl_maf','position':'eqtl_position'})
    for window,(lo,hi) in WINDOWS.items():
        gw=gwas[(gwas.pos>=lo)&(gwas.pos<=hi)]
        e=eq[(eq.eqtl_position>=lo)&(eq.eqtl_position<=hi)]
        m=e.merge(gw,on='variant_id',how='inner',suffixes=('','_gwas'))
        m=m[(m.type=='SNP') & (m.eqtl_maf>=0.01) & (m.eqtl_maf<=0.5)]
        m=m[np.isfinite(m.eqtl_beta)&np.isfinite(m.eqtl_se)&np.isfinite(m.gwas_beta_alt)&np.isfinite(m.gwas_varbeta)]
        # Ensure positions and alleles agree.
        m=m[(m.eqtl_position==m.pos)&(m.ref==m.ref)&(m.alt==m.alt)]
        m['snp']=m.variant_id
        m['gwas_MAF']=m.eqtl_maf
        m['eqtl_N']=n
        m['gwas_N']=494544
        m['gwas_s']=36466/494544
        m['eqtl_sdY_est']=m.eqtl_se*np.sqrt(2*m.eqtl_maf*(1-m.eqtl_maf)*n)
        cols=['snp','variant_id','rsid','eqtl_position','ref','alt','eqtl_maf','eqtl_beta','eqtl_se','eqtl_p','eqtl_N','eqtl_sdY_est',
              'gwas_beta_alt','gwas_varbeta','gwas_p','standard_error','cum_eff_sample_size','gwas_N','gwas_s','gwas_MAF']
        out=m[cols].copy()
        out.to_csv(RES/f'coloc_{qtd}_{window}.tsv',sep='\t',index=False)
        merge_counts.append({'qtd':qtd,'tissue':LABELS[qtd],'window':window,'start':lo,'end':hi,'n_snps':len(out)})
        if len(out)<10: continue
        # Wald ratios at lead eQTL, lead GWAS, and coding variants.
        lead_e=out.sort_values('eqtl_p').iloc[0]
        lead_g=out.sort_values('gwas_p').iloc[0]
        selected=[('top_eQTL',lead_e),('top_GWAS',lead_g)]
        for rs in ['rs34536443','rs12720356','rs35251378','rs12720250','rs12720358']:
            x=out[out.rsid.fillna('').str.contains(rs)]
            if len(x): selected.append((rs,x.iloc[0]))
        for label,r in selected:
            bx,by=r.eqtl_beta,r.gwas_beta_alt
            ex,ey=r.eqtl_se,r.standard_error
            ratio=by/bx
            se_ratio=np.sqrt((ey/bx)**2 + (by*ex/bx**2)**2)
            mr_rows.append({'qtd':qtd,'tissue':LABELS[qtd],'window':window,'variant':label,'snp':r.snp,'rsid':r.rsid,
                'eqtl_beta':bx,'eqtl_se':ex,'eqtl_p':r.eqtl_p,'gwas_beta':by,'gwas_se':ey,'gwas_p':r.gwas_p,
                'ratio':ratio,'ratio_se':se_ratio,'ratio_ci_low':ratio-1.96*se_ratio,'ratio_ci_high':ratio+1.96*se_ratio,
                'OR_per_expression_SD':np.exp(ratio),'OR_ci_low':np.exp(ratio-1.96*se_ratio),'OR_ci_high':np.exp(ratio+1.96*se_ratio)})
pd.DataFrame(merge_counts).to_csv(RES/'coloc_merge_counts.tsv',sep='\t',index=False)
mr=pd.DataFrame(mr_rows)
mr.to_csv(RES/'mr_wald_ratios.tsv',sep='\t',index=False)
print('MERGE COUNTS'); print(pd.DataFrame(merge_counts).to_string(index=False))
print('\nSELECTED MR RATIOS (gene100kb)')
print(mr[mr.window=='gene100kb'][['tissue','variant','rsid','eqtl_beta','gwas_beta','ratio','ratio_ci_low','ratio_ci_high','gwas_p']].to_string(index=False))

# IVW using INTERVAL SuSiE credible-set lead variants, approximately independent in 1000G EUR.
qtd='QTD001000'; window='gene200kb'
p=RES/f'coloc_{qtd}_{window}.tsv'
if Path(p).exists():
    d=pd.read_csv(p,sep='\t')
    rsids=['rs35251378','rs12720250','rs12720358']
    inst=[]
    for rs in rsids:
        x=d[d.rsid.fillna('').str.contains(rs)]
        if len(x): inst.append(x.iloc[0])
    inst=pd.DataFrame(inst)
    # Ratio IVW weights ignoring exposure uncertainty, with delta-method ratio variance.
    ratios=inst.gwas_beta_alt/inst.eqtl_beta
    ratio_var=(inst.standard_error/inst.eqtl_beta)**2
    w=1/ratio_var
    beta_ivw=(w*ratios).sum()/w.sum()
    se_ivw=np.sqrt(1/w.sum())
    q=(w*(ratios-beta_ivw)**2).sum()
    df=len(inst)-1
    qp=stats.chi2.sf(q,df)
    print('\nIVW instruments')
    print(inst[['rsid','eqtl_beta','eqtl_se','gwas_beta_alt','standard_error','gwas_p']].to_string(index=False))
    print('ratios',ratios.tolist())
    print(f'IVW beta={beta_ivw:.6f} se={se_ivw:.6f} OR={np.exp(beta_ivw):.4f} 95%CI {np.exp(beta_ivw-1.96*se_ivw):.4f}-{np.exp(beta_ivw+1.96*se_ivw):.4f}; Q={q:.3f} df={df} p={qp:.4g}')
    ivw={'instruments':rsids,'beta':beta_ivw,'se':se_ivw,'OR':float(np.exp(beta_ivw)),
         'OR_ci_low':float(np.exp(beta_ivw-1.96*se_ivw)),'OR_ci_high':float(np.exp(beta_ivw+1.96*se_ivw)),
         'Q':q,'Q_df':df,'Q_p':qp}
    (RES/'mr_ivw_INTERVAL.json').write_text(json.dumps(ivw,indent=2))
