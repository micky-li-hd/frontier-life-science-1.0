import pysam,time
from pathlib import Path
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90399001-GCST90400000/GCST90399686/harmonised/GCST90399686.h.tsv.gz'
cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','is_strand_flip','rs_id','N_ctrl','n_bbk','is_diff_AF_gnomAD','n_dataset','inv_var_het_p','direction','N_case','hm_coordinate_conversion','hm_code','variant_id']
out=Path('/app/analysis/data/GCST90399686_asthma_16_26.8_27.9.tsv')
f=pysam.TabixFile(url);n=0;t=time.time()
with out.open('w') as h:
 h.write('\t'.join(cols)+'\n')
 for row in f.fetch('16',26800000,27900000):
  h.write(row+'\n');n+=1
print('rows',n,'seconds',round(time.time()-t,2),'bytes',out.stat().st_size)
