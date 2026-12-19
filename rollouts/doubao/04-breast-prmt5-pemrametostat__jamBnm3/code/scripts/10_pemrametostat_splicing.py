from pathlib import Path
import gzip,json
import numpy as np,pandas as pd
ROOT=Path('/app/analysis'); RES=ROOT/'results'
psi=pd.read_csv(ROOT/'data/GSE236497_diffSplice_PSI.csv.gz')
pcol=[c for c in psi if c.endswith('p-val')][0]; dcol=[c for c in psi if c.endswith('dPSI')][0]
p=psi[pcol].clip(lower=1e-300).values
order=np.argsort(p); q=np.empty_like(p); ranked=p[order]*len(p)/np.arange(1,len(p)+1); ranked=np.minimum.accumulate(ranked[::-1])[::-1]; q[order]=np.minimum(ranked,1); psi['q_BH']=q
psi['abs_dPSI']=psi[dcol].abs()
summary={
 'psi_events':len(psi),
 'psi_p_lt_0.05':int((psi[pcol]<.05).sum()),
 'psi_q_lt_0.05':int((psi.q_BH<.05).sum()),
 'psi_q_lt_0.05_abs_dPSI_ge_0.1':int(((psi.q_BH<.05)&(psi.abs_dPSI>=.1)).sum()),
 'psi_q_lt_0.05_abs_dPSI_ge_0.2':int(((psi.q_BH<.05)&(psi.abs_dPSI>=.2)).sum()),
 'median_abs_dPSI_all':float(psi.abs_dPSI.median()),
 'median_abs_dPSI_q05':float(psi.loc[psi.q_BH<.05,'abs_dPSI'].median()),
}
psi.sort_values('q_BH').to_csv(RES/'pemrametostat_MCF7_RBKO_suppa2_events.csv',index=False)
ir=pd.read_csv(ROOT/'data/GSE236497_diff_ir.tsv.gz',sep='\t')
ir.columns=['event']+list(ir.columns[1:])
summary.update({
 'ir_events':len(ir),
 'ir_tested_padj_nonmissing':int(ir.padj.notna().sum()),
 'ir_padj_lt_0.05':int((ir.padj<.05).sum()),
 'ir_padj_lt_0.05_abs_log2FC_ge_1':int(((ir.padj<.05)&(ir.log2FoldChange.abs()>=1)).sum()),
 'ir_padj_lt_0.05_log2FC_ge_1':int(((ir.padj<.05)&(ir.log2FoldChange>=1)).sum()),
 'ir_padj_lt_0.05_log2FC_le_-1':int(((ir.padj<.05)&(ir.log2FoldChange<=-1)).sum()),
 'ir_median_log2FC_significant':float(ir.loc[ir.padj<.05,'log2FoldChange'].median()),
})
ir.sort_values('padj').head(1000).to_csv(RES/'pemrametostat_MCF7_RBKO_top_intron_retention.csv',index=False)
(RES/'pemrametostat_splicing_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print('\nPSI types significant')
print(psi[psi.q_BH<.05].Splicing_Type.value_counts().to_string())
print('\nTop PSI events')
print(psi.sort_values('q_BH').head(15)[['GeneSymbol','Splicing_Type',dcol,pcol,'q_BH']].to_string(index=False))
