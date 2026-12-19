from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path('/app')
c = pd.read_csv(ROOT / 'analysis/processed/depmap_myeloid_dependency_summary.tsv', sep='\t')
k = pd.read_csv(ROOT / 'analysis/processed/imatinib_aid1433_kd.tsv', sep='\t')
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
rng = np.random.default_rng(7)
for i, gene in enumerate(['ABL1', 'BCR', 'KIT', 'SRC']):
    for group, color, x in [(False, '#777777', i - 0.13), (True, '#c43c39', i + 0.13)]:
        values = c.loc[c.CML_BCR_ABL1 == group, gene].dropna()
        jitter = rng.uniform(-0.045, 0.045, len(values))
        axes[0].scatter(np.full(len(values), x) + jitter, values, s=18, alpha=0.75, color=color)
        axes[0].scatter([x], [values.median()], marker='_', s=260, color='black', linewidth=1.5)
axes[0].axhline(0, color='black', lw=0.7)
axes[0].axhline(-1, color='#3366aa', lw=0.7, ls='--')
axes[0].set_xticks(range(4))
axes[0].set_xticklabels(['ABL1', 'BCR', 'KIT', 'SRC'])
axes[0].set_ylabel('CRISPR gene effect (lower = stronger depletion)')
axes[0].set_title('CML (red, n=9) vs other myeloid (gray, n=30)')
axes[0].text(-0.42, -1.08, 'median common-essential control', fontsize=8, color='#3366aa')
top = k.sort_values('Kd_nM').head(18).iloc[::-1]
colors = ['#c43c39' if target == 'ABL1' else '#4477aa' for target in top.target]
axes[1].barh(top.target, top.Kd_nM, color=colors)
axes[1].set_xscale('log')
axes[1].set_xlabel('Kd (nM, log scale)')
axes[1].set_title('AID 1433: 18 lowest-Kd target rows')
axes[1].tick_params(axis='y', labelsize=8)
fig.tight_layout()
fig.savefig(ROOT / 'analysis/figures/dependency_and_selectivity.png', dpi=180)
print('wrote analysis/figures/dependency_and_selectivity.png')
