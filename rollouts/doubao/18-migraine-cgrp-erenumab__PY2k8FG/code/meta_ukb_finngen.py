import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

ROOT = Path("/app")
frame = pd.read_csv(ROOT / "analysis/tables/cross_cohort_selected_variants.csv")
rows = []
for rsid, group in frame.groupby("rsid"):
    ukb = group[group.dataset == "GCST90468142"]
    fin = group[group.dataset == "FinnGen_R11"]
    if ukb.empty or fin.empty:
        continue
    ukb = ukb.iloc[0]
    fin = fin.iloc[0]
    sign = 1.0 if fin.effect_allele == ukb.effect_allele else -1.0
    if fin.effect_allele not in {ukb.effect_allele, ukb.other_allele}:
        continue
    estimates = np.array([ukb.effect, sign * fin.effect])
    ses = np.array([ukb.se, fin.se])
    weights = 1 / ses**2
    beta = float(np.sum(weights * estimates) / np.sum(weights))
    se = float(math.sqrt(1 / np.sum(weights)))
    z = beta / se
    q = float(np.sum(weights * (estimates - beta) ** 2))
    p_het = float(chi2.sf(q, 1))
    i2 = max(0.0, (q - 1) / q) if q > 0 else 0.0
    rows.append({
        "rsid": rsid, "gene": ukb.gene, "aligned_effect_allele": ukb.effect_allele,
        "ukb_beta": estimates[0], "ukb_se": ses[0], "finngen_beta_aligned": estimates[1], "finngen_se": ses[1],
        "meta_beta": beta, "meta_se": se, "meta_z": z, "meta_p": 2 * norm.sf(abs(z)),
        "Cochran_Q_df1": q, "heterogeneity_p": p_het, "I2": i2,
    })
result = pd.DataFrame(rows)
result.to_csv(ROOT / "analysis/tables/meta_ukb_finngen_selected.csv", index=False)
print(result.to_string(index=False))
