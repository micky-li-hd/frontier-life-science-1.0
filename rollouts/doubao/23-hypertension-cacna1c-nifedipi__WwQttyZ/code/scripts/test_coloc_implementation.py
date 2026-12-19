#!/usr/bin/env python3
"""Run the saved coloc ABF functions on synthetic same/distinct-signal controls."""
import ast
import json
import math
from pathlib import Path

import numpy as np

source = Path("analysis/scripts/colocalize_sbp_cacna1c.py").read_text()
tree = ast.parse(source)
needed = {"logsumexp", "wakefield_lbf", "coloc_abf"}
module = ast.Module(body=[n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in needed], type_ignores=[])
namespace = {"np": np, "math": math, "P1": 1e-4, "P2": 1e-4, "P12": 1e-5}
exec(compile(module, "colocalize_sbp_cacna1c.py", "exec"), namespace)
coloc_abf = namespace["coloc_abf"]

n = 300
se = np.full(n, 0.05)

def run(first_index=None, second_index=None):
    beta1 = np.zeros(n)
    beta2 = np.zeros(n)
    if first_index is not None:
        beta1[first_index] = 0.40
    if second_index is not None:
        beta2[second_index] = 0.35
    return coloc_abf(beta1, se, beta2, se, 1.0, 1.0, 0.15 ** 2)

cases = {
    "both_null": run(),
    "trait1_only": run(25, None),
    "trait2_only": run(None, 175),
    "same_causal_variant": run(80, 80),
    "distinct_causal_variants": run(25, 225),
}
summary = {}
for name, result in cases.items():
    summary[name] = {k: v for k, v in result.items() if k.startswith("PP_")}
    summary[name]["top_h4_snp_posterior"] = result["top_h4_snp_posterior"]
    print(name, json.dumps(summary[name], sort_keys=True))

Path("analysis/tables/proof/coloc_synthetic_controls.json").write_text(json.dumps(summary, indent=2))
