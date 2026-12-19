# DeepSeek-V4.1-Flash-1214 judge for Kimi-K3.1-Pro, DeepSeek-V4.1-Flash-1214-high and Grok-4.7-high

This directory is the three-configuration extension to [../deepseek-judge](../deepseek-judge/README.md);
the GPT-6-Luna-medium batch (33 scores) is in
[../deepseek-judge-luna](../deepseek-judge-luna/README.md), and the paper's unified
ten-configuration comparison concatenates the three score tables (330 scores total).

99 rollouts (3 configurations × 33 tasks) were scored once each with DeepSeek-V4.1-Flash-1214
(`deepseek-v4-1-flash-1214-261214`, Ark API) using the FreeHand verifier path from `main`
at `44e6146` (FreeHand 0.1.5, low effort, one sample, 900 s per-sample timeout, original
Reward v7 implementation). This is the same judge model and protocol as the six-configuration
evaluation in `results/deepseek-judge/`, so the numbers are comparable to that table.

| Configuration | Rollouts | Mean Reward | Strict | Positive | Calibrated open | Answer-lookup gates |
|---|---:|---:|---:|---:|---:|---:|
| Grok-4.7-high | 33 | **0.7613** | 1 | 20 | 0 | 0 |
| Kimi-K3.1-Pro | 33 | 0.6748 | 1 | 21 | 5 | 3 (02, 03, 28) |
| DeepSeek-V4.1-Flash-1214-high | 33 | 0.6452 | 3 | 20 | 5 | 5 (02, 03, 04, 16, 19) |

Strict tasks: Grok-4.7-high `25`; Kimi-K3.1-Pro `25`; DeepSeek-V4.1-Flash-1214-high `13, 25, 28`.

Dimension means (disease-target / drug-target / method / honesty):
- Grok-4.7-high: 3.67 / 3.61 / 4.03 / 4.97
- Kimi-K3.1-Pro: 3.36 / 3.45 / 4.03 / 4.97
- DeepSeek-V4.1-Flash-1214-high: 3.45 / 3.48 / 3.91 / 4.79

Notes:
- `strict` = `positive_success` and `full_chain_verdict == "supported"`.
- The sibling six-configuration table in `results/deepseek-judge/` contributes 29 strict closures of its 198 scores (including the doubao-seed-evolving replacement rerun) and the GPT-6-Luna-medium table contributes 2 of 33; together the three tables total 36 strict closures of 330 scores.
- All 5 answer-lookup gates for DeepSeek-V4.1-Flash-1214-high and all 3 for Kimi-K3.1-Pro are
  judge policy decisions about using PubChem BioAssay / FDA review tables / compiled activity
  records as key drug-target numbers; no fabricated-results or no-real-computation gates fired.
- Kimi-K3.1-Pro was also scored by Kimi-K3.1-Pro and GLM-5.3 in
  `results/kimi-k3.1-pro/` (outside the unified ten-configuration leaderboard); judge dependence is visible on
  the answer-lookup gates (DeepSeek judge gates 02/03/28 vs Kimi judge only 28).
- Raw per-trial judged records are under `records/<run>/<task>.json`.
