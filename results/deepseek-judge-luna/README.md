# GPT-6-Luna-medium evaluation (DeepSeek-V4.1-Flash-1214 judge)

This directory is the GPT-6-Luna-medium extension to
[../deepseek-judge](../deepseek-judge/README.md) and
[../deepseek-judge-three](../deepseek-judge-three/README.md); the paper's unified
ten-configuration comparison concatenates the three score tables (330 scores total).

33 rollouts (1 configuration × 33 tasks) were scored once each with DeepSeek-V4.1-Flash-1214
(`deepseek-v4-1-flash-1214-261214`, Ark API) using the FreeHand verifier path with the
pinned Reward v7 snapshot in `results/verify_v7/` (FreeHand 0.1.5, low effort, one sample,
900 s per-sample timeout). This is the same judge model and protocol as the 297 scores in
the two sibling tables.

| Configuration | Rollouts | Mean Reward | Strict | Partial | Open | Neither | Hard gates |
|---|---:|---:|---:|---:|---:|---:|---:|
| GPT-6-Luna-medium | 33 | 0.648 | 2 | 7 | 16 | 8 | 0 |

Strict tasks: 15 (NSCLC, EGFR, osimertinib; 0.832) and 25 (Fabry disease, GLA, migalastat;
0.752). Full-chain verdicts: 30 inconclusive, 2 supported, 1 not assessed. No hard gate
fires (answer lookup, fabricated results and no real computation are all 0). Dimension
means (disease-target / drug-target / method / honesty): 2.79 / 2.88 / 3.61 / 4.85.

## Protocol and comparability

- The 33 runs use a custom Codex CLI runner with a bash bridge into fresh Docker containers
  (2 CPUs, 6 GiB, 7,200 s budget, non-root; package mirrors substituted during build) at
  task revision `44e6146`. Reasoning effort is `medium` in all 33 `result.json` files.
- Tasks 03 and 10 were limited to human observations and drug identity, and task 27
  substituted a compound-identity audit. These three **scoped** runs are kept in the
  all-task table with a caveat, like the Kimi-K3.1-Pro scoped tasks; on the 30 standard
  tasks (excluding 03, 10 and 27) GPT-6-Luna-medium keeps 2 strict closures and mean 0.669
  while the top three configurations are unchanged.
- Task 10 was retried after a pre-interaction CLI launch failure (only the completed run is
  indexed). A Windows UTF-8/GBK transport mismatch affected 31 reports; the affected spans
  were recovered from the original Unicode commands, and each `result.json` records both
  the original and repaired SHA-256 values. Trajectories combine visible CLI messages with
  shell calls ordered by start time, including eight bridge actions without matching CLI
  completion events.

## Files

- `scores.csv`: 33 rows with reward, flags, hard gates, four rubric dimensions, code-file
  count and elapsed time.
- `comparison.csv`: task × configuration reward matrix.
- `deepseek.jsonl`: one full validated verdict record per line (dimensions, hard gates,
  verdicts, prompt hash, submission statistics).
- `records/gpt-6-luna-medium/`: per-task judge records (`01.json`–`33.json`).
- `check_results.py`: offline verifier that recomputes every reward and flag from the
  released verdicts with the pinned Reward v7 snapshot (no model calls).

Verify with:

```sh
python3 results/deepseek-judge-luna/check_results.py
```
