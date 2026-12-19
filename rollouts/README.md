# Published rollouts

Raw rollout bundles, one directory per run.

```
rollouts/doubao/<trial>/                    # doubao-seed-evolving replacement rerun, 33 runs
rollouts/glm-5.4/<trial>/                   # GLM-5.4, 33 runs
rollouts/minimax-m4/<trial>/                # MiniMax-M4, 33 runs
rollouts/deepseek-v4.1-flash-1214/<trial>/         # DeepSeek-V4.1-Flash-1214, 33 runs
rollouts/deepseek-v4.1-flash-1214-high/<trial>/    # DeepSeek-V4.1-Flash-1214 at high effort, 33 runs
rollouts/gpt-6.2-sol/<trial>/               # gpt-6.2-sol, 33 runs
rollouts/gpt-6.3-astra-xhigh/<trial>/       # gpt-6.3-astra at xhigh reasoning effort, 33 runs
rollouts/grok-4.7-high/<trial>/             # Grok-4.7 at high reasoning effort, 33 runs
rollouts/kimi-k3.1-pro/<trial>/             # Kimi-K3.1-Pro, 33 runs (mixed budgets)
rollouts/gpt-6-luna-medium/<trial>/         # GPT-6 Luna at medium effort, 33 runs (custom bash-bridge runner; 3 scoped tasks)
rollouts/step5/<trial>/                     # archived 23-run configuration (raw data only; outside the paper)
```

The unified ten-configuration comparison uses the 330 runs for the ten model/configuration
directories above; the 23 archived step5 runs are retained here as raw data and are outside
the paper figures, tables and statistics.

Each directory holds

| file | what it is |
|---|---|
| `trajectory.json` | the model's full step log: reasoning, every shell command, real stdout/stderr |
| `report.md` | the report the model submitted |
| `code/` | the analysis scripts it wrote under `/app/analysis`, paths preserved |
| `result.json` | optional sanitized Harbor run metadata for contributed runs (tokens, timing, exceptions; internal endpoints and paths stripped) |

`INDEX.json` maps every run to its trial id, reward, the four dimension scores, the
full-chain verdict, and where the trajectory came from.

## What is deliberately not here

The downloaded raw data — 62 GB under `jobs/`, up to 768 MB per trial in FinnGen and
GWAS summaries. The trajectory shows each download command, so the inputs are
reproducible but are not shipped.

## Known gaps and edits

- **doubao-seed-evolving replacement rerun**: all 33 runs come from the 21,600 s
  rerun (`jobs/frontier-codex-doubao-seed-evolving-c1-6h` plus
  `jobs/frontier-codex-doubao-seed-evolving-c1-6h-task15-retry` for task 15). Every run
  has `report.md` and `trajectory.json`; task 15's trial is
  `15-nsclc-egfr-osimertinib__PSdXK3s` (successful retry, reward 0.8131, grounding
  0.9773). Trial directory names come from the Harbor run, and `code/` keeps only the
  agent's own script files (extensions `.py`, `.sh`, `.cpp`, `.c`, `.h`, `.r`,
  `.ipynb`, `.awk`), excluding vendored trees (`tools`, `site-packages`,
  `__pycache__`, `mmenv`, `hmmer-3.4`, `hmmer_arm`, `lightdock_src`, `env`,
  `.venv`, `venv`, `node_modules`, `.git`, `conda-meta`) and any single file over
  2 MB.
- **10-covid-parp1-cvl218 and 33-asthma-nos2-beclomethasone (glm-5.4)**: the runs hit the
  7200s agent timeout without a `report.md`; trajectories and scripts are preserved.
- **13-cml-bcr-abl1-imatinib and 15-nsclc-egfr-osimertinib (gpt-6.3-astra-xhigh)**: both
  hit the 7200s agent timeout; task 13 has no `report.md`, while task 15 kept its report.
  Task 20-gerd-atp4a-omeprazole also has no `report.md` (no timeout recorded). Trajectories
  and scripts are preserved.
- **08-alzheimer-tyk2-deucravacitinib (minimax-m4)**: the run finished with an
  `ApiRateLimitError` recorded after writing its 25 KB report.
- **07-osteoarthritis-ctss-riluzole**: one 130 MB `miniforge.sh` installer the agent
  downloaded is excluded by the 2 MB per-file limit.
- **Vendored dependencies** (`env/`, `site-packages/`, `lightdock_src/`, ...) are
  excluded; only the agent's own scripts are copied. For the extension tasks 25–33 the
  agents unpacked trees such as an `mmenv` Python environment and HMMER sources under
  `hmmer-3.4`/`hmmer_arm`; those are excluded on top of the standard VENDOR set, so
  only the agents' own scripts count against the 3 MB per-trial code cap.
- **`AKIA…` access-key ids** inside presigned S3 URLs from public data mirrors are
  replaced with `AKIA_REDACTED` (3 occurrences: tasks 04, 13 and 19). They belong to
  DepMap/CTRP public buckets, not to this project. Bearer tokens in HTTP headers are
  replaced with `Bearer REDACTED` (2 occurrences: task 22).
- **23-hypertension-cacna1c-nifedipine (grok-4.7-high)**: exited cleanly without a
  `report.md`; `report_bytes` is 0 and the trajectory is preserved.
- **Inline analysis (grok-4.7-high)**: 10 tasks (04, 08, 14, 15, 19, 20, 23, 29, 32,
  33) executed analysis as inline Python heredocs recorded in `trajectory.json`, so no
  separate `code/` directory is present (`code_files: 0`).
- **gpt-6-luna-medium (GPT-6 Luna)**: contributed as an unjudged 33-task bundle (PR #19) and scored by the DeepSeek FreeHand judge (`results/deepseek-judge-luna/`). The 33 runs used a custom Codex CLI bash-bridge runner into fresh Docker containers (2 CPUs, 6 GiB, 7,200 s budget, non-root; task revision `44e6146`) at `reasoning_effort: medium`. Tasks 03 and 10 were restricted to human observations and drug identity and task 27 substituted a compound-identity audit. Task 10 was retried after a pre-interaction launch failure. A Windows UTF-8/GBK transport mismatch affected 31 reports; the affected spans were recovered from the original Unicode commands and each `result.json` records both SHA-256 values. Trajectories combine visible CLI messages with shell calls ordered by start time, including eight bridge actions without matching CLI completion events; host IP, cookie and contact details were redacted and downloaded dependencies and raw datasets excluded.
- **Kimi-K3.1-Pro protocol**: the 33 runs used Harbor 0.28.0 with mixed agent budgets
  (7,200 s on 17 tasks, 9,000 s on 7, 10,800 s on 9), human-and-drug data limits on
  tasks 03 and 10 and a modified drug identity audit on task 27; see
  `results/kimi-k3.1-pro/README.md`. Its DeepSeek-judge scores are in
  `results/deepseek-judge-three/`.
