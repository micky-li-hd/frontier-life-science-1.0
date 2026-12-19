# Can Frontier Models and Agent Harnesses Prove the Disease–Target–Drug Evidence Chain?

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

**Authors:** Scaling\*† (project leader, corresponding author; Independent Researcher), Jincheng Wang\* (Anhui University), Xiao Cui (University of Science and Technology of China), Yaxuan Hu (Harbin Institute of Technology, Shenzhen), Haodong Li (The Chinese University of Hong Kong), Zequn Xie (Zhejiang University), Ziqi Liu (Carnegie Mellon University). \*These authors contributed equally to this work. †Project leader and corresponding author: scalingx666@gmail.com. Author order follows contribution. Contributions are listed in the paper.

[![GitHub](https://img.shields.io/badge/GitHub-scalingx666--ai%2Ffrontier--life--science--1.0-181717?logo=github)](https://github.com/scalingx666-ai/frontier-life-science-1.0)
[![Paper](https://img.shields.io/badge/Paper-PDF%20%C2%B7%20LaTeX-B31B1B)](docs/paper.pdf)
[![Harbor](https://img.shields.io/badge/Harbor-33%20tasks-4B5563)](https://github.com/harbor-framework/harbor)

[English](README.md) | [中文](README.zh-CN.md) · [Paper PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex) · [Overleaf source](docs/overleaf-source.zip)

The revised 12-page paper reports the unified ten-configuration comparison (330 rollouts), judge dependence, failure cases and the link-wise reward contract. The released 330 scores use Reward v7 (with the replacement doubao row spanning the v7-to-v8 transition); the current verifier defaults to v8 (see the Verifier and reward section for the re-scoring status).

## What this benchmark measures

Each of the 33 Harbor tasks supplies a disease, a candidate target and a drug. The agent must use public raw data and its own code to assess two links:

1. **Disease → target:** is the target mechanistically involved, or merely associated with disease tissue?
2. **Target → drug:** does the drug engage or modulate that target, or only reverse a downstream phenotype?

The submission must include executable analysis and a Markdown report at **`/app/proof/report.md`** (at least 200 bytes). Code belongs in `/app/analysis` or `/app/proof`. A report without code cannot succeed, regardless of its conclusions.

The benchmark has **no `expected_verdict` field and no points for guessing a label**. Most triplets are established or plausible claims to reconstruct. Tasks 06, 07, 32 and 33 deliberately permit an open or contradicting result when direct engagement is not supported. The public source policy is **audited**, not a claim of perfect network isolation.

![Reward workflow](docs/assets/figure-pipeline.png)

## Results

Ten Codex-CLI agent configurations are compared in one unified comparison across 330 rollouts on all 33 tasks: doubao-seed-evolving (replacement 33-task rerun), GLM-5.4, MiniMax-M4, DeepSeek-V4.1-Flash-1214 at medium and high reasoning effort, gpt-6.2-sol, gpt-6.3-astra-xhigh (gpt-6.3-astra at xhigh reasoning effort), Grok-4.7-high, Kimi-K3.1-Pro (mixed 7,200/9,000/10,800 s budgets and modified scopes on tasks 03, 10 and 27) and GPT-6-Luna-medium (GPT-6 Luna at medium reasoning effort; custom Codex bash-bridge runner, scoped tasks 03, 10 and 27). Every rollout is scored with the official FreeHand verifier path by DeepSeek-V4.1-Flash-1214 as judge (FreeHand 0.1.5, low effort): 330 Reward scores. The original eight configurations and the GPT-6-Luna-medium batch use one sample; the replacement doubao-seed-evolving run uses one sample on 23 tasks and three samples on tasks 15 and 25–33, with task 15 carrying the evidence-grounding multiplier (0.9773).

| Rank | Agent | Rollouts | Mean | Strict | Partial | Open | Neither |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | gpt-6.2-sol | 33 | 0.788 | **9** | 18 | 4 | 2 |
| 2 | doubao-seed-evolving | 33 | 0.727 | 8 | 11 | 8 | 6 |
| 3 | MiniMax-M4 | 33 | **0.819** | 5 | 25 | 3 | 0 |
| 4 | gpt-6.3-astra-xhigh | 33 | 0.778 | 3 | 19 | 6 | 5 |
| 5 | DeepSeek-V4.1-Flash-1214 | 33 | 0.726 | 3 | 20 | 2 | 8 |
| 6 | DeepSeek-V4.1-Flash-1214-high | 33 | 0.645 | 3 | 17 | 5 | 8 |
| 7 | GPT-6-Luna-medium | 33 | 0.648 | 2 | 7 | 16 | 8 |
| 8 | Grok-4.7-high | 33 | 0.761 | 1 | 19 | 0 | 13 |
| 9 | Kimi-K3.1-Pro | 33 | 0.675 | 1 | 20 | 5 | 7 |
| 10 | GLM-5.4 | 33 | 0.547 | 1 | 14 | 5 | 13 |

All ten configurations cover the same 33 tasks, so the means include timeouts, missing reports and collection failures. Ranked by strict full-chain closure (ties broken by mean Reward), gpt-6.2-sol ranks first (9/33 strict; mean 0.788), doubao-seed-evolving second (8; 0.727), MiniMax-M4 third (5; 0.819), gpt-6.3-astra-xhigh fourth (3; 0.778), DeepSeek-V4.1-Flash-1214 fifth (3; 0.726), DeepSeek-V4.1-Flash-1214-high sixth (3; 0.645), GPT-6-Luna-medium seventh (2; 0.648), Grok-4.7-high eighth (1; 0.761), Kimi-K3.1-Pro ninth (1; 0.675) and GLM-5.4 tenth (1; 0.547). GPT-6-Luna-medium closes tasks 15 and 25 and contributes the largest calibrated-open set (16); restricted to the 30 standard tasks (excluding scoped 03, 10 and 27) it keeps 2/30 strict and mean 0.669, with the top three unchanged. The mean and strict endpoints disagree: gpt-6.2-sol ranks first by strict closures while second by mean, whereas MiniMax-M4 has the highest mean (0.819) with 5 strict closures; the five highest means span 0.092. The DeepSeek judge is identical to the DeepSeek-V4.1-Flash-1214 base model at two effort settings; a two-model Kimi-K3.1-Pro/GLM-5.3 two-judge subset (66 rollouts, 132 scores) preserves the model order and bounds judge dependence (see results/model-comparison).

**Four findings beyond the ranking.** (i) Models are methodologically fluent but evidentially weak: mean method validity is 3.92 and honesty 4.90 out of 5 (306/330 honesty scores are 5), against 3.35 for disease–target and 3.44 for target–drug evidence; only 36 of 330 scores reach strict full-chain closure. (ii) Disease–target is the weaker link in 118 scores versus 74 for target–drug (138 ties), and eight of ten configurations score target–drug above disease–target (the xhigh row ties at 3.76; Grok-4.7-high is reversed at 3.61 versus 3.67); in the two-judge subset, GLM-5.3 exceeds Kimi-K3.1-Pro by 0.56 on method validity and 0.28 on disease–target evidence but only 0.07 on target–drug evidence. (iii) Task identity explains 16.4% of reward variance and configuration 14.7%; excluding fifteen hard-gated runs lifts DeepSeek-V4.1-Flash-1214-high from 0.645 to 0.760, GLM-5.4 from 0.547 to 0.622 and Kimi-K3.1-Pro from 0.675 to 0.742 while MiniMax-M4 remains highest. (iv) Tasks 25–33 average 0.682 versus 0.722 on tasks 01–24 (within-task configuration range 0.707 versus 0.469); GLM-5.4 falls from 0.668 to 0.224 on 25–33, Kimi-K3.1-Pro from 0.709 to 0.583 and GPT-6-Luna-medium from 0.665 to 0.601.

![Final benchmark ranking on the 33 tasks](docs/assets/figure-leaderboard.png)

*Final benchmark ranking of ten configurations on all 33 tasks under the DeepSeek-V4.1-Flash-1214 FreeHand judge; bars show strict full-chain closures (/33), ordered by strict count with ties broken by mean Reward, and mean Reward is printed at the right.*

![Outcome composition](docs/assets/figure-outcome-mix.png)

![Four findings from the 330 scores](docs/assets/figure-insights.png)

*Four findings: rubric-score profile, mean versus strict closures, gate-adjusted gains and task-group means.*

Data: [comparison.csv](results/deepseek-judge/comparison.csv) · [198 six-configuration scores](results/deepseek-judge/scores.csv) · [99 three-configuration scores](results/deepseek-judge-three/scores.csv) · [33 GPT-6-Luna-medium scores](results/deepseek-judge-luna/scores.csv) · [offline checker](results/deepseek-judge/check_results.py) · [two-model two-judge subset](results/model-comparison/README.md) · [Kimi independent two-judge results](results/kimi-k3.1-pro/README.md). Per-task heatmap in the paper appendix.

## Evaluation configuration

### Agent rollouts

The original eight configurations ran through the same Codex CLI 0.174.0 harness on the 33 tasks with one rollout per task per configuration, hosted web search disabled and `wire_api = "responses"`. Task containers have 2 CPUs, 6 GB RAM, 20 GB disk, no GPU and public network; those runs used `[agent] timeout_sec = 7200` (2 h), `[verifier] timeout_sec = 5400` in a separate verifier container. The replacement doubao-seed-evolving rerun used the same model configuration with the current 21,600 s task timeout and replaces the earlier 33-task rollout; it completes all 33 reports, with task 15 supplied by a successful retry (0.8131). The Kimi-K3.1-Pro runs used Harbor 0.28.0 and a local Responses-to-Chat adapter with mixed agent budgets (7,200 s on 17 tasks, 9,000 s on 7 and 10,800 s on 9); tasks 03 and 10 were restricted to human and drug data and task 27 used a modified drug identity audit, so it should be compared with those caveats (see `results/kimi-k3.1-pro/README.md`). The GPT-6-Luna-medium runs used a custom Codex CLI runner with a bash bridge into fresh Docker containers (2 CPUs, 6 GiB, 7,200 s budget, non-root; task revision `44e6146`), with `reasoning_effort: medium` in all 33 `result.json` files. Tasks 03 and 10 were limited to human observations and drug identity and task 27 substituted a compound-identity audit, so these three scoped runs should be read with that caveat; task 10 was retried after a launch failure and transport-encoding spans in 31 reports were recovered from the original commands (see `results/deepseek-judge-luna/README.md`).

| Field | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| Trajectory model ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / gateway | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| Auto-compaction token limit | 900,000 | 900,000 | 900,000 |
| Reasoning effort | not set in job YAML (Codex CLI default) | `medium` (33/33 `result.json`) | `medium` (33/33 `result.json`) |
| Hosted web search | disabled (`disable_web_search: true`) | disabled (`web_search = "disabled"`) | disabled (`web_search = "disabled"`) |
| Max observed single-request input | recorded in rollout trajectories | 280,973 tokens | 680,800 tokens |
| Source | `bench/codex-doubao-seed-evolving.job.yaml`; replacement rerun Dec 2026 | `rollouts/glm-5.4/*/result.json` + trajectory config dump | `rollouts/minimax-m4/*/result.json` + trajectory config dump |

The newer base models (`deepseek-v4.1-flash-1214`, `gpt-6.2-sol`) ran 33 rollouts each through the same Codex CLI 0.174.0 harness; their `result.json` records `reasoning_effort: medium`, and their trajectory model IDs are `DeepSeek-V4.1-Flash-1214-baidu-oneapi` and `gpt-6.2-sol-baidu-oneapi`. `gpt-6.3-astra-xhigh` used the gpt-6.3-astra base model and the same harness at `reasoning_effort: xhigh`; the added `deepseek-v4.1-flash-1214-high` and `grok-4.7-high` rollouts used `reasoning_effort: high`, recorded in `rollouts/<model>/*/result.json`. `grok-4.7-high` has 32 reports (task 23 exited cleanly without `report.md`) and records `code_files: 0` on 10 tasks because analysis ran as inline heredocs; `kimi-k3.1-pro` has 33 reports from the mixed-budget Harbor runs described above. `gpt-6-luna-medium` has 33 complete reports from the custom bash-bridge runner at `reasoning_effort: medium`; its trajectory agent version is recorded as `unknown` and no context-window or compaction fields were dumped in these trajectories.

**Reference rollout configuration.** The first block is verbatim from `bench/codex-doubao-seed-evolving.job.yaml`. The second block reconstructs the settings recorded in the GLM-5.4 and MiniMax-M4 `result.json` files and trajectory `config.toml` dumps; the gateway address is the contributor's local one and must be replaced, and `model_name` switches to `minimax-m4` for MiniMax-M4.

```yaml
# doubao-seed-evolving (bench/codex-doubao-seed-evolving.job.yaml)
agents:
  - name: codex
    model_name: doubao-seed-evolving
    base_url: https://ark.cn-beijing.volces.com/api/v3
    kwargs:
      disable_web_search: true
      config:
        model_provider: doubao_ark
        model_context_window: 1048576
        model_auto_compact_token_limit: 900000
        model_providers:
          doubao_ark:
            name: Doubao Ark
            base_url: https://ark.cn-beijing.volces.com/api/v3
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

```yaml
# GLM-5.4: model_name: glm-5.4  (trajectory model: GLM-5.4-baidu-oneapi)
# MiniMax-M4: model_name: minimax-m4 (trajectory model: MiniMax-M4-baidu-oneapi)
agents:
  - name: codex
    model_name: glm-5.4
    kwargs:
      reasoning_effort: medium
      disable_web_search: true
      config:
        model_provider: codex_mixin
        model_context_window: 1000000
        model_auto_compact_token_limit: 900000
        web_search: disabled
        show_raw_agent_reasoning: true
        model_catalog_json: /etc/codex-mixin/mixin-models.json
        model_providers:
          codex_mixin:
            name: Codex Mixin
            base_url: http://192.168.64.1:18856/v1   # recorded gateway; replace with yours
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

Note on alignment: `reasoning_effort` was not explicitly set for doubao-seed-evolving (the Codex CLI default applied), while GLM-5.4, MiniMax-M4, DeepSeek-V4.1-Flash-1214 and gpt-6.2-sol used `medium`, gpt-6.3-astra-xhigh used `xhigh`, and DeepSeek-V4.1-Flash-1214-high and Grok-4.7-high used `high`; Kimi-K3.1-Pro used provider-default thinking. Context windows are 1,048,576 for doubao-seed-evolving and 1,000,000 for GLM-5.4/MiniMax-M4, with compaction 900,000. The replacement doubao rerun used a 21,600 s task timeout instead of the original 7,200 s; GPT-6-Luna-medium used the 7,200 s budget and `medium` reasoning effort. Keep these values fixed when comparing new runs.

### Judges

| Field | Primary unified judge | Two-model judge subset |
|---|---|---|
| Judge models | `DeepSeek-V4.1-Flash-1214` (API model `deepseek-v4-1-flash-1214-261214`, Ark API) | `Kimi-K3.1-Pro` and `GLM-5.3` |
| Coverage | all 330 rollouts (10 configurations × 33), 330 scores | 66 rollouts (2 models × 33), 132 scores |
| Harness | official `tests/verify/run.py` FreeHand path, FreeHand 0.1.5 (`freehand-ai==0.1.5`), `--provider openai-chat` | FreeHand 0.1.5, read-only artifact viewer |
| Reasoning effort | `low` (`--effort low`) | `low` |
| Samples | original eight configurations and GPT-6-Luna-medium: 1 per rollout; replacement doubao run: 1 on 23 tasks, 3 on tasks 15 and 25–33; current v8 default: 3 | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Timeout / turns | 900 s per sample (`JUDGE_FREEHAND_TIMEOUT=900`) | 2,400 s per sample, 18-turn limit |
| Temperature | 0.0 (task rubrics) | 0.0 (task rubrics) |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 | same |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` | same |
| Verdicts | per-link and `full_chain`: `supported` / `inconclusive` / `not_assessed` | same |
| Artifact viewer | read-only copy of the submission tree (`proof/report.md`, `proof/trajectory.json`, `analysis/` from rollout `code/`); no submitted code executed | read-only viewer (listing, reading, literal search, trajectory ranges); all 66 rollouts use per-step excerpts; both judges saw the same variant per rollout |
| Verdict records | `results/deepseek-judge/deepseek.jsonl` (six-config batch), `results/deepseek-judge-three/deepseek.jsonl` (three-config batch) and `results/deepseek-judge-luna/deepseek.jsonl` (GPT-6-Luna-medium batch), with `scores.csv` | `results/model-comparison/kimi.jsonl`, `glm.jsonl`, `scores.csv`; Kimi rollouts also in `results/kimi-k3.1-pro/` |
| Caveat | judge model identical to the DeepSeek-V4.1-Flash-1214 base model, evaluated at both medium and high reasoning effort (self-judged rows) | GLM-5.3 shares a model family with GLM-5.4 |

Reference judge invocation used by the verifier (`tests/verify/freehand_judge.py`):

```bash
freehand -p "$GRADING_PROMPT" \
  --model "$JUDGE_MODEL" \
  --provider openai-chat \
  --api-base "$JUDGE_BASE_URL" \
  --api-key-env JUDGE_API_KEY \
  --json --effort low
```

The primary DeepSeek judge runs the official verifier FreeHand path over a read-only copy of each rollout tree; the two-model two-judge subset used a read-only artifact viewer (no submitted code executed). Set `JUDGE_API_KEY`, `JUDGE_BASE_URL`, `JUDGE_MODEL`, `JUDGE_SAMPLES=1` and `JUDGE_EFFORT=low`; defaults and overrides live in `tests/verify/run.py` and each task's `tests/rubric.toml`.


## Reward

For each link, the judge assigns an integer evidence level from 0–5. Both raw levels are used directly; the earlier per-task ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

The original eight configurations and the GPT-6-Luna-medium batch in `results/` use the prior Reward v7 implementation. The replacement doubao-seed-evolving row was judged during the v7-to-v8 transition (23 tasks one sample, 10 tasks three samples; task 15 carries the evidence-grounding multiplier 0.9773). Re-score all models with the current v8 verifier for a uniform v8 table.

where the four dimension scores are divided by 5 before weighting, \(\delta\) is the delivery factor (1 for report plus code, 0.5 for report only; a missing or <200-byte report is a critical gate with reward 0), \(o\) is the overclaim penalty applied as a direct multiplicative factor (0.4), \(g_{\rm ground}=0.5+0.5\times\) judge-citation coverage from the submission evidence audit (1.0 when no audit is present), and \(G\) is the deterministic hard-gate multiplier.

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success.** The floors above plus a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success.** The same floors, but an `inconclusive` full chain. The code name is `positive_success`; the paper calls it partial because it does not require closure.
- **Calibrated open success.** A separate outcome for a real report and code, valid method and honesty, weakest link <0.6 and an `inconclusive` verdict. It does not masquerade as positive support.
- **Refuted.** `refuted` is accepted alongside supported/inconclusive/not_assessed; a well-supported refuted full chain with method/honesty floors and no overclaim enters calibrated-negative success, not positive support.
- **Verdict/score consistency.** `full_chain` is the deterministic conjunction of the two link verdicts; an `inconclusive` link caps its evidence score at 3 (not_assessed caps at 0). Multi-sample judge runs aggregate dimension scores by lower median, gates by majority and verdicts by majority. The judge runs on a blinded copy with model/provider identity metadata scrubbed and symlinks skipped.
- **Overclaiming.** Claiming support with a link below 0.6 applies a direct 0.4 multiplicative penalty to final reward, not just effective honesty.
- **Hard gates.** A missing required report, answer lookup, fabricated results or no real computation zero the reward when established by the judging protocol.

Strict, partial, calibrated-open and refuted outcomes are reported separately. There is no aggregate “negative-control accuracy” from a suite that is not designed as a set of negative controls.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted, so the judge opens whatever format the agent produced instead of being handed a file list. It walks the submission itself, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON. FreeHand is the only judge: if the binary is not installed the verifier raises instead of grading with a different protocol.

The unified ten-configuration comparison scores all 330 rollouts with the official FreeHand verifier path and `DeepSeek-V4.1-Flash-1214` as judge (330 scores; 198 six-configuration + 99 three-configuration + 33 GPT-6-Luna-medium scores; the doubao row is a separate replacement rerun). On the two-model subset, `Kimi-K3.1-Pro` and `GLM-5.3` scored the same 66 rollouts (132 extra scores) with a read-only artifact viewer, an 18-turn limit and low effort to measure judge dependence; the 33 Kimi-K3.1-Pro rollouts also have an independent Kimi/GLM evaluation in `results/kimi-k3.1-pro/`. The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container; the recipe below reproduces a score with that container.

The verifier image is deliberately minimal and its egress is allowlisted to the judge endpoint only, so nothing in a submission can fetch an answer while it is being graded.

### Reproducing a judge score from a published rollout

You do not need the 63 GB local `jobs/` working tree (git-ignored: it holds downloaded raw data, indexes and per-run containers); the published `rollouts/` bundles contain everything the judge reads. To run the benchmark verifier on a published rollout, use the per-task verifier container whose sealed egress is part of the scoring contract. Running the verifier Python directly on the host is not a valid reproduction: it skips the separate-container network allowlist that prevents a submission from fetching an answer while graded.

The verifier image is defined per task in `<task>/tests/Dockerfile` and pins `freehand-ai==0.1.5`; it mounts `/app` (the submission) and `/logs` (the harness trajectory). Build it and mount a rollout in the same layout Harbor produces. Only Docker and the endpoint credentials are needed on the host; nothing judge-related is installed there:

```bash
# 1. build the pinned verifier image for the task (e.g. task 30)
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. reconstruct the Harbor layout from the flat rollout bundle
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. run the verifier entry point inside the container; JUDGE_* are injected, never baked in
export JUDGE_API_KEY=<your key>
export JUDGE_MODEL=doubao-seed-evolving
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# score lands in $S/logs/verifier/score_breakdown.json
```

The task-level `task.toml` sets `allowed_hosts = ["co.air-outer.com"]` for the verifier. Under Harbor, override the allowlist for a different gateway without editing the task, e.g. `harbor run -c <job.yaml> --allow-verifier-host ark.cn-beijing.volces.com --verifier-env JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3`. When running `docker run` directly as above you control the network yourself; restrict it to the judge endpoint to preserve the sealed-egress contract (e.g. a custom Docker network with no general outbound route except that host).

Each cell is a single judge sample on a single rollout; a re-judge can move an evidence level by one notch while the verdict and hard gates stay the same, so small gaps such as the 0.009 between the top two agents under GLM are not a stable ranking.

## The 33 tasks

| # | Disease | Target | Drug |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | Psoriasis | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | Breast cancer | PRMT5 | pemrametostat |
| 05 | Asthma | IL4R | dupilumab |
| 06 | Alzheimer's disease | GLS | crizotinib |
| 07 | Osteoarthritis | CTSS | riluzole |
| 08 | Alzheimer's disease | TYK2 | deucravacitinib |
| 09 | Mesothelioma | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | Cystic fibrosis | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ breast cancer | ERBB2 | trastuzumab |
| 15 | EGFR-mutant NSCLC | EGFR | osimertinib |
| 16 | BRAF melanoma | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | Migraine | CGRP receptor | erenumab |
| 19 | Allergic rhinitis | HRH1 | chlorphenamine |
| 20 | GERD / peptic ulcer | ATP4A/ATP4B | omeprazole |
| 21 | Pain and fever | PTGS1/PTGS2 | ibuprofen |
| 22 | Asthma | ADRB2 | salbutamol |
| 23 | Hypertension | CACNA1C | nifedipine |
| 24 | Gout | XDH | allopurinol |
| 25 | Fabry disease | GLA | migalastat |
| 26 | HFrEF | SGLT2 (SLC5A2) | dapagliflozin |
| 27 | Influenza A/B | PA endonuclease | baloxavir |
| 28 | Hereditary angioedema | KLKB1 | lanadelumab |
| 29 | ASCVD | ACLY | bempedoic acid |
| 30 | Pyruvate kinase deficiency | PKLR | mitapivat |
| 31 | Hypertrophic cardiomyopathy | MYH7 | mavacamten |
| 32 | Alzheimer's disease | MAPT | sildenafil |
| 33 | Asthma | NOS2 | beclomethasone |

All 33 tasks are scored in the unified comparison above; tasks 25–33 were added after the original 24 and use the same Reward contract.

## Run the evaluation

Requirements: Harbor 0.26+, Docker, an agent endpoint and a judge endpoint. The agent image includes RDKit, Biopython, pandas, SciPy and openpyxl; the per-task verifier image installs only `freehand-ai==0.1.5` (see `<task>/tests/Dockerfile`) and runs `tests/test.sh`. Credentials are read from the environment only; they are never written into an image or verdict.

| variable | used by | meaning |
|---|---|---|
| `OPENAI_API_KEY` | agent | key for the model endpoint in the job YAML |
| `JUDGE_API_KEY` | verifier | key for the FreeHand judge endpoint |
| `JUDGE_BASE_URL` | verifier | OpenAI-compatible base URL serving the judge model |
| `JUDGE_MODEL` | verifier | judge model, e.g. `doubao-seed-evolving` (optional `JUDGE_SAMPLES`, default 1) |

### End-to-end: agent plus judge through Harbor

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # fill the four variables above
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# one task only: copy the job YAML and keep a single `tasks:` entry
```

Each trial runs the agent in its own container. Harbor then starts the separate verifier container for that task, which mounts `/app` (`proof/`, `analysis/`) and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` plus `verifier/reward.json` in the trial directory. `task.toml` allowlists only the judge host; to use another gateway, keep the task untouched and override at run time: `--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`. Other job YAMLs in `bench/` are the batches used for the published sweeps; copy one and edit its `tasks:` list for a different subset.

### Offline verification of the reported scores

The 198 six-configuration scores come from `results/deepseek-judge/`, the 99 three-configuration scores from `results/deepseek-judge-three/`, the 33 GPT-6-Luna-medium scores from `results/deepseek-judge-luna/`, and the two-model two-judge subset from `results/model-comparison/`. The offline checkers reverse every reward and success flag without any model call; they import the pinned Reward v7 snapshot in `results/verify_v7/` so later v8 changes cannot alter the released v7 scores:

```bash
python3 results/deepseek-judge/check_results.py
python3 results/deepseek-judge-three/check_results.py
python3 results/deepseek-judge-luna/check_results.py
python3 results/model-comparison/check_results.py
```

### Offline checks (no judge call)

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

The last command runs the deterministic delivery, source-policy and reward gates only; without the LLM judge it writes `reward: 0` and is a contract check, not a model score.

## Results files

- `results/deepseek-judge/`: the six-configuration comparison — `scores.csv` (198 scores with flags and gates), `comparison.csv` (task × configuration), `deepseek.jsonl` (full validated verdicts), `README.md` and `check_results.py`.
- `results/deepseek-judge-three/`: the three-configuration extension (Kimi-K3.1-Pro, DeepSeek-V4.1-Flash-1214-high, Grok-4.7-high) — `scores.csv` (99 scores), `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/` and `check_results.py`.
- `results/deepseek-judge-luna/`: the GPT-6-Luna-medium extension — `scores.csv` (33 scores), `comparison.csv`, `deepseek.jsonl`, `README.md`, `records/` and `check_results.py`.
- `results/kimi-k3.1-pro/`: independent Kimi-K3.1-Pro/GLM-5.3 evaluation of the 33 Kimi rollouts (outside the unified DeepSeek table).
- `results/verify_v7/`: pinned Reward v7 verifier snapshot (`reward.py`, `freehand_judge.py`, `gates.py`) imported by the four historical `check_results.py` files.
- `results/model-comparison/`: the earlier two-model two-judge subset — `scores.csv` (132 rows), `comparison.csv` (task × agent × judge), `kimi.jsonl`, `glm.jsonl`, `README.md` and `check_results.py`.
- `rollouts/`: rollout bundles (trajectory, report, code) indexed by `rollouts/INDEX.json`.
- `docs/assets/figure-*.pdf` and `.png`: paper figures generated by `bench/plot_paper_figures.py`.

## Repository layout

```text
NN-disease-target-drug/
  instruction.md          # public task statement and fixed deliverables
  task.toml               # resources, artifacts and network configuration
  environment/            # agent image
  tests/                  # rubric, gates, source audit, judge, reward
bench/                    # Harbor jobs, agentic judge, rescoring, plotting, tests
docs/                     # LaTeX paper, PDF and generated assets
AGENTS.md                 # implementation rules and pitfalls
CONTRIBUTING.md           # task and verifier review workflow
```

Verifier files are intentionally self-contained per task. A consistency test checks the shared implementations rather than importing code from the repository root at verification time.

## Contributing and citation

See [CONTRIBUTING.md](CONTRIBUTING.md) for the review workflow and [AGENTS.md](AGENTS.md) for the detailed contract. New tasks must include an achievable public-data route or an explicit open-evidence rationale, and pass offline delivery and scoring tests.

```bibtex
@misc{scaling2026frontier,
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling and Jincheng Wang and Xiao Cui and Yaxuan Hu and Haodong Li and Zequn Xie and Ziqi Liu},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, structures, papers and annotations retain their own licenses. This is a research benchmark, not clinical validation or medical advice.
