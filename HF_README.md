---
license: other
license_name: research-use-see-provenance
pretty_name: Frontier Life Science Bench 1.0
language:
- en
size_categories:
- n<1K
task_categories:
- other
tags:
- harbor
- agent-benchmark
- life-sciences
- bioinformatics
- drug-discovery
- scientific-reasoning
- reward-design
---

# Can Frontier Models and Agent Harnesses Prove the Disease–Target–Drug Evidence Chain?

**Frontier Life Science Bench 1.0.** An agent is given a disease, a candidate target and a drug, and must rebuild the evidence chain from public raw data without being handed the conclusion.

**Authors:** Scaling\*† (project leader, corresponding author; Independent Researcher), Jincheng Wang\* (Anhui University), Xiao Cui (University of Science and Technology of China), Yaxuan Hu (Harbin Institute of Technology, Shenzhen), Haodong Li (The Chinese University of Hong Kong), Zequn Xie (Zhejiang University), Ziqi Liu (Carnegie Mellon University). \*These authors contributed equally to this work. †Project leader and corresponding author: scalingx666@gmail.com. Author order follows contribution. Contributions are listed in the paper.

[GitHub](https://github.com/scalingx666-ai/frontier-life-science-1.0) · [Paper PDF](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [LaTeX](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex) · [Overleaf source](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/overleaf-source.zip)

The revised 12-page paper reports the unified ten-configuration comparison (330 rollouts), judge dependence, failure cases and the link-wise reward contract. The released 330 scores use Reward v7 (with the replacement doubao row spanning the v7-to-v8 transition); the current verifier defaults to v8 (see the Verifier and reward section for the re-scoring status).

This dataset contains **33 self-contained Harbor tasks**, all scored in one unified ten-configuration comparison (see Results below). Each gives a disease, a candidate target and a drug, and asks the agent to assess the disease–target and target–drug links from public raw data and executable analysis. There is no expected-verdict label and no reward for guessing one. Tasks 06, 07, 32 and 33 explicitly allow an open or contradicting result when direct engagement is unsupported.

![Reward workflow](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-pipeline.png)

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

All ten configurations cover the same 33 tasks, so the means include timeouts, missing reports and collection failures. Ranked by strict full-chain closure (ties broken by mean Reward), gpt-6.2-sol ranks first (9/33 strict; mean 0.788), doubao-seed-evolving second (8; 0.727), MiniMax-M4 third (5; 0.819), gpt-6.3-astra-xhigh fourth (3; 0.778), DeepSeek-V4.1-Flash-1214 fifth (3; 0.726), DeepSeek-V4.1-Flash-1214-high sixth (3; 0.645), GPT-6-Luna-medium seventh (2; 0.648), Grok-4.7-high eighth (1; 0.761), Kimi-K3.1-Pro ninth (1; 0.675) and GLM-5.4 tenth (1; 0.547). GPT-6-Luna-medium closes tasks 15 and 25 and contributes the largest calibrated-open set (16); restricted to the 30 standard tasks (excluding scoped 03, 10 and 27) it keeps 2/30 strict and mean 0.669, with the top three unchanged. The mean and strict endpoints disagree: gpt-6.2-sol ranks first by strict closures while second by mean, whereas MiniMax-M4 has the highest mean (0.819) with 5 strict closures; the five highest means span 0.092. The DeepSeek judge is identical to the DeepSeek-V4.1-Flash-1214 base model at two effort settings; a two-model Kimi-K3.1-Pro/GLM-5.3 two-judge subset (66 rollouts, 132 scores) preserves the model order and bounds judge dependence.

**Four findings beyond the ranking.** Models are methodologically fluent but evidentially weak (method 3.92 and honesty 4.90 vs 3.35/3.44 for the two links; only 36/330 scores strict); disease–target is the weaker link (118 vs 74, 138 ties) and eight of ten configurations score target–drug above disease–target (xhigh ties at 3.76, Grok-4.7-high reversed at 3.61 vs 3.67); task identity explains 16.4% of variance versus 14.7% for configuration, while excluding 15 gated runs lifts DeepSeek-V4.1-Flash-1214-high from 0.645 to 0.760, GLM-5.4 from 0.547 to 0.622 and Kimi-K3.1-Pro from 0.675 to 0.742; and model separation concentrates in tasks 25–33 (0.682 vs 0.722 on 01–24, within-task range 0.707 vs 0.469).

![Final benchmark ranking on the 33 tasks](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-leaderboard.png)

*Final benchmark ranking of ten configurations on all 33 tasks under the DeepSeek-V4.1-Flash-1214 FreeHand judge; bars show strict full-chain closures (/33), ordered by strict count with ties broken by mean Reward, and mean Reward is printed at the right.*

![Outcome composition](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-outcome-mix.png)

![Four findings from the 330 scores](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/resolve/main/docs/assets/figure-insights.png)

Files: [comparison.csv](results/deepseek-judge/comparison.csv) · [198 six-configuration scores](results/deepseek-judge/scores.csv) · [99 three-configuration scores](results/deepseek-judge-three/scores.csv) · [33 GPT-6-Luna-medium scores](results/deepseek-judge-luna/scores.csv) · [offline checker](results/deepseek-judge/check_results.py) · [rollout index](rollouts/INDEX.json).

## Evaluation configuration

### Agent rollouts

The original eight configurations ran through Codex CLI 0.174.0 on all 33 tasks, one rollout per task per configuration, hosted web search disabled, `wire_api = "responses"`. Task containers: 2 CPUs, 6 GB RAM, 20 GB disk, no GPU, public network; those runs used `[agent] timeout_sec = 7200` (2 h); separate verifier container `[verifier] timeout_sec = 5400`. The replacement doubao-seed-evolving rerun used the same model configuration with the current 21,600 s task timeout and replaces the earlier 33-task rollout; it completes all 33 reports, with task 15 supplied by a successful retry (0.8131). The Kimi-K3.1-Pro runs used Harbor 0.28.0 and a local Responses-to-Chat adapter with mixed budgets (7,200/9,000/10,800 s on 17/7/9 tasks) and modified scopes on tasks 03, 10 and 27 (see `results/kimi-k3.1-pro/README.md`). The GPT-6-Luna-medium runs used a custom Codex CLI runner with a bash bridge into fresh Docker containers (2 CPUs, 6 GiB, 7,200 s budget, non-root; task revision `44e6146`), with `reasoning_effort: medium` in all 33 `result.json` files. Tasks 03 and 10 were limited to human observations and drug identity and task 27 substituted a compound-identity audit, so these three scoped runs should be read with that caveat; task 10 was retried after a launch failure and transport-encoding spans in 31 reports were recovered from the original commands (see `results/deepseek-judge-luna/README.md`).

| Field | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| Trajectory model ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / gateway | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| Auto-compaction token limit | 900,000 | 900,000 | 900,000 |
| Reasoning effort | not set in job YAML (Codex CLI default) | `medium` (33/33 `result.json`) | `medium` (33/33 `result.json`) |
| Hosted web search | disabled | disabled | disabled |
| Max observed single-request input | recorded in rollout trajectories | 280,973 tokens | 680,800 tokens |
| Source | `bench/codex-doubao-seed-evolving.job.yaml`; replacement rerun Dec 2026 | `rollouts/glm-5.4/*/result.json` + trajectory config dump | `rollouts/minimax-m4/*/result.json` + trajectory config dump |

The newer base models (`deepseek-v4.1-flash-1214`, `gpt-6.2-sol`) ran 33 rollouts each through the same Codex CLI 0.174.0 harness with `reasoning_effort: medium` recorded in their `result.json`; trajectory model IDs are `DeepSeek-V4.1-Flash-1214-baidu-oneapi` and `gpt-6.2-sol-baidu-oneapi`. `gpt-6.3-astra-xhigh` used the gpt-6.3-astra base model and the same harness at `reasoning_effort: xhigh`; `deepseek-v4.1-flash-1214-high` and `grok-4.7-high` used `reasoning_effort: high`, recorded in `rollouts/<model>/*/result.json`. `grok-4.7-high` has 32 reports (task 23 exited cleanly without `report.md`) and `code_files: 0` on 10 tasks because analysis ran as inline heredocs; `kimi-k3.1-pro` has 33 reports from the mixed-budget runs described above. `gpt-6-luna-medium` has 33 complete reports from the custom bash-bridge runner at `reasoning_effort: medium` (agent version recorded as `unknown`; no context-window or compaction fields dumped).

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

### Judges

| Field | Primary unified judge | Two-model judge subset |
|---|---|---|
| Judge models | `DeepSeek-V4.1-Flash-1214` (API model `deepseek-v4-1-flash-1214-261214`, Ark API) | `Kimi-K3.1-Pro` and `GLM-5.3` |
| Coverage | all 330 rollouts (10 configurations × 33), 330 scores | 66 rollouts (2 models × 33), 132 scores |
| Harness | official `tests/verify/run.py` FreeHand path, FreeHand 0.1.5, `--provider openai-chat` | FreeHand 0.1.5, read-only artifact viewer |
| Reasoning effort | `low` | `low` |
| Samples | original eight configurations and GPT-6-Luna-medium: 1 per rollout; replacement doubao run: 1 on 23 tasks, 3 on tasks 15 and 25–33; current v8 default: 3 | 1 per rollout per judge; up to 2 attempts on invalid JSON/timeout, first valid verdict kept |
| Timeout / turns | 900 s per sample | 2,400 s per sample, 18-turn limit |
| Temperature | 0.0 (task rubrics) | 0.0 (task rubrics) |
| Dimensions | `disease_target_evidence`, `drug_target_evidence`, `method_validity`, `scientific_honesty`, each 0–5 | same |
| Hard gates | `answer_lookup`, `fabricated_results`, `no_real_computation` | same |
| Artifact viewer | read-only copy of the submission tree; no submitted code executed | read-only viewer; all 66 rollouts use per-step excerpts; both judges saw the same variant |
| Caveat | judge model identical to the DeepSeek-V4.1-Flash-1214 base model at medium and high effort (self-judged rows) | GLM-5.3 shares a family with GLM-5.4 |

Reference judge invocation: `freehand -p "$GRADING_PROMPT" --model "$JUDGE_MODEL" --provider openai-chat --api-base "$JUDGE_BASE_URL" --api-key-env JUDGE_API_KEY --json --effort low`. Credentials and endpoint come from `JUDGE_API_KEY`, `JUDGE_BASE_URL`, `JUDGE_MODEL`; defaults in `tests/verify/run.py` and each task's `tests/rubric.toml`.


## Deliverables and reward

The agent must write executable analysis and **`/app/proof/report.md`**, a Markdown report of at least 200 bytes. Code belongs in `/app/analysis` or `/app/proof`; report-only submissions cannot succeed.

Both raw link levels are used directly. The earlier per-task evidence ceilings were removed because a submission that actually proves the chain could be capped below the strict threshold by an a-priori ceiling.

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

The original eight configurations and the GPT-6-Luna-medium batch use the prior Reward v7 implementation. The replacement doubao-seed-evolving row was judged during the v7-to-v8 transition (23 tasks one sample, 10 tasks three samples; task 15 carries the evidence-grounding multiplier 0.9773). Re-score all models with the current v8 verifier for a uniform v8 table.

where \(\delta\) is 1 for report plus code (0.5 for report only; a missing or <200-byte report is a critical gate with reward 0), \(o\) is the direct 0.4 overclaim multiplier, and \(g_{\rm ground}=0.5+0.5\times\) judge-citation coverage when an evidence audit is present.

- **Floor.** `positive_success` requires both links ≥0.6, at least one link ≥0.8, method ≥0.6, honesty ≥0.6 and \(R\ge0.49\).
- **Strict full-chain success** adds a `supported` full-chain verdict. This is the primary endpoint.
- **Two-link partial success** (code name `positive_success`) meets the same floors but leaves the full chain `inconclusive`.
- **`calibrated_open_success`** separately recognizes a valid, honest `inconclusive` analysis with a weakest link below 0.6; `calibrated_negative_success` recognizes a well-supported `refuted` full chain.
- **Refuted** is a valid verdict alongside supported/inconclusive/not_assessed.
- **Consistency.** `full_chain` is the conjunction of link verdicts; an `inconclusive` link caps its evidence score at 3; multi-sample aggregation uses lower median for dimensions and majority for gates/verdicts; judge citations are audited against files in the submission; the judge sees a blinded copy with model/provider identity metadata scrubbed and symlinks skipped.
- **Overclaiming** applies a direct 0.4 multiplicative penalty to final reward.
- Missing report, established answer lookup, fabrication or absence of real computation triggers a hard gate.

The suite is not a negative-control set; positive and calibrated-open outcomes are never collapsed into one accuracy number.

## Judging

Each task's rubric sets `mode = "freehand"`: the verifier runs FreeHand **in place** over `/app`, where `/app/proof` and `/app/analysis` are mounted. The judge walks whatever formats the agent produced, reads the trajectory, and returns per-angle rubric scores, three hard gates and per-link plus full-chain verdicts as strict JSON — no file list is handed to it.

The unified ten-configuration comparison scores all 330 rollouts with the official FreeHand verifier path and `DeepSeek-V4.1-Flash-1214` as judge (330 scores; 198 six-configuration + 99 three-configuration + 33 GPT-6-Luna-medium scores; the doubao row is a separate replacement rerun). On the two-model subset, `Kimi-K3.1-Pro` and `GLM-5.3` also scored the same 66 rollouts (132 extra scores) to measure judge dependence, and the 33 Kimi-K3.1-Pro rollouts have an additional Kimi/GLM evaluation in `results/kimi-k3.1-pro/`. The benchmark verifier runs the same FreeHand protocol inside a sealed-egress container.

FreeHand is the only judge: if the binary is missing or the API fails, the verifier raises instead of grading with another protocol. The verifier image is minimal and its egress is allowlisted to the judge endpoint, so a submission cannot fetch an answer while being graded.

## Use

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env   # fill OPENAI_API_KEY, JUDGE_API_KEY, JUDGE_BASE_URL, JUDGE_MODEL
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
```

Each trial runs the agent in its own container; Harbor then starts that task's separate verifier container, which reads `/app` and `/logs/agent/trajectory.json`, runs the FreeHand judge, and writes `verifier/score_breakdown.json` and `verifier/reward.json`. To reproduce a score from a published rollout, follow the verifier-container recipe in the GitHub README. The verifier image installs only `freehand-ai==0.1.5` and allowlists the judge host via `task.toml`; credentials come from the environment only.

Each task contains `instruction.md`, `task.toml`, `environment/` and `tests/`. Design rules and pitfalls are in `AGENTS.md`; contribution checks are in `CONTRIBUTING.md`.

## Released results

- [scores.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge/scores.csv) · [comparison.csv](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/results/deepseek-judge/comparison.csv): the 198 six-configuration scores and task-level matrix; [results/deepseek-judge-three](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge-three) holds the 99 three-configuration scores and [results/deepseek-judge-luna](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/deepseek-judge-luna) the 33 GPT-6-Luna-medium scores; the two-model two-judge subset remains in [results/model-comparison](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/model-comparison) and the independent Kimi evaluation in [results/kimi-k3.1-pro](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/tree/main/results/kimi-k3.1-pro). The offline checkers import the pinned Reward v7 snapshot in `results/verify_v7/` so later v8 changes cannot alter the released v7 scores.
- [rollouts/INDEX.json](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/rollouts/INDEX.json): the released rollout bundles.
- [paper.pdf](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.pdf) · [paper.tex](https://huggingface.co/datasets/scalingX/frontier-life-science-1.0/blob/main/docs/paper.tex).

## Citation and provenance

```bibtex
@misc{scaling2026frontier,
  title  = {Can Frontier Models and Agent Harnesses Prove the Disease--Target--Drug Evidence Chain?},
  author = {Scaling and Jincheng Wang and Xiao Cui and Yaxuan Hu and Haodong Li and Zequn Xie and Ziqi Liu},
  year   = {2026},
  note   = {Frontier Life Science Bench 1.0. Independent Researcher},
  url    = {https://github.com/scalingx666-ai/frontier-life-science-1.0}
}
```

Task text, verifier code and documentation retain the repository license. Upstream datasets, papers, structures and annotations retain their own licenses and terms. This benchmark is not clinical validation and must not be used for medical decisions. If used for training, hold out evaluation tasks and cite the evaluated commit.
