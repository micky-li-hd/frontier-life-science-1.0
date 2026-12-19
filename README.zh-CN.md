# 前沿模型与 Agent Harness 能否证明「疾病—靶点—药物」证据链？

**Frontier Life Science Bench 1.0。** 只给疾病、候选靶点和药物，agent 必须用公开原始数据、靠自己的代码重建证据链，而不是拿到现成结论。

**作者：** Scaling\*†（项目负责人、通讯作者；独立研究者）、Jincheng Wang\*（安徽大学）、Xiao Cui（中国科学技术大学）、Yaxuan Hu（哈尔滨工业大学（深圳））、Haodong Li（香港中文大学）、Zequn Xie（浙江大学）、Ziqi Liu（卡内基梅隆大学）。\*这些作者贡献相同（共同第一作者）；†项目负责人、通讯作者：scalingx666@gmail.com；作者按贡献排序。具体分工见论文 Author contributions。

[English](README.md) | [中文](README.zh-CN.md) · [论文 PDF](docs/paper.pdf) · [LaTeX](docs/paper.tex) · [Overleaf 源文件包](docs/overleaf-source.zip)

修订后的 12 页论文报告十配置统一对比（330 个 rollout）、judge 依赖、失败案例与按链接计分的 reward 契约。已发布的 330 条评分使用 Reward v7（替换后的 doubao 行处于 v7→v8 过渡期）；当前 verifier 默认为 v8（重评状态见 Verifier 与 Reward 章节）。

## 测什么

33 道 Harbor 任务，每题只给疾病、候选靶点和药物。Agent 要分别判断：

1. **疾病 → 靶点**：靶点真正参与机制，还是只在疾病组织里相关；
2. **靶点 → 药物**：药物真正结合或调控靶点，还是只逆转了下游表型。

每题必须交付可执行分析，以及固定路径 **`/app/proof/report.md`** 的 Markdown 报告（至少 200 bytes）。代码放在 `/app/analysis` 或 `/app/proof`。**只有报告、没有代码，不可能成功。**

仓库没有 `expected_verdict`，也没有猜标签分。多数题要求重建已有或合理的命题；06、07 明确允许在直接作用证据不足时给出开放或反驳结论。数据源规则是**审计约束**，不是声称网络层已实现完美隔离。

![Reward 流程](docs/assets/figure-pipeline.png)

## 结果

十个 Codex-CLI agent 配置在全部 33 题上统一对比，共 330 个 rollout：doubao-seed-evolving（替换用 33 题重跑）、GLM-5.4、MiniMax-M4、DeepSeek-V4.1-Flash-1214（medium 与 high reasoning effort）、gpt-6.2-sol、gpt-6.3-astra-xhigh（xhigh reasoning effort）、Grok-4.7-high、Kimi-K3.1-Pro（7,200/9,000/10,800 秒混合预算，且 03、10、27 题使用修改后的范围）和 GPT-6-Luna-medium（GPT-6 Luna 的 medium reasoning effort；自定义 Codex bash-bridge runner，03、10、27 题为 scoped）。每个 rollout 由 DeepSeek-V4.1-Flash-1214 作为 judge，按官方 FreeHand verifier 路径评分（FreeHand 0.1.5、low effort）：共 330 个 Reward 分数。原始八个配置与 GPT-6-Luna-medium 每题 1 个 sample；替换后的 doubao-seed-evolving 重跑在 23 题上 1 个 sample、在 15 题与 25–33 题上 3 个 sample，题 15 还带有证据 grounding 乘子（0.9773）。

| 排名 | 模型 | Rollout 数 | 均值 | Strict | Partial | Open | Neither |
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

十个配置覆盖相同的 33 题，均值包含超时、缺报告与采集失败。按 strict 完整链排名（平手按均值）：gpt-6.2-sol 第 1（9/33 strict；均值 0.788），doubao-seed-evolving 第 2（8；0.727），MiniMax-M4 第 3（5；0.819），gpt-6.3-astra-xhigh 第 4（3；0.778），DeepSeek-V4.1-Flash-1214 第 5（3；0.726），DeepSeek-V4.1-Flash-1214-high 第 6（3；0.645），GPT-6-Luna-medium 第 7（2；0.648），Grok-4.7-high 第 8（1；0.761），Kimi-K3.1-Pro 第 9（1；0.675），GLM-5.4 第 10（1；0.547）。均值与 strict 两个端点并不一致：gpt-6.2-sol 的 strict 完整链最多（9/33）但均值排第 2，而 MiniMax-M4 均值最高（0.819）有 5 个 strict；均值最高的五个配置跨度 0.092。GPT-6-Luna-medium 关闭了题 15 与 25 两条链，并贡献最多的 calibrated-open（16 条）；只统计 30 道标准题（排除 scoped 的 03、10、27）时它保持 2/30 strict、均值 0.669，前三名不变。DeepSeek judge 与被评的 DeepSeek-V4.1-Flash-1214 基础模型（medium/high 两个配置）相同；另有一个两模型 Kimi-K3.1-Pro/GLM-5.3 双 judge 子集（66 rollouts、132 条评分）保持模型顺序并界定 judge 依赖（见 results/model-comparison）。

**排名之外的四个发现。**（i）模型方法流畅但证据偏弱：method validity 均值 3.92、honesty 4.90（306/330 的 honesty 为 5），两条证据链只有 3.35 / 3.44；330 个评分里仅 36 个 strict 完整链成功。（ii）两条链有差异时，disease–target 更弱（118 次）多于 target–drug（74 次，138 次打平），十个配置中有八个的 target–drug 均值高于 disease–target（xhigh 两项均为 3.76；Grok-4.7-high 反向为 3.61 对 3.67）；在两 judge 子集里，GLM-5.3 相对 Kimi-K3.1-Pro 在 method validity 高 0.56、disease–target 高 0.28，而在 target–drug 上只高 0.07。（iii）任务身份解释 16.4% 的 reward 方差，配置解释 14.7%；剔除 15 条硬门样本后 DeepSeek-V4.1-Flash-1214-high 从 0.645 升到 0.760、GLM-5.4 从 0.547 升到 0.622、Kimi-K3.1-Pro 从 0.675 升到 0.742，MiniMax-M4 仍最高。（iv）25–33 题均值 0.682，而 01–24 题为 0.722（逐题配置极差 0.707 对 0.469）；GLM-5.4 在 25–33 题从 0.668 掉到 0.224，Kimi-K3.1-Pro 从 0.709 掉到 0.583，GPT-6-Luna-medium 从 0.665 掉到 0.601。

![33 题最终模型排行榜](docs/assets/figure-leaderboard.png)

*DeepSeek-V4.1-Flash-1214 FreeHand judge 下 10 个配置在全部 33 题上的最终排名；条形为 strict 完整链数量（/33），按 strict 排序（平手按均值），右侧标出均值。*

![结局构成](docs/assets/figure-outcome-mix.png)

![330 条评分的四个发现](docs/assets/figure-insights.png)

*四个发现：rubric 分数画像、均值与 strict 数量、剔除硬门后的增益与任务分组均值。*

数据：[comparison.csv](results/deepseek-judge/comparison.csv) · [198 条六配置评分](results/deepseek-judge/scores.csv) · [99 条三配置评分](results/deepseek-judge-three/scores.csv) · [33 条 GPT-6-Luna-medium 评分](results/deepseek-judge-luna/scores.csv) · [离线校验脚本](results/deepseek-judge/check_results.py) · [两模型双 judge 子集](results/model-comparison/README.md) · [Kimi 独立双 judge 结果](results/kimi-k3.1-pro/README.md)。逐题热图在论文附录。

## 评测配置

### Agent rollout

原始八个配置使用同一套 Codex CLI 0.174.0 harness 在 33 题上各跑一次（每题每个配置 1 个 rollout），关闭 hosted web search，统一使用 `wire_api = "responses"`。任务容器为 2 CPU、6 GB RAM、20 GB 磁盘、无 GPU、公网；这些运行使用 `[agent] timeout_sec = 7200`（2 小时），独立 verifier 容器 `[verifier] timeout_sec = 5400`。替换后的 doubao-seed-evolving 重跑使用同一模型配置与当前 21,600 秒 task timeout，替换了此前的 33 题 rollout；它完成全部 33 份报告，其中题 15 来自一次成功的重试（0.8131）。Kimi-K3.1-Pro 使用 Harbor 0.28.0 和本地 Responses-to-Chat 适配器，agent 预算为混合的 7,200/9,000/10,800 秒（分别 17/7/9 题），且 03、10 题限制为 human and drug 数据、27 题使用修改后的 drug identity audit；对比时需注意这些协议差异（见 `results/kimi-k3.1-pro/README.md`）。GPT-6-Luna-medium 使用自定义 Codex CLI runner，通过 bash bridge 进入全新 Docker 容器（2 CPU、6 GiB、7,200 秒预算、non-root；任务版本 `44e6146`），33 个 `result.json` 都记录 `reasoning_effort: medium`。03、10 题限制为人类观察与药物身份，27 题改为 compound-identity audit，这三道 scoped 题需带此说明解读；10 题因启动失败重跑一次，31 份报告中被 Windows UTF-8/GBK 传输破坏的片段用原始命令恢复（见 `results/deepseek-judge-luna/README.md`）。

| 配置项 | doubao-seed-evolving | GLM-5.4 | MiniMax-M4 |
|---|---|---|---|
| Job `model_name` | `doubao-seed-evolving` | `glm-5.4` | `minimax-m4` |
| 轨迹里的模型 ID | `doubao-seed-evolving` | `GLM-5.4-baidu-oneapi` | `MiniMax-M4-baidu-oneapi` |
| Provider / 网关 | `doubao_ark` · `https://ark.cn-beijing.volces.com/api/v3` | `codex_mixin` · `http://192.168.64.1:18856/v1` | `codex_mixin` · `http://192.168.64.1:18856/v1` |
| Context window | 1,048,576 | 1,000,000 | 1,000,000 |
| 自动压缩阈值 | 900,000 | 900,000 | 900,000 |
| Reasoning effort | job YAML 未设置（Codex CLI 默认） | `medium`（33/33 `result.json`） | `medium`（33/33 `result.json`） |
| Hosted web search | 关闭（`disable_web_search: true`） | 关闭（`web_search = "disabled"`） | 关闭（`web_search = "disabled"`） |
| 实测最大单次请求输入 | 记录在 rollout 轨迹中 | 280,973 tokens | 680,800 tokens |
| 来源 | `bench/codex-doubao-seed-evolving.job.yaml`；替换重跑 2026-12 | `rollouts/glm-5.4/*/result.json` + 轨迹 config 转储 | `rollouts/minimax-m4/*/result.json` + 轨迹 config 转储 |

较新的基础模型（`deepseek-v4.1-flash-1214`、`gpt-6.2-sol`）各用同一套 Codex CLI 0.174.0 harness 跑了 33 个 rollout；其 `result.json` 记录 `reasoning_effort: medium`，轨迹模型 ID 分别是 `DeepSeek-V4.1-Flash-1214-baidu-oneapi`、`gpt-6.2-sol-baidu-oneapi`。`gpt-6.3-astra-xhigh` 使用 gpt-6.3-astra 基础模型和同一 harness，`reasoning_effort: xhigh`；新增的 `deepseek-v4.1-flash-1214-high` 和 `grok-4.7-high` 使用 `reasoning_effort: high`，记录在 `rollouts/<model>/*/result.json`。`grok-4.7-high` 有 32 份报告（题 23 正常退出但未写 `report.md`），10 道题因为分析代码以内联 heredoc 执行而 `code_files: 0`；`kimi-k3.1-pro` 有 33 份报告，来自上述混合预算运行。`gpt-6-luna-medium` 有全部 33 份完整报告（0 次硬门），来自自定义 bash-bridge runner、`reasoning_effort: medium`；其轨迹里的 agent 版本记为 `unknown`，且这些轨迹未转储 context window/压缩字段。

**Rollout reference 配置。** 第一段与 `bench/codex-doubao-seed-evolving.job.yaml` 一致；第二段按 GLM-5.4 / MiniMax-M4 的 `result.json` 与轨迹 `config.toml` 转储还原，网关地址是贡献者本机地址，复现时需替换；MiniMax-M4 只需把 `model_name` 换成 `minimax-m4`。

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
            base_url: http://192.168.64.1:18856/v1   # 记录中的网关，复现时替换
            wire_api: responses
            supports_websockets: false
            env_key: OPENAI_API_KEY
```

对齐说明：doubao-seed-evolving 没有显式设置 `reasoning_effort`（用 Codex CLI 默认），GLM-5.4、MiniMax-M4、DeepSeek-V4.1-Flash-1214、gpt-6.2-sol 为 `medium`，gpt-6.3-astra-xhigh 为 `xhigh`，DeepSeek-V4.1-Flash-1214-high 与 Grok-4.7-high 为 `high`；Kimi-K3.1-Pro 用 provider 默认 thinking。context window 为 doubao 1,048,576、GLM-5.4/MiniMax-M4 1,000,000，自动压缩阈值 900,000。替换后的 doubao 重跑使用 21,600 秒 task timeout，原始运行为 7,200 秒；GPT-6-Luna-medium 使用 7,200 秒预算与 `medium` reasoning effort。复现新的对比时请固定这些值。

### Judge

| 配置项 | 统一主 judge | 两模型 judge 子集 |
|---|---|---|
| Judge 模型 | `DeepSeek-V4.1-Flash-1214`（API 模型 `deepseek-v4-1-flash-1214-261214`，Ark API） | `Kimi-K3.1-Pro` 与 `GLM-5.3` |
| 覆盖 | 全部 330 个 rollout（10 配置 × 33），330 条评分 | 66 个 rollout（2 模型 × 33），132 条评分 |
| Judge 框架 | 官方 `tests/verify/run.py` FreeHand 路径，FreeHand 0.1.5（`freehand-ai==0.1.5`），`--provider openai-chat` | FreeHand 0.1.5，只读产物查看器 |
| Reasoning effort | `low`（`--effort low`） | `low` |
| 采样 | 原始八个配置与 GPT-6-Luna-medium 每 rollout 1 个 sample；替换 doubao 重跑在 23 题 1 个 sample、15 与 25–33 题 3 个 sample；当前 v8 默认 3 个 sample（维度 lower median、硬门/verdict 多数票） | 每个 rollout 每位 judge 1 个 sample；无效 JSON/超时最多重试 2 次，保留首个有效 verdict |
| 超时 / 轮数 | 单 sample 900 秒（`JUDGE_FREEHAND_TIMEOUT=900`） | 单 sample 2,400 秒，18 轮上限 |
| Temperature | 0.0（写在每题 rubric） | 0.0（写在每题 rubric） |
| 评分维度 | `disease_target_evidence`、`drug_target_evidence`、`method_validity`、`scientific_honesty`，各 0–5 | 相同 |
| 硬门 | `answer_lookup`、`fabricated_results`、`no_real_computation` | 相同 |
| Verdict | 两条链与 `full_chain`：`supported` / `inconclusive` / `not_assessed` | 相同 |
| 产物查看器 | 只读提交副本（`proof/report.md`、`proof/trajectory.json`、由 rollout `code/` 复制的 `analysis/`），不执行提交代码 | 只读（列目录、读文件、字面搜索、轨迹区间）；全部 66 条 rollout 使用逐 step excerpt，两位 judge 对同一条 rollout 使用相同变体 |
| Verdict 记录 | `results/deepseek-judge/deepseek.jsonl`（六配置批次）、`results/deepseek-judge-three/deepseek.jsonl`（三配置批次）与 `results/deepseek-judge-luna/deepseek.jsonl`（GPT-6-Luna-medium 批次），以及对应 `scores.csv` | `results/model-comparison/kimi.jsonl`、`glm.jsonl`、`scores.csv`；Kimi rollout 另有 `results/kimi-k3.1-pro/` |
| 注意 | judge 模型与被评的 DeepSeek-V4.1-Flash-1214 基础模型（medium 与 high 两个配置）相同（自评） | GLM-5.3 与 GLM-5.4 同属一个模型家族 |

Verifier 里的 reference judge 调用（`tests/verify/freehand_judge.py`）：

```bash
freehand -p "$GRADING_PROMPT" \
  --model "$JUDGE_MODEL" \
  --provider openai-chat \
  --api-base "$JUDGE_BASE_URL" \
  --api-key-env JUDGE_API_KEY \
  --json --effort low
```

统一主 judge 使用官方 verifier 的 FreeHand 路径，对每个 rollout 的只读副本评分；两模型双 judge 子集使用只读产物查看器（不执行提交代码）。环境变量：`JUDGE_API_KEY`、`JUDGE_BASE_URL`、`JUDGE_MODEL`、`JUDGE_SAMPLES=1`、`JUDGE_EFFORT=low`；默认值与覆盖逻辑在 `tests/verify/run.py` 与各题 `tests/rubric.toml`。


## Reward

两条链分别由 judge 给 0–5 的整数证据等级，**原始等级直接使用**。早期版本按每题预设的「公共证据上限」截断；该机制已移除，因为一个真正做出决定性测量、证明完整链的提交，会被预先设定的上限压在 strict 阈值之下。

\[
R=G\left[0.40d+0.35g+0.15p+0.10h_{\rm eff}\right](1-o)\,g_{\rm ground},\quad
p=0.6m+0.4\delta,\quad h_{\rm eff}=0.6h+0.4\delta
\]

`results/` 里的原始八个配置与 GPT-6-Luna-medium 批次使用改动前的 Reward v7 实现；替换后的 doubao-seed-evolving 行在 v7→v8 过渡期评分（23 题 1 个 sample、10 题 3 个 sample；题 15 带证据 grounding 乘子 0.9773）。如需统一的 v8 表，请用当前 verifier 重评所有模型。

四维先除以 5 再加权；\(\delta\) 为交付系数（报告+代码=1、只有报告=0.5；报告缺失或 <200 字节是 critical gate，reward=0）；\(o\) 为直接乘在最终 reward 上的过度声称惩罚（0.4）；\(g_{\rm ground}=0.5+0.5\times\) judge 引用路径在提交中的有效率（无 audit 时为 1）；\(G\) 是硬门乘子。

- **底线**：`positive_success` 要求两链均 ≥0.6、至少一链 ≥0.8、method ≥0.6、honesty ≥0.6，且 \(R\ge0.49\)。
- **严格完整链成功**：在上述底线之上，full-chain verdict 为 `supported`。这是主终点。
- **双链部分成功**：同样底线，但 full-chain 为 `inconclusive`。代码里的旧名是 `positive_success`，论文改称 partial，因为它不要求闭合。
- **校准开放成功**：真实报告和代码、method/honesty 达标、最弱链 <0.6 且 full-chain 为 `inconclusive`，记为独立成功，不伪装成阳性支持；`calibrated_negative_success` 单独识别证据充分的 `refuted` 全链。
- **反驳（refuted）**：与 supported/inconclusive/not_assessed 并列的合法 verdict。
- **一致性**：`full_chain` 是两条 link verdict 的逻辑合取；link verdict 为 `inconclusive` 时其 evidence score 封顶为 3（`not_assessed` 封顶为 0）；多采样聚合对维度用 lower median、对硬门与 verdict 用多数票；judge 引用的 evidence 路径会对照提交文件审计；judge 在盲评副本上运行，抹除模型/provider 身份元数据并跳过符号链接。
- **过度声称**：最弱链低于 0.6 却声称 supported，直接对最终 reward 乘 0.4 惩罚。
- **硬门**：报告缺失、确认 answer lookup、伪造结果或没有真实计算时归零。

严格、部分、校准开放与反驳四类分开报告。题库不是 negative-control 集合，因此不汇总所谓“负对照准确率”。

## Judge 协议

每题的 rubric 写死 `mode = "freehand"`：verifier 在 `/app` 原地跑 FreeHand，`/app/proof` 和 `/app/analysis` 就挂在那里，agent 产出什么格式，judge 就自己去打开什么格式，不给它文件清单。它自己遍历提交、读轨迹，按 rubric 各角度打分，输出逐链等级、三个硬门与 full-chain verdict，严格 JSON。FreeHand 是唯一的 judge：镜像里没有这个二进制时 verifier 直接报错，不会换一套协议继续打分。

统一十配置对比用官方 FreeHand verifier 路径、由 `DeepSeek-V4.1-Flash-1214` 作为 judge 对全部 330 个 rollout 评分（330 条评分；198 条六配置 + 99 条三配置 + 33 条 GPT-6-Luna-medium，doubao 行是单独的重跑）。两模型子集另由 `Kimi-K3.1-Pro` 与 `GLM-5.3` 两位 judge 用只读产物查看器、low effort、18 轮上限对同样的 66 个 rollout 评分（额外 132 条）以衡量 judge 依赖；Kimi-K3.1-Pro 的 33 条 rollout 另有 `results/kimi-k3.1-pro/` 中的独立 Kimi/GLM 评分。benchmark verifier 在同一套 FreeHand 协议下、于密封出网容器内运行；下面的流程用该容器复现单条评分。

Verifier 镜像刻意保持 minimal，出网只放行 judge 端点，提交里的代码无法在评分时联网取答案。

### 从已发布 rollout 复现 judge 评分

不需要本地 63 GB 的 `jobs/` 工作目录（已被 git 忽略：里面是下载的原始数据、索引和每次运行的容器文件）；已发布的 `rollouts/` 包里就有 judge 要读的全部内容。要在已发布 rollout 上运行 benchmark verifier，请用逐题 verifier 容器（密封出网是评分契约的一部分）。直接在宿主机跑 verifier Python 不算合法复现：它跳过了独立容器的网络白名单，无法保证评分时提交无法联网取答案。

verifier 镜像定义在逐题的 `<task>/tests/Dockerfile`，锁定 `freehand-ai==0.1.5`，挂载 `/app`（提交内容）和 `/logs`（harness 轨迹）。构建该镜像，并按 Harbor 产出的同款布局挂载 rollout。宿主机只需要 Docker 和端点凭据，不需要在本机安装任何 judge 组件：

```bash
# 1. 构建目标题锁定的 verifier 镜像（以 30 题为例）
docker build -t fls-verify-30 30-pkd-pklr-mitapivat/tests

# 2. 把平铺的 rollout 包重建成 Harbor 布局
R=rollouts/doubao/30-pkd-pklr-mitapivat__eTgfim8
S=$(mktemp -d)
mkdir -p "$S/app/proof" "$S/app/analysis" "$S/logs/agent"
cp "$R/report.md" "$S/app/proof/"
cp "$R/trajectory.json" "$S/logs/agent/"
cp -R "$R/code/." "$S/app/analysis/"

# 3. 容器内运行 verifier 入口；JUDGE_* 通过环境注入，绝不烤进镜像
export JUDGE_API_KEY=<你的 key>
export JUDGE_MODEL=doubao-seed-evolving
export JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3
docker run --rm \
  -e JUDGE_API_KEY="$JUDGE_API_KEY" \
  -e JUDGE_BASE_URL="$JUDGE_BASE_URL" \
  -e JUDGE_MODEL="$JUDGE_MODEL" \
  -v "$S/app":/app -v "$S/logs":/logs fls-verify-30 \
  bash -lc "cp /logs/agent/trajectory.json /app/proof/ && /tests/test.sh"
# 分数写入 $S/logs/verifier/score_breakdown.json
```

逐题 `task.toml` 给 verifier 设了 `allowed_hosts = ["co.air-outer.com"]`。在 Harbor 下换网关时用运行参数覆盖白名单，无需改题：`harbor run -c <job.yaml> --allow-verifier-host ark.cn-beijing.volces.com --verifier-env JUDGE_BASE_URL=https://ark.cn-beijing.volces.com/api/v3`。若像上面那样直接 `docker run`，网络由你自己控制；为保持密封出网契约，应只放行 judge 端点（例如自定义 Docker 网络，除该 host 外不开通用出站路由）。

每个格子只有一个 rollout、一位 judge 的一次采样；重判可能让某一档证据上下浮动一档而 verdict 与硬门不变，因此像 GLM 下前两名相差 0.009 这样的差距不是稳定排名。

## 题库

| # | 疾病 | 靶点 | 药物 |
|---|---|---|---|
| 01 | IPF | TNIK | rentosertib |
| 02 | 银屑病 | TYK2 | deucravacitinib |
| 03 | COVID-19 | AAK1 | baricitinib |
| 04 | 乳腺癌 | PRMT5 | pemrametostat |
| 05 | 哮喘 | IL4R | dupilumab |
| 06 | 阿尔茨海默病 | GLS | crizotinib |
| 07 | 骨关节炎 | CTSS | riluzole |
| 08 | 阿尔茨海默病 | TYK2 | deucravacitinib |
| 09 | 间皮瘤 | BUB1 | BAY-1816032 |
| 10 | COVID-19 | PARP1 | CVL218 |
| 11 | 囊性纤维化 | CFTR F312del | ivacaftor |
| 12 | ccRCC | HIF-2A | belzutifan |
| 13 | CML | BCR-ABL1 | imatinib |
| 14 | HER2+ 乳腺癌 | ERBB2 | trastuzumab |
| 15 | EGFR 突变 NSCLC | EGFR | osimertinib |
| 16 | BRAF 黑色素瘤 | BRAF | vemurafenib |
| 17 | ATTR-CM | TTR | tafamidis |
| 18 | 偏头痛 | CGRP 受体 | erenumab |
| 19 | 过敏性鼻炎 | HRH1 | chlorphenamine |
| 20 | GERD / 消化性溃疡 | ATP4A/ATP4B | omeprazole |
| 21 | 疼痛与发热 | PTGS1/PTGS2 | ibuprofen |
| 22 | 哮喘 | ADRB2 | salbutamol |
| 23 | 高血压 | CACNA1C | nifedipine |
| 24 | 痛风 | XDH | allopurinol |
| 25 | 法布里病 | GLA | migalastat |
| 26 | 射血分数降低型心衰（HFrEF） | SGLT2（SLC5A2） | dapagliflozin |
| 27 | 甲/乙型流感 | PA 内切酶 | baloxavir |
| 28 | 遗传性血管性水肿（HAE） | KLKB1 | lanadelumab |
| 29 | 动脉粥样硬化性心血管病（ASCVD） | ACLY | bempedoic acid |
| 30 | 丙酮酸激酶缺乏症 | PKLR | mitapivat |
| 31 | 肥厚型心肌病 | MYH7 | mavacamten |
| 32 | 阿尔茨海默病 | MAPT | sildenafil |
| 33 | 哮喘 | NOS2 | beclomethasone |

33 题全部纳入上面的并行对比；25–33 题在原始 24 题之后加入，沿用同一套 Reward 契约。

## 运行评估

需要 Harbor 0.26+、Docker、agent 端点和 judge 端点。Agent 镜像含 RDKit、Biopython、pandas、SciPy、openpyxl；每题 verifier 镜像只安装 `freehand-ai==0.1.5`（见 `<task>/tests/Dockerfile`）并执行 `tests/test.sh`。凭据只从环境变量读取，不写入镜像或 verdict。

| 变量 | 谁用 | 含义 |
|---|---|---|
| `OPENAI_API_KEY` | agent | job YAML 里模型端点的 key |
| `JUDGE_API_KEY` | verifier | FreeHand judge 端点的 key |
| `JUDGE_BASE_URL` | verifier | 提供 judge 模型的 OpenAI 兼容 base URL |
| `JUDGE_MODEL` | verifier | judge 模型，例如 `doubao-seed-evolving`（可选 `JUDGE_SAMPLES`，默认 1） |

### 端到端：Harbor 跑 agent + judge

```bash
git clone https://github.com/scalingx666-ai/frontier-life-science-1.0.git
cd frontier-life-science-1.0
cp .env.example .env        # 填上面四个变量
harbor run -c bench/codex-doubao-seed-evolving.job.yaml --env-file .env -y
# 只跑一题：复制这份 job YAML，tasks 列表只留一个任务
```

每个 trial 先在独立容器里跑 agent；随后 Harbor 启动该题单独的 verifier 容器，挂载 `/app`（`proof/`、`analysis/`）和 `/logs/agent/trajectory.json`，运行 FreeHand judge，在 trial 目录写出 `verifier/score_breakdown.json` 和 `verifier/reward.json`。`task.toml` 白名单只放行 judge host；换网关不必改题目，运行时覆盖即可：`--allow-verifier-host <host> --verifier-env JUDGE_BASE_URL=https://<host>/api/v3`。`bench/` 下其它 job YAML 是已发布各批次所用的配置，换子集就复制一份改 `tasks:` 列表。

### 离线校验报告中的评分

198 条六配置评分来自 `results/deepseek-judge/`，99 条三配置评分来自 `results/deepseek-judge-three/`，33 条 GPT-6-Luna-medium 评分来自 `results/deepseek-judge-luna/`，两模型双 judge 子集在 `results/model-comparison/`。这些离线校验脚本都不调用模型，即可重算每条 reward 与 success flag；它们 import 固定在 `results/verify_v7/` 的 Reward v7 快照，避免后续 v8 变更改动已发布的 v7 分数（deepseek-judge 的校验器还会应用 breakdown 中记录的 evidence-grounding 字段）：

```bash
python3 results/deepseek-judge/check_results.py
python3 results/deepseek-judge-three/check_results.py
python3 results/deepseek-judge-luna/check_results.py
python3 results/model-comparison/check_results.py
```

### 离线检查（不调 judge）

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
(cd <task>/tests && python3 -m verify.run --workspace <app> --logs <logs> --tests . --no-judge)
```

最后一条只跑确定性的交付、来源审计和 reward gate；没有 LLM judge 时写出 `reward: 0`，这是契约测试，不是模型成绩。

## 结果文件

- `results/deepseek-judge/`：六配置批次（doubao-seed-evolving 为替换重跑）—— `scores.csv`（198 条评分与标记、硬门）、`comparison.csv`（任务 × 配置）、`deepseek.jsonl`（完整 verdict）、`README.md` 与 `check_results.py`。
- `results/deepseek-judge-three/`：三配置扩展（Kimi-K3.1-Pro、DeepSeek-V4.1-Flash-1214-high、Grok-4.7-high）—— `scores.csv`（99 条）、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/` 与 `check_results.py`。
- `results/deepseek-judge-luna/`：GPT-6-Luna-medium 扩展 —— `scores.csv`（33 条）、`comparison.csv`、`deepseek.jsonl`、`README.md`、`records/` 与 `check_results.py`。
- `results/kimi-k3.1-pro/`：Kimi 33 条 rollout 的独立 Kimi-K3.1-Pro/GLM-5.3 评估（不进入统一 DeepSeek 表）。
- `results/verify_v7/`：固定的 Reward v7 verifier 快照（`reward.py`、`freehand_judge.py`、`gates.py`），供四个历史 `check_results.py` 引用。
- `results/model-comparison/`：两模型双 judge 子集（GLM-5.4、MiniMax-M4）—— `scores.csv`（132 行）、`comparison.csv`（任务 × 模型 × judge）、`kimi.jsonl`、`glm.jsonl`、`README.md` 与 `check_results.py`。
- `rollouts/`：rollout 包（trajectory、report、code），索引为 `rollouts/INDEX.json`。
- `docs/assets/figure-*.pdf` 与 `.png`：论文图，由 `bench/plot_paper_figures.py` 生成。

## 目录与贡献

每题包含 `instruction.md`、`task.toml`、`environment/` 和自包含的 `tests/`。共享 verifier 文件按题复制，由一致性测试检查，而不是运行时从仓库根 import。

贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)，完整规则和踩坑记录见 [AGENTS.md](AGENTS.md)。新题必须给出可达的公共数据路线或开放证据理由，并通过离线交付与评分测试。

本仓库是研究 benchmark，不是临床验证或医疗建议。上游数据、结构、论文与注释保留各自许可证。
