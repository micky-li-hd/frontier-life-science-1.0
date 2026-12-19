# Contributing to Frontier Life Science Bench

A contribution is ready only when another researcher can run it from a clean clone, understand what evidence is being scored, and reproduce the verifier without private notes. Read `AGENTS.md` before changing tasks or scoring code.

## Contribution types

1. **New scientific task:** a defensible disease–target–drug question with a public-data evidence route.
2. **Task correction:** a scientific premise, source policy, deliverable or rubric-brief fix.
3. **Verifier/reward change:** a contract change with boundary tests and a synchronization plan for all affected tasks.
4. **Evaluation:** new rollouts tied to an exact commit and one explicitly named judge protocol. Do not resurrect withdrawn scores.

## New-task checklist

### Scientific design

- [ ] The disease, target and drug are unambiguous; aliases and isoforms do not change the claim silently.
- [ ] The task does not reveal a binding site, discriminating accession, expected experiment or answer phrasing.
- [ ] The disease–target and target–drug links are scientifically separable.
- [ ] Direct engagement is distinguished from expression, docking, signature reversal and downstream rescue.
- [ ] If the public record is genuinely open, the instruction permits `inconclusive` or contradiction instead of presuming support.
- [ ] At least one achievable evidence route has been piloted, or the open-evidence limitation is documented explicitly.

### Rubric (Reward)

- [ ] `tests/rubric.toml` has the correct task id, pair, four dimensions and a `[judge] mode = "freehand"` block matching the canonical tasks.
- [ ] There are no `disease_target_ceiling_level` / `drug_target_ceiling_level` fields.
- [ ] The `brief` states, in plain language, which observations are missing and which claims would be overinterpretation, instead of encoding a numeric cap.
- [ ] The seven `tests/verify/*` files are byte-identical to a canonical task (e.g. `13-cml-bcr-abl1-imatinib`).
- [ ] The rubric gives behavioral anchors without requiring one preferred analysis.
- [ ] There is no `expected`, `expected_verdicts`, label-guessing score or fixed `success_threshold`.

### Delivery and environment

- [ ] `instruction.md` requires exactly `/app/proof/report.md`, Markdown, at least 200 bytes.
- [ ] Code is requested under `/app/analysis` or `/app/proof`; both directories are collected as artifacts.
- [ ] `task.toml` resources, network settings and artifact paths match the implementation.
- [ ] The agent image contains every package needed to read supplied inputs, including openpyxl for XLSX.
- [ ] The minimal text-verifier image does not import agent-only scientific packages.

### Source policy

- [ ] Raw-data and software-documentation hosts are distinguished from ready-made answer sources.
- [ ] Discovery-host classification never exempts a blocked path.
- [ ] Documentation calls the mechanism an audit, not perfect network enforcement.
- [ ] Upstream data, structure and annotation licenses are respected; no restricted answer key is shipped.

## Verifier and reward changes

Use the current  implementation as the base. The seven `tests/verify/*` files are byte-identical across every task; change them deliberately in all tasks at once. Shared implementation tests cover the generic tasks separately from the custom tasks 11/12.

Required boundary cases:

- no report, short report, report in the wrong location;
- report with code and report without code;
- method 0 with otherwise strong dimensions;
- a weak link (below the 0.6 floor) honestly reported as inconclusive versus the same link overclaimed as supported;
- honest `inconclusive` open success versus unsupported positive success;
- each hard gate on and off;
- bool, float, NaN, infinity and out-of-range judge scores;
- agentic malformed JSON, missing verdicts, non-boolean gates and symlink escapes.

Do not change the reward while comparing judges. A judge ablation changes only the judge, with identical rollouts, reward, sampling and commit.

## Judging runs

The verifier runs FreeHand 0.1.5 inside the per-task verifier container with `JUDGE_API_KEY` from the environment. The unified ten-configuration comparison is checked offline by `python3 results/deepseek-judge/check_results.py`, `python3 results/deepseek-judge-three/check_results.py` and `python3 results/deepseek-judge-luna/check_results.py` (and the two-model two-judge subset by `python3 results/model-comparison/check_results.py`); all four recompute every reported reward without model calls. For any new judging run, retain the raw verdicts, submission/rubric/prompt hashes and model metadata. A copied directory alone is not a security boundary.

## Validation before a pull request

```bash
python3 -m compileall -q bench */tests/verify
python3 -m unittest discover -s bench -p 'test_*.py'
python3 bench/build_paper_tables.py
python3 bench/plot_paper_pipeline.py
```

Also run every task's `tests/verify/run.py --no-judge` against a minimal valid workspace and confirm the verifier reward output (`scoring_mode` present). Parse all TOML/YAML files, check shared-file consistency and inspect the diff for credentials. Offline success is not a model score.

If the paper changes, compile `docs/paper.tex` from a clean state and verify that its table, figure, formulas and status section match the current rubrics. Do not commit model results without raw rollouts and complete judge metadata.

## Pull-request description

Include:

- the scientific or engineering problem being fixed;
- affected task ids and whether shared verifier copies changed;
- exact tests run and their outcomes;
- any instruction, rubric-brief or scoring migration;
- explicit confirmation that no API key or private credential is included;
- for evaluations, the commit, agent model, judge protocol, sample count and result artifact paths.

Never include secrets in code, logs, screenshots, verdicts or review comments. Deleting a leaked key from the latest commit does not revoke it; rotate it with the provider and handle git history separately.
