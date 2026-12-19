#!/usr/bin/env python3
"""Offline checker for the GPT-6-Luna-medium DeepSeek-judge scores."""
import csv, json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "results"))
from verify_v7 import freehand_judge, reward  # noqa: E402

rows = list(csv.DictReader((HERE / "scores.csv").open(encoding="utf-8")))
recs = [json.loads(line) for line in (HERE / "deepseek.jsonl").read_text(encoding="utf-8").splitlines()]
assert len(rows) == len(recs) == 33
assert len({(r["agent"], r["task"]) for r in rows}) == 33
assert {r["agent"] for r in rows} == {"gpt-6-luna-medium"}
for row, rec in zip(rows, recs):
    assert row["agent"] == rec["agent"] and row["task"] == rec["task"] and row["trial"] == rec["trial"]
    verdict = freehand_judge.normalize(rec["verdict"])
    for name, item in verdict["dimensions"].items():
        assert item["score"] == float(row["dim_" + name]), (row, name)
    for name, item in verdict["hard_gates"].items():
        assert int(item["triggered"]) == int(row["gate_" + name]), (row, name)
    fired = [k for k, v in verdict["hard_gates"].items() if v["triggered"]]
    result = reward.compute(
        task_id=row["task"], dimensions=verdict["dimensions"], verdicts=verdict["verdicts"],
        gates={}, metrics={"report": "proof/report.md" if (ROOT / "rollouts" / row["agent"] / row["trial"] / "report.md").is_file() else None,
                           "code_files": int(row["code_files"])},
        hard_gate_fired=fired, critical_failed=False, judge_skipped=False,
    )
    assert float(row["reward"]) == result["reward"], row["trial"]
    assert int(row["positive_success"]) == int(result["positive_success"])
    assert int(row["calibrated_open_success"]) == int(result["calibrated_open_success"])
    assert row["full_chain_verdict"] == verdict["verdicts"]["full_chain"]
    assert int(row["strict"]) == int(result["positive_success"] and verdict["verdicts"]["full_chain"] == "supported")
print("all 33 GPT-6-Luna-medium DeepSeek FreeHand scores verified")
