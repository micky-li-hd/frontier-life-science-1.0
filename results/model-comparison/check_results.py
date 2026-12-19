"""Check the released two-model two-judge verdicts offline with Python 3.11+."""
import argparse
import csv
import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "results"))
from verify_v7 import freehand_judge, gates, reward  # noqa: E402


def verify_row(row, record):
    task = row["task"]
    agent = row["agent"]
    assert agent in {"glm-5.4", "minimax-m4"}
    assert record["agent"] == agent
    assert task.startswith(record["trial"].split("__")[0])
    trial = ROOT / "rollouts" / agent / record["trial"]
    assert (trial / "trajectory.json").stat().st_size > 0
    report = trial / "report.md"
    missing = agent == "glm-5.4" and task[:2] in {"10", "33"}
    assert report.is_file() == (not missing)
    if not missing:
        assert report.stat().st_size >= gates.REPORT_MIN_BYTES
    code = sum(f.is_file() and f.suffix in gates.CODE_SUFFIXES
               for f in (trial / "code").rglob("*"))
    assert code == int(row["code_files"])
    assert record["samples"] == 1 and record["calls"] == int(row["calls"])
    assert record["analysis_files_read"] == int(row["analysis_files_read"])
    verdict = freehand_judge.normalize(record["verdict"])
    for name, item in verdict["dimensions"].items():
        assert item["score"] == float(row["dim_" + name])
    for name, item in verdict["hard_gates"].items():
        assert int(item["triggered"]) == int(row["gate_" + name])
    fired = [k for k, v in verdict["hard_gates"].items() if v["triggered"]]
    result = reward.compute(
        task_id=task, dimensions=verdict["dimensions"], verdicts=verdict["verdicts"],
        gates={}, metrics={"report": None if missing else "proof/report.md", "code_files": code},
        hard_gate_fired=fired, critical_failed=False, judge_skipped=False,
    )
    assert result["reward"] == float(row["reward"])
    for key in ("positive_success", "calibrated_open_success"):
        assert result[key] == int(row[key])
    full = verdict["verdicts"]["full_chain"]
    assert full == row["full_chain_verdict"]
    assert int(row["strict"]) == int(result["positive_success"] and full == "supported")
    assert row["comparison_eligible"] == "False"


def main():
    if not __debug__:
        raise SystemExit("Run without -O so all checks are active")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rollouts", type=Path, help="Pinned rollouts directory")
    bundle = parser.parse_args().rollouts or ROOT / "rollouts"
    agents = ("glm-5.4", "minimax-m4")
    matrix = {}
    with (HERE / "scores.csv").open(encoding="utf-8", newline="") as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 132
    inputs = {}
    for judge, model in (("kimi", "Kimi-K3.1-Pro"), ("glm", "GLM-5.3")):
        data = (HERE / (judge + ".jsonl")).read_bytes().splitlines()
        selected = [r for r in rows if r["judge"] == judge]
        assert len(selected) == len(data) == 66
        seen = set()
        for row, line in zip(selected, data):
            record = json.loads(line)
            assert record["model"] == model
            verify_row(row, record)
            key = row["agent"], row["task"]
            assert key not in seen
            seen.add(key)
            matrix.setdefault(row["task"], {})[row["agent"] + "_" + judge] = row["reward"]
            fingerprint = tuple(record[k] for k in
                                ("trial", "submission", "rubric", "prompt", "viewer"))
            assert inputs.setdefault(key, fingerprint) == fingerprint
        for agent in agents:
            assert {int(t[:2]) for a, t in seen if a == agent} == set(range(1, 34))
            values = [float(r["reward"]) for r in selected if r["agent"] == agent]
            print(model, agent, "all available", len(values), round(statistics.mean(values), 5))
    with (HERE / "comparison.csv").open(encoding="utf-8", newline="") as fp:
        table = list(csv.DictReader(fp))
    assert len(table) == len(matrix) == 33
    columns = [a + "_" + j for j in ("kimi", "glm") for a in agents]
    for row, task in zip(table, sorted(matrix)):
        expected = {col: matrix[task].get(col, "") for col in columns}
        assert row == dict(task=task, shared="Yes", **expected), task
    for col in columns:
        print(col, "shared mean", round(statistics.mean(float(r[col]) for r in table), 5))


if __name__ == "__main__":
    main()
