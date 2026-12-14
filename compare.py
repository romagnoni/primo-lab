"""Compare primo result JSONs against a reference (HVG-1200), per category and task.

A task difference is REAL if |delta| > 2 * sd, else noise. When both results were
scored on the same splits (same evaluator version, same data hashes, same number
of repeats), sd is the stdev of the paired per-repeat differences. Otherwise it
falls back to the larger of the two per-submission repeat stdevs.
"""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

PAIRED = "paired"
MAX_SD = "max-sd"


def load(path: str | Path) -> dict:
    return json.loads(Path(path).read_text())


def tasks_by_id(result: dict) -> dict[str, dict]:
    return {task["task_id"]: task for task in result["per_task"]}


def same_splits(ref: dict, var: dict) -> bool:
    """Same evaluator version and same data/label files, so the same folds."""
    return ref.get("primomics_version") == var.get("primomics_version") and ref.get(
        "data"
    ) == var.get("data")


def is_paired(ref: dict, var: dict, task_id: str) -> bool:
    if not same_splits(ref, var):
        return False
    a = tasks_by_id(ref)[task_id]["repeat_scores"]
    b = tasks_by_id(var)[task_id]["repeat_scores"]
    return len(a) == len(b) >= 2


def paired_sd(ref_scores: list[float], var_scores: list[float]) -> float:
    diff = np.asarray(var_scores) - np.asarray(ref_scores)
    return float(np.std(diff, ddof=1))


def max_sd(ref_scores: list[float], var_scores: list[float]) -> float:
    sds = [np.std(s, ddof=1) for s in (ref_scores, var_scores) if len(s) >= 2]
    return float(max(sds)) if sds else 0.0


def task_sd(ref: dict, var: dict, task_id: str) -> tuple[float, str]:
    a = tasks_by_id(ref)[task_id]["repeat_scores"]
    b = tasks_by_id(var)[task_id]["repeat_scores"]
    if is_paired(ref, var, task_id):
        return paired_sd(a, b), PAIRED
    return max_sd(a, b), MAX_SD


def classify_diff(delta: float, sd: float) -> str:
    if abs(delta) <= 2 * sd:
        return "noise"
    return "REAL+" if delta > 0 else "REAL-"


def compare(ref: dict, var: dict, name: str) -> None:
    ref_tasks, var_tasks = tasks_by_id(ref), tasks_by_id(var)
    by_cat: dict[str, list[str]] = defaultdict(list)
    for task_id, task in ref_tasks.items():
        if task_id in var_tasks:
            by_cat[task["category"]].append(task_id)

    modes = []
    print(f"=== {name} vs reference ===")
    for cat, task_ids in by_cat.items():
        r = ref["categories"][cat]["mean"]
        v = var["categories"][cat]["mean"]
        rows, counts = [], defaultdict(int)
        for task_id in task_ids:
            rs, vs = ref_tasks[task_id]["score"], var_tasks[task_id]["score"]
            sd, mode = task_sd(ref, var, task_id)
            flag = classify_diff(vs - rs, sd)
            modes.append(mode)
            counts[flag] += 1
            rows.append(
                f"    {task_id}  {vs:7.3f} vs {rs:7.3f}  delta {vs - rs:+.3f}"
                f"  2sd {2 * sd:.3f} ({mode})  {flag}"
            )
        print(
            f"  {cat:<24} {v:.3f} vs {r:.3f}  delta {v - r:+.3f}   "
            f"[{counts['REAL+']} real better, {counts['REAL-']} real worse, "
            f"{counts['noise']} noise]"
        )
        print("\n".join(rows))
    n_paired = modes.count(PAIRED)
    print(f"  sd mode: paired for {n_paired}/{len(modes)} tasks, max-sd otherwise\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variants", nargs="+", help="result JSONs to compare")
    parser.add_argument("--ref", default="results/hvg.json")
    args = parser.parse_args()
    ref = load(args.ref)
    for path in args.variants:
        compare(ref, load(path), Path(path).stem)


if __name__ == "__main__":
    main()
