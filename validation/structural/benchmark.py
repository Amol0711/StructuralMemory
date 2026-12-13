"""Recompute the family table from 380 recorded process runs.

The methods pair, antichain and exterior denote Pair, Support and Compound.
Each combination has a warm-up and three measured repetitions. The extra
refresh runs omit the preliminary tests and do not enter the timing table.
All durations in runs.csv are seconds. Empty horizon fields mean unresolved.
"""

from collections import Counter, defaultdict
from decimal import Decimal
from itertools import product
from pathlib import Path
from statistics import median
import csv
import json

from models import fingerprint, instances, preliminary

METHODS = ("pair", "antichain", "exterior")
PARTS = ("input_validation", "precheck", "matrix_construction", "core_decision")
STORAGE = "storage_limit"
TIMEOUT = "time_limit"
REPS = ("warmup", "1", "2", "3")
DATA = Path(__file__).with_name("runs.csv")


def require(condition, context):
    if not condition:
        raise ValueError(f"Inconsistent benchmark data for {context}")


def experiment(runs, item, mode, method):
    """Check one method on one graph, using the 64-bit storage bound."""
    name, data = item["name"], item["structure"]
    signature = fingerprint(data)
    n = data["n"]
    dimension = (2**n) * (2**n - 1) // 2
    pre = preliminary(data) if mode == "preprocessed" else {"full": "", "growth": ""}
    search = "" in pre.values()
    dense = data["U"] * dimension**2 * 8 if search and method == "exterior" else None
    status = "completed"
    if dense and dense > 2**30:
        status = STORAGE
    elif method == "exterior" and name == "dag_06_u3_a3":
        status = TIMEOUT

    require(set(runs) == set(REPS), name)
    times = []
    for rep, row in runs.items():
        where = (name, mode, method, rep)
        require(row["input_sha256"] == signature and row["status"] == status, where)
        require(row["dense_bytes"] == (str(dense) if dense else ""), where)
        for q, value in pre.items():
            require(row["pre_" + q] == value, where)
            if value or status != "completed":
                require(row[q] == value, where)
            else:
                require(row[q] == "infinite" or row[q].isdigit(), where)
        for field in ("full", "growth", "reachable_states", "edges"):
            require(row[field] == runs["warmup"][field], (where, field))
        if method != "exterior" and search:
            count = int(row["reachable_states"])
            require(count > 0 and int(row["edges"]) == data["U"] * count, where)
            if mode == "without_prechecks":
                require(count == 2**n, where)
        else:
            require(row["reachable_states"] == row["edges"] == "", where)

        wall = Decimal(row["parent_wall_seconds"])
        parts = [Decimal(row[p]) for p in PARTS]
        require(wall.is_finite() and wall > 0, where)
        require(all(t.is_finite() and t >= 0 for t in parts), where)
        if status == "completed":
            duration = Decimal(row["decision_seconds"])
            require(0 < duration <= wall and abs(sum(parts) - duration) < Decimal("1e-10"), where)
            if rep != "warmup":
                times.append(duration)
        else:
            require(not row["decision_seconds"], where)
            if status == TIMEOUT:
                require(wall >= 10, where)

    first = runs["warmup"]
    return dict(
        family=item["family"],
        status=status,
        full=first["full"],
        growth=first["growth"],
        reachable_states=first["reachable_states"],
        median_seconds=median(times) if times else None,
    )


def read_benchmark():
    records = {r["name"]: r for r in instances()}
    require(len(records) == 29, "roster")
    refresh = {n for n, r in records.items() if r["family"] == "refresh"}
    keys = set(product(records, ["preprocessed"], METHODS))
    keys.update(product(refresh, ["without_prechecks"], METHODS[:2]))
    runs = defaultdict(dict)
    with DATA.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = row["instance"], row["mode"], row["method"]
            rep = row["iteration"]
            require(key in keys and rep in REPS and rep not in runs[key], key)
            runs[key][rep] = row
    require(len(keys) == 95 and keys == set(runs), "coverage")
    cells = defaultdict(dict)
    for (name, mode, method), group in runs.items():
        cell = experiment(group, records[name], mode, method)
        if mode == "preprocessed":
            cells[name][method] = cell
        else:
            require(cell["full"] == cell["growth"] == "infinite", name)
    for name, trials in cells.items():
        solved = [r for r in trials.values() if r["status"] == "completed"]
        require(len({(r["full"], r["growth"]) for r in solved}) == 1, name)
    return cells, {k: v["structure"]["n"] for k, v in records.items()}


def examples(cells):
    """Check individual median times at three significant figures in ms."""
    expected = {
        "chain_04_separate": ("0.426", "0.332", "19.1"),
        "chain_12_separate": ("1.33", "1.47", STORAGE),
        "chain_04_joint": ("0.367", "0.67", "14.7"),
        "chain_12_joint": ("0.828", "1.24", STORAGE),
        "delay_04_selected": ("0.668", "0.789", "42.5"),
        "dag_08_u3_a3": ("0.537", "0.464", STORAGE),
        "refresh_12": ("0.898", "0.86", "0.735"),
        "cycle_outside_ancestry": ("0.225", "0.317", "0.658"),
    }
    for name, values in expected.items():
        for method, value in zip(METHODS, values):
            trial = cells[name][method]
            if value == STORAGE:
                require(trial["status"] == STORAGE, name)
            else:
                ms = trial["median_seconds"] * 1000
                require(Decimal(format(ms, ".3g")) == Decimal(value), (name, method))


def summarize(cells, sizes, names):
    n = [sizes[name] for name in names]
    states = [
        int(cells[name]["pair"]["reachable_states"])
        for name in names
        if cells[name]["pair"]["reachable_states"] != ""
    ]
    common = [
        name for name in names if all(cells[name][m]["status"] == "completed" for m in METHODS)
    ]
    times = {m: median(cells[name][m]["median_seconds"] * 1000 for name in common) for m in METHODS}
    horizons = Counter(
        (cells[name]["pair"]["full"], cells[name]["pair"]["growth"]) for name in names
    )
    horizon_counts = [
        {"full": a, "growth": b, "instances": k} for (a, b), k in sorted(horizons.items())
    ]
    status = {m: Counter(cells[name][m]["status"] for name in names) for m in METHODS}
    return {
        "instances": len(n),
        "n_range": [min(n), max(n)],
        "pair_searches": len(states),
        "pair_state_range": [min(states), max(states)] if states else None,
        "horizon_counts": horizon_counts,
        "method_status": status,
        "all_completed": len(common),
        "matched_median_decision_ms": {m: float(v) for m, v in times.items()},
        "display_ms": {m: format(v, ".3f") for m, v in times.items()},
        "matched_instances": sorted(common),
    }


def main():
    cells, sizes = read_benchmark()
    examples(cells)
    by_family = defaultdict(list)
    for name, trials in cells.items():
        family = trials["pair"]["family"]
        if family not in ("matched_chain", "branching_dag"):
            family = "other"
        by_family[family].append(name)
    by_family["all"] = list(cells)
    table = {f: summarize(cells, sizes, names) for f, names in by_family.items()}
    # Cases, coordinate range, searched state range, shared cases, median ms.
    printed = {
        "matched_chain": (12, [2, 12], [2, 13], 6, "0.396", "0.391", "16.927"),
        "branching_dag": (9, [4, 8], [3, 10], 5, "0.399", "0.413", "25.487"),
        "other": (8, [0, 12], [3, 12], 8, "0.291", "0.332", "0.539"),
        "all": (29, [0, 12], [2, 13], 19, "0.369", "0.377", "7.932"),
    }
    for family, values in printed.items():
        r = table[family]
        actual = (
            r["instances"],
            r["n_range"],
            r["pair_state_range"],
            r["all_completed"],
            *(r["display_ms"][m] for m in METHODS),
        )
        require(actual == values, family)
    status = table["all"]["method_status"]
    require(status["pair"] == status["antichain"] == {"completed": 29}, "completion")
    require(status["exterior"] == {"completed": 19, TIMEOUT: 1, STORAGE: 9}, "stops")
    require(table["all"]["pair_searches"] == 24, "preliminary tests")
    print(json.dumps(table, indent=2))


if __name__ == "__main__":
    main()
