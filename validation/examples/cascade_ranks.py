"""Verify the product ranks of the baseline cascade using exact arithmetic."""

import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path


def multiply(left, right):
    """Rows label next states and columns label current states."""
    columns = list(zip(*right))
    return [[sum(a * b for a, b in zip(row, column)) for column in columns] for row in left]


def rank(matrix):
    rows = [row.copy() for row in matrix]
    pivots = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(pivots, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[pivots], rows[pivot] = rows[pivot], rows[pivots]
        for i in range(pivots + 1, len(rows)):
            factor = rows[i][column] / rows[pivots][column]
            if factor:
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[pivots])]
        pivots += 1
    return pivots


def check_family(raw_matrices, dimension, expected_rank):
    if len(raw_matrices) != 2 or any(
        len(m) != dimension or any(len(row) != dimension for row in m) for m in raw_matrices
    ):
        raise ValueError(f"Expected two square {dimension}-state matrices")
    matrices = [[[Fraction(entry) for entry in row] for row in m] for m in raw_matrices]
    # Cache only the products at the previous depth, keyed by chronological action words.
    layer = {(u,): m for u, m in enumerate(matrices)}
    counts = {}
    for length in range(2, 7):
        layer = {
            word + (u,): multiply(m, prior)
            for word, prior in layer.items()
            for u, m in enumerate(matrices)
        }
        for word, value in layer.items():
            got = rank(value)
            if got != expected_rank:
                raise ValueError(f"{dimension}-state product {word} has rank {got}")
        counts[str(length)] = len(layer)
    return {"states": dimension, "rank": expected_rank, "words_by_length": counts}


def main():
    default = Path(__file__).resolve().parents[1] / "control/input.json"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=default, help="Baseline transient input JSON")
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    for field, bits in (("state_order_full", 3), ("state_order_visible", 2)):
        expected = ["".join(word) for word in product("01", repeat=bits)]
        if data[field] != expected:
            raise ValueError(f"Unexpected state order in {field}")
    result = {
        "full": check_family(data["full_matrices"], 8, 2),
        "fitness_ancestral_quotient": check_family(data["visible_matrices"], 4, 1),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
