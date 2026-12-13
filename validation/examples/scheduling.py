"""Replay the short scheduling examples and the root network's graphical horizon test."""

from fractions import Fraction as F
from itertools import product
import json
from math import inf, log, prod, tanh
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "structural"))
from finite_history import MATRICES, verify_matrix_facts
from root_network import GENES, read_rules
import reference


def root_graph():
    """Read the parent names in the Boolean encoding. Auxin is the external action."""
    rules = read_rules()
    parents = []
    for gene in GENES:
        names = {literal.lstrip("!") for term in rules[gene] for literal in term}
        parents.append(sorted(GENES.index(name) for name in names if name != "AUXINS"))
    plt, shr = GENES.index("PLT"), GENES.index("SHR")
    structure = {"n": len(GENES), "U": 2, "pa": [parents, parents], "fac": [[[plt]], [[plt]]]}
    assert shr in parents[shr]
    # Check the unrolled graphs directly for both next-action queries and all
    # histories around the first successful length.
    for length in range(4):
        for word in product(range(2), repeat=length):
            assert not reference.gsep_full(structure, word)
            for action in range(2):
                assert reference.gsep_growth(structure, word, action) == (length == 3)
    # The support recursion stops upon seeing a previously reached level.
    # Its conclusion of infinity is independent of the finite-depth test above.
    full, growth, depth = reference.auto_horizons(structure, Lcap=30)
    assert (full, growth) == (inf, 3)
    return {
        "full_horizon": "infinite",
        "growth_horizon": growth,
        "support_level_repetition_at": depth,
        "initial_to_terminal_self_loop": GENES[shr],
        "endogenous_transition_parents": {
            name: [GENES[i] for i in pa] for name, pa in zip(GENES, parents)
        },
    }


def two_state_edges():
    """Compute the two column mass ratios on every one-step history/next-action pair."""
    matrices = {"a": ((1, 0), (0, 2)), "b": ((F(1, 2), F(1, 2)),) * 2}
    pure_starts = ((1, 0), (0, 1))
    ratios = {}
    for first, next_action in product(matrices, repeat=2):
        values = []
        for start in pure_starts:
            after = [sum(x * y for x, y in zip(row, start)) for row in matrices[first]]
            end = [sum(x * y for x, y in zip(row, after)) for row in matrices[next_action]]
            values.append(F(sum(end), sum(after)))
        ratios[first + next_action] = values
    assert ratios == {"aa": [1, 2], "ab": [1, 1], "ba": [F(3, 2)] * 2, "bb": [1, 1]}
    return {pair: [str(v) for v in values] for pair, values in ratios.items()}


def proxy_certificate():
    """Read two-step edge weights directly from 2 x 2 matrix products."""
    # Integer numerators of the two input matrices; each matrix is divided by 3.
    matrices = MATRICES
    edges = {}
    for letters in product("01", repeat=3):
        word = "".join(letters)
        if "11" in word or word == "000":
            continue
        ratios = []
        for abundance in ((1, 0), (1, 1), (0, 1)):
            for letter in word:
                previous_mass = sum(abundance)
                abundance = tuple(
                    sum(x * y for x, y in zip(row, abundance)) for row in matrices[int(letter)]
                )
            ratios.append(F(sum(abundance), 3 * previous_mass))
        edges[word] = ratios
    assert len(edges) == 4
    inflation = max(
        max(x / mid, mid / x) for first, mid, last in edges.values() for x in (first, last)
    )
    cycle_001 = [edges[word][1] for word in ("001", "010", "100")]
    cycle_01 = [edges[word][1] for word in ("010", "101")]
    assert cycle_001 == [F(47, 39), F(47, 54), F(47, 54)]
    assert cycle_01 == [F(47, 54), F(65, 54)]
    assert inflation == F(329, 324)
    decay_bound = prod(cycle_001) * inflation**3
    growth_bound = prod(cycle_01) / inflation**2
    assert decay_bound < 1 < growth_bound
    # For 0 < x < 1, log x < 2(x-1)/(x+1). The inequality reverses for
    # x > 1. These rational comparisons certify the printed per-step margins.
    assert 2 * (decay_bound - 1) / ((decay_bound + 1) * len(cycle_001)) < -F(15, 1000)
    assert 2 * (growth_bound - 1) / ((growth_bound + 1) * len(cycle_01)) > F(79, 10000)
    exact_error = log(inflation)
    diameter = log(verify_matrix_facts())
    projective_error = diameter * tanh(diameter / 4)
    proxy_means = [log(prod(cycle)) / len(cycle) for cycle in (cycle_001, cycle_01)]
    assert all(-projective_error < mean < projective_error for mean in proxy_means)
    assert f"{exact_error:.5f}" == "0.01531" and f"{projective_error:.5f}" == "0.75290"
    return {
        "edge_rows_pure0_uniform_pure1": {w: [str(r) for r in rs] for w, rs in edges.items()},
        "maximum_error_factor": str(inflation),
        "exact_one_step_log_error": f"{exact_error:.9f}",
        "projective_log_error_bound": f"{projective_error:.9f}",
        "001_upper_log_rate_per_step": f"{log(decay_bound)/len(cycle_001):.9f}",
        "01_lower_log_rate_per_step": f"{log(growth_bound)/len(cycle_01):.9f}",
        "projective_intervals_both_contain_zero": True,
        "001_upper_period_multiplier": str(decay_bound),
        "01_lower_period_multiplier": str(growth_bound),
    }


def cascade_margins():
    """Bound the three cycle products by their common edge margins."""
    low, high, delta = F(19, 40), F(51, 40), F(13, 160)
    no11_period = low**2 * high
    no11_upper = (low + delta) ** 2 * (high + delta)
    alternating_lower = (high - delta) ** 2
    assert no11_upper < F(3, 4) ** 3 and alternating_lower > 1
    inflation = low / (low - delta)
    assert inflation == F(76, 63)
    # Compare the logarithmic gaps by exponentiating and taking sixth powers.
    assert high / low < inflation**6 < (high / low) ** 2
    assert low * inflation < 1 and no11_period * inflation**3 < 1 and high / inflation > 1
    rounded = [
        f"{x:.3f}" for x in (log(high / low) / 3, 2 * log(inflation), 2 * log(high / low) / 3)
    ]
    assert rounded == ["0.329", "0.375", "0.658"]
    return {
        "no11_upper_period_product": str(no11_upper),
        "forced_alternation_lower_per_update": str(high - delta),
        "uniform_edge_error_factor": str(inflation),
        "unrestricted_gap_twice_log_error_no11_gap": rounded,
    }


def twin_chain_margins():
    # At fixed terminal match probability the multiplier is affine in both
    # fitness levels. Evaluate the extremal fitness corners at maximum bit error.
    retention = (1 - 2 * F(1, 20)) ** 6
    match = (1 + retention) / 2
    miss_pair = (1 - match) ** 2
    match_pair = match**2
    endpoints = [
        (F(1, 2) + s * F(1, 20), F(3, 2) + t * F(1, 20)) for s, t in product((-1, 1), repeat=2)
    ]
    max_low = max(b0 * (1 - miss_pair) + b1 * miss_pair for b0, b1 in endpoints)
    min_high = min(b0 * (1 - match_pair) + b1 * match_pair for b0, b1 in endpoints)
    assert max_low < F(61, 100) < 1 < F(103, 100) < min_high
    return {
        "minimum_match_probability": str(match),
        "low_multiplier_upper_bound": str(max_low),
        "high_multiplier_lower_bound": str(min_high),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    results = {
        "root_graphical": root_graph(),
        "retained_edges": two_state_edges(),
        "one_bit_two_step": proxy_certificate(),
        "cascade_margins": cascade_margins(),
        "twin_chain_margins": twin_chain_margins(),
    }
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
