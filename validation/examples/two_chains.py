"""Exact all-column verification for the matched two-chain example and its two schedules."""

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import gcd
from pathlib import Path

import numpy as np

DEPTH = 6
ALPHABET = (0, 1)
STATE_COUNT = 4**DEPTH
SWITCH = 12
STOP = 36
COMMON_DENOM = 2 * 40 ** (2 * DEPTH)
PAIR_VALUES = range(4)
FLIPS = [(1, 0, 3, 2), (2, 3, 0, 1)]


@dataclass
class MassRow:
    coeffs: np.ndarray
    scale: F


def backward(old, action):
    """Propagate a mass row backward through the update and current fitness.

    Each array axis is one stage, indexing its two bits in lexicographic order.
    The shared denominator for the raw update is 2*40^12, since all
    transitions have noise 1/40 and current fitness is 1/2 or 3/2.
    """
    v = old.coeffs
    common_pair = 3 * action
    # Integrate the refreshed first pair against the two Bernoulli error laws.
    y = 39**2 * v[common_pair] + 39 * (v[common_pair ^ 1] + v[common_pair ^ 2]) + v[common_pair ^ 3]
    # Integrate the remaining next-state pairs conditional on their old upstream pairs.
    for stage in range(DEPTH - 1):
        for flip in FLIPS:
            y = 39 * y + np.take(y, flip, axis=stage)
    # Reinsert the old terminal pair. It influences fitness and no transition.
    fit = np.array([3 if p == common_pair else 1 for p in PAIR_VALUES], dtype=object)
    coeffs = y[..., None] * fit
    factor = gcd(*coeffs.flat)
    return MassRow(coeffs // factor, old.scale * F(factor, COMMON_DENOM))


@lru_cache(maxsize=155)
def mass_row(seq):
    if not seq:
        return MassRow(np.ones((4,) * DEPTH, dtype=object), F(1))
    return backward(mass_row(seq[1:]), seq[0])


def common_ratio(new, base):
    if not np.array_equal(base.coeffs, new.coeffs):
        raise AssertionError("Full rows are not proportional")
    return new.scale / base.scale


def pure_factor(after, before, state):
    return (after.scale * after.coeffs[state]) / (before.scale * before.coeffs[state])


def make_reference():
    return tuple(t % 2 for t in range(STOP + 1))


def switched_reference(reference):
    return reference[:SWITCH] + tuple((0, 0, 1, 1)[t % 4] for t in range(STOP + 1 - SWITCH))


def rendered_mass(value):
    """Round the exact ratio to the 17 significant digits used by the plot."""
    with localcontext() as ctx:
        ctx.prec = 17
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def records(results, reference, switched):
    plot = ["T reference_action switched_action reference_mass switched_mass"]
    for t, row in sorted(results.items()):
        ref, ctl = row["reference"], row["switched"]
        plot.append(f"{t} {reference[t]} {switched[t]} {rendered_mass(ref)} {rendered_mass(ctl)}")
    return plot


def forward_double(path, initial):
    """Advance the whole abundance distribution with double-precision operations."""
    shape = (4,) * DEPTH
    abundance = initial.reshape(shape).copy()
    masses = [abundance.sum()]
    for action in path:
        common = 3 * action
        fitness = np.array([1.5 if pair == common else 0.5 for pair in PAIR_VALUES])
        surviving = (abundance * fitness).sum(axis=-1)
        for stage in range(DEPTH - 1):
            for flip in FLIPS:
                surviving = (39 * surviving + np.take(surviving, flip, axis=stage)) / 40
        noise = np.array([39 ** (2 - (pair ^ common).bit_count()) / 1600 for pair in PAIR_VALUES])
        abundance = np.multiply.outer(noise, surviving)
        masses.append(abundance.sum())
    return np.array(masses) / masses[SWITCH]


def check_double(results, reference, switched):
    # Use two pure starts and one nonuniform mixture. The exact mass-row
    # check in main covers every pure start, separately from this check.
    starts = []
    for index in (0, STATE_COUNT - 1):
        start = np.zeros(STATE_COUNT)
        start[index] = 1.0
        starts.append(start)
    start = np.arange(1, STATE_COUNT + 1, dtype=float)
    starts.append(start / start.sum())
    for start in starts:
        for name, sequence in (("reference", reference), ("switched", switched)):
            full = forward_double(sequence[:STOP], start)[DEPTH:]
            exact = [float(results[t][name]) for t in range(DEPTH, STOP + 1)]
            np.testing.assert_allclose(full, exact, atol=0, rtol=2e-12)
    return len(starts)


def main():
    root = Path(__file__).resolve().parent
    s = (1 + (1 - 2 * F(1, 40)) ** DEPTH) / 2
    low, high = F(1, 2) + (1 - s) ** 2, F(1, 2) + s**2
    histories = list(product(ALPHABET, repeat=DEPTH))
    edges = {}
    for w in histories:
        base = mass_row(w)
        for a in ALPHABET:
            full = common_ratio(mass_row(w + (a,)), base)
            assert full == (high if w[0] == a else low)
            edges[w, a] = (w[1:] + (a,), full)
    assert len(histories) == 64 and len(edges) == 128
    assert all(sum(rate == x for _, rate in edges.values()) == 64 for x in (low, high))
    assert len({dest for dest, _ in edges.values()}) == 64
    witness = (0,) * 5
    before, after = mass_row(witness), mass_row(witness + (0,))
    x = (0,) * 6
    xp = (1,) + (0,) * 5
    difference = pure_factor(after, before, x) - pure_factor(after, before, xp)
    expected = (F(19, 20) ** 5) * (1 + F(19, 20) ** 5) / 2
    assert difference == expected and difference > 0
    ref = make_reference()
    ctl = switched_reference(ref)
    assert ref[:SWITCH] == ctl[:SWITCH]
    assert sum(ref[SWITCH:STOP]) == sum(ctl[SWITCH:STOP]) == 12
    rows = {}
    for label, policy in [("reference", ref), ("switched", ctl)]:
        denominator = mass_row(policy[:SWITCH])
        tail = F(1)
        predicted = {DEPTH: tail}
        for t in range(DEPTH, STOP):
            _, rate = edges[policy[t - DEPTH : t], policy[t]]
            tail *= rate
            predicted[t + 1] = tail
            if label == "reference" or t >= SWITCH + DEPTH:
                assert rate == (high if label == "reference" else low)
        for t in range(DEPTH, STOP + 1):
            full = common_ratio(mass_row(policy[:t]), denominator)
            assert full == predicted[t] / predicted[SWITCH]
            rows.setdefault(t, {})[label] = full
    float_starts = check_double(rows, ref, ctl)
    decimal_dat = records(rows, ref, ctl)
    report = {
        "states": STATE_COUNT,
        "history_count": len(histories),
        "edge_count": len(edges),
        "edge_pure_start_checks": STATE_COUNT * len(edges),
        "growth_horizon_five_witness_difference": str(difference),
        "exact_rates": {"high": str(high), "low": str(low)},
        "rate_approximations": {"high": float(high), "low": float(low)},
        "time_range": [DEPTH, STOP],
        "trajectories": 2,
        "plotted_pure_start_checks": 2 * (STOP - DEPTH + 1) * STATE_COUNT,
        "switch_time": SWITCH,
        "lag_transition_ends": SWITCH + DEPTH,
        "T36_over_T12": {k: float(v) for k, v in rows[STOP].items()},
        "floating_point_starts": float_starts,
        "floating_point_relative_tolerance": 2e-12,
    }
    if (root / "matched_schedules.dat").read_text().splitlines() != decimal_dat:
        raise ValueError("Two-chain curve data differ from full-state propagation")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
