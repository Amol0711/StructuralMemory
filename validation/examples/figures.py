"""Cross-check the cycle bounds by simple cycles and the plotted mass ratios."""

from collections import defaultdict
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_EVEN, getcontext
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import product
from pathlib import Path
import json
from rates import results

getcontext().prec = 70


def growth_table():
    """Generate constrained simple cycles independently with suffixes of length max(2,L)."""

    def legal(seq):
        return "11" not in seq and "000" not in seq

    def edge(word, a, x):
        i, j = x
        for digit in word:
            i, j = (i + j, i + 2 * j) if digit == "0" else (2 * i + j, i + 3 * j)
        return F(2 * i + 3 * j if a == "0" else 3 * i + 4 * j, 3 * (i + j))

    def cmp(x, y):
        u = x[0] ** y[1]
        v = y[0] ** x[1]
        return (u > v) - (u < v)

    def logf(value):
        return (D(value.numerator) / value.denominator).ln()

    rows = results()
    assert [int(c[0]) for c in rows] == [1, 2, 4, 6]
    a, b = (3 + D(5).sqrt()) / 6, (5 + D(5).sqrt()) / 6
    truth = [(a * a * b).ln() / 3, (a * b).ln() / 2]
    signs = {}
    for row in rows:
        L = int(row[0])
        k = max(2, L)
        err_factor = F(1)
        adj = defaultdict(list)
        for bits in product("01", repeat=k):
            w = "".join(bits)
            if not legal(w):
                continue
            for act in "01":
                if not legal(w + act):
                    continue
                g = edge(w[-L:], act, (1, 1))
                adj[w].append((w[1:] + act, g))
                r = [edge(w[-L:], act, x) for x in [(1, 0), (0, 1)]]
                err_factor = max(err_factor, max(r) / g, g / min(r))
        cycles = []

        def walk(start, vertex, visited, p):
            for v, g in adj[vertex]:
                if v == start:
                    cycles.append((p * g, len(visited)))
                elif v > start and v not in visited:
                    walk(start, v, visited | {v}, p * g)

        for start in tuple(adj):
            walk(start, start, {start}, F(1))
        cycles.sort(key=cmp_to_key(cmp))
        means = [logf(p) / k for p, k in [cycles[0], cycles[-1]]]
        sharp = logf(err_factor)
        projective = D(6).ln() * ((D(6).sqrt() - 1) / (D(6).sqrt() + 1)) ** (L - 1)
        vals = means + [projective, sharp, max(abs(x - y) for x, y in zip(means, truth))]
        for j, (s, value) in enumerate(zip(row[1:], vals, strict=True)):
            expected = value.quantize(
                D("0.000001"), rounding=ROUND_CEILING if j in [2, 3] else ROUND_HALF_EVEN
            )
            assert expected == D(s), (L, expected, s)
        assert all(abs(t - u) <= sharp for t, u in zip(truth, means)) and sharp <= projective
        signs[L] = (float(means[0] + sharp), float(means[1] - sharp))
    assert signs[1][1] < 0 < signs[1][0] and signs[2][0] < 0 < signs[2][1]
    return {
        "table_cells": 20,
        "analytic_log_rates": list(map(float, truth)),
        "L2_minimum_upper_and_maximum_lower": list(signs[2]),
    }


def curves():
    """Recover the four mass curves from the lag rule and the timing from the switch."""
    here = Path(__file__).resolve().parent
    data = (here / "trajectories.dat").read_text().splitlines()[1:]
    assert len(data) == 19
    p = (1 + F(19, 20) ** 6) / 2
    levels = {2: (F(19, 40), F(51, 40)), 6: (F(1, 2) + (1 - p) ** 2, F(1, 2) + p**2)}
    schedules = [
        ("000000101010101", 2),
        ("000101001001001", 2),
        ("000011100011110011", 6),
        ("000011100110001111", 6),
    ]
    for col, (word, lag) in enumerate(schedules, 1):
        ratio = F(1)
        n = len(word)
        for k, row in enumerate(data):
            cells = row.split()
            assert int(cells[0]) == k
            if k > n:
                assert cells[col] == "nan"
                continue
            if k:
                ratio *= levels[lag][word[k - 1] == word[(k - 1 + lag) % n]]
            assert abs(F(cells[col]) / ratio - 1) < F(1, 10**16)
        assert (ratio > 1) == (col in (1, 3))
    series = (here / "matched_schedules.dat").read_text().splitlines()[1:]
    assert len(series) == 31
    schedules = ["01" * 19, "01" * 6 + "0011" * 7]
    for i, word in enumerate(schedules):
        mass = [F(1)]
        for t in range(6, 36):
            mass.append(mass[-1] * levels[6][word[t] == word[t - 6]])
        for j, row in enumerate(series):
            cells = row.split()
            assert int(cells[0]) == j + 6 and cells[1 + i] == word[j + 6]
            assert abs(F(cells[3 + i]) * mass[6] / mass[j] - 1) < F(1, 10**16)
    return dict(fixed_counts=70, shared_with_article=32, matched_schedules=62)


if __name__ == "__main__":
    print(json.dumps(dict(cycles=growth_table(), mass_ratios=curves()), indent=2))
