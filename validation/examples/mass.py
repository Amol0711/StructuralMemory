"""Compute exact mass ratios directly from the two full population models.

The pair and six-symbol classes are enumerated independently of the full
operators. Each numerical entry in the plotted trajectories is checked.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from math import gcd
from pathlib import Path
import numpy as np
import cyclic_counts

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PAIR = ("000101001001001", "000000101010101")
SIX = ("000011100011110011", "000011100110001111")


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def canonical(v, scale):
    """Extract a common divisor, retaining every entry of the mass row."""
    d = gcd(*v.flat)
    check(d > 0 and v.min() > 0, "positive mass")
    return v // d, scale * d


def cascade():
    # Each matrix has next configurations in rows and parents in columns.
    data = json.loads((BASE / "control/input.json").read_text())
    states = list(product((0, 1), repeat=3))
    check(data["state_order_full"] == ["".join(map(str, v)) for v in states], "bit order")
    scale = 4 * 10 * 10 * 16
    modes = []
    for u, raw in enumerate(data["full_matrices"]):
        A = np.zeros((8, 8), dtype=object)
        for j, (a, c, b) in enumerate(states):
            # Integer numerators of selection, refresh, copy and hidden update.
            theta = 8 + 2 * (2 * b - 1) + (2 * a - 1) + (2 * c - 1)
            for i, (x, y, z) in enumerate(states):
                A[i, j] = (
                    (6 if u == c else 1)
                    * (9 if x == u else 1)
                    * (9 if y == a else 1)
                    * (theta if z else 16 - theta)
                )
                check(F(A[i, j], scale) == F(raw[i][j]), "matrix entry")
        modes.append(A)
    check(len(modes) == 2, "two matrices")

    @lru_cache(maxsize=512)
    def row(word):
        if not word:
            return np.ones(8, dtype=object), F(1)
        v, factor = row(word[1:])
        return canonical(v @ modes[int(word[0])], factor / scale)

    return row


def chains():
    # Encode a chain by a six-bit integer, most recent bit first. Its
    # terminal bit is discarded after selection. K[y,x] / 40^6 is the
    # probability of the full successor y given the upstream bits x.
    # Each column stands for the two states 2*x and 2*x+1.
    kernels, fitness = [], []
    for u in (0, 1):
        K = np.array(
            [[39 ** (6 - (y ^ (32 * u + x)).bit_count()) for x in range(32)] for y in range(64)],
            dtype=object,
        )
        check(np.all(K.sum(axis=0) == 40**6), "chain normalization")
        kernels.append(K)
        fitness.append(
            np.array(
                [[3 if i % 2 == j % 2 == u else 1 for j in range(64)] for i in range(64)],
                dtype=object,
            )
        )
    scale = 2 * 40**12

    @lru_cache(maxsize=128)
    def row(word):
        if not word:
            return np.ones((64, 64), dtype=object), F(1)
        v, factor = row(word[1:])
        u = int(word[0])
        K = kernels[u]
        # This is the 4096-state matrix action in two chain coordinates.
        # Restore the two terminal bits before applying the current weight.
        core = (K.T @ v) @ K
        z = core.repeat(2, axis=0).repeat(2, axis=1) * fitness[u]
        return canonical(z, factor / scale)

    return row


def ratio(row, prefix, path, size):
    initial, d = row(prefix)
    final, c = row(path)
    check(
        initial.size == final.size == size and np.array_equal(initial, final),
        f"mass rows not proportional for {prefix} and {path}",
    )
    return c / d


def members(lag):
    # Generate directly by the run decompositions in the proofs, independently
    # of the binary-mask enumeration and transition counts in the cyclic enumeration.
    words = set()
    if lag == 2:
        for gaps in product(range(1, 7), repeat=5):
            if sum(gaps) == 10:
                words.add("".join("1" + "0" * j for j in gaps))
    else:
        for i, j in product((3, 4), repeat=2):
            words.add("0011" + "0" * i + "1" * j + "0" * (7 - i) + "1" * (7 - j))
    return sorted({w[j:] + w[:j] for w in words for j in range(len(w))})


def reference(section):
    expected = {}
    for r in section["classes"]:
        words = r["representatives"] if "representatives" in r else [r["representative"]]
        for w in words:
            for j in range(r["period"]):
                v = w[j:] + w[:j]
                check(v not in expected, "duplicate phase in classification")
                expected[v] = F(r["baseline_gain_exact"])
    return expected


def study(lag, n, words, create, count, totals):
    row = create()
    length = len(words[0])
    section = cyclic_counts.cascade() if lag == 2 else cyclic_counts.chains()
    direct = members(lag)
    predicted = reference(section)
    check(len(direct) == count and direct == sorted(predicted), "complete class coverage")
    factors = {}
    for w in direct:
        # A full period after the initial history. The word is read forward.
        p = w[:lag]
        factors[w] = ratio(row, p, w + p, n)
        check(factors[w] == predicted[w], "full product vs cyclic counts")
    check(sorted(Counter(factors.values()).values()) == sorted(totals), "gain multiplicities")

    check(words[0][:lag] == words[1][:lag], "common prefix")
    if lag == 2:
        hi, lo = F(51, 40), F(19, 40)
    else:
        s = (1 + F(19, 20) ** 6) / 2
        hi, lo = F(1, 2) + s * s, F(1, 2) + (1 - s) ** 2
    paths = {}
    for w in words:
        prefix = w[:lag]
        z = F(1)
        trajectory = []
        for k in range(length + 1):
            if k:
                z *= hi if w[(lag + k - 1) % length] == w[k - 1] else lo
            value = ratio(row, prefix, (w + w)[: lag + k], n)
            check(value == z, "path vs consecutive multipliers")
            trajectory.append(value)
        check(z == factors[w], "terminal ratio")
        paths[w] = trajectory
    row.cache_clear()
    return (
        dict(
            states=n,
            window=lag,
            block_length=length,
            distinct_words=len(direct),
            all_word_pure_start_checks=n * len(direct),
            trajectory_pure_start_checks=2 * (length + 1) * n,
            exact_endpoints={w: str(factors[w]) for w in words},
        ),
        paths,
    )


def decimal(x):
    with localcontext() as ctx:
        ctx.prec = 17
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def run():
    a, c = study(2, 8, PAIR, cascade, 378, [15, 120, 180, 60, 3])
    b, d = study(6, 4096, SIX, chains, 72, [18, 36, 18])
    columns = (c[PAIR[1]], c[PAIR[0]], d[SIX[0]], d[SIX[1]])
    plot = ["k cascade_up cascade_down chains_up chains_down"]
    for k in range(19):
        plot.append(
            " ".join([str(k)] + [decimal(col[k]) if k < len(col) else "nan" for col in columns])
        )
    data = (HERE / "trajectories.dat").read_text(encoding="utf-8").splitlines()
    check(data == plot, "normalized mass curves")
    return dict(status="passed", cascade=a, chains=b, plotted_ratios=70)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
