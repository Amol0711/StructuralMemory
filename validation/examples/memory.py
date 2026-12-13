"""Independent checks of growth memory and scheduling examples.

Use exact rational comparisons for pass/fail. Floating-point values are for display.
The finite checks illustrate the examples. The all-length arguments use the
determinant identity, marginalization and the cycle structure in the article.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import log, prod
import json


def check(test, msg):
    if not test:
        raise ValueError(msg)


def matrix(a, b, c, d, scale=1):
    return ((F(a, scale), F(b, scale)), (F(c, scale), F(d, scale)))


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def det(m):
    return m[0][0] * m[1][1] - m[0][1] * m[1][0]


def mass(m):
    return tuple(map(sum, zip(*m)))


def ratios(before, after):
    return tuple(y / x for x, y in zip(mass(before), mass(after)))


I = matrix(1, 0, 0, 1)
R = matrix(1, 1, 1, 1, 2)
M = {"0": matrix(1, 1, 1, 2, 3), "1": matrix(2, 1, 1, 3, 3)}


def fading():
    a = M["0"]
    # The full state order is (00,01,10,11). Marginalize the refreshed bit.
    b = tuple(tuple(a[i // 2][j // 2] * R[i % 2][j % 2] for j in range(4)) for i in range(4))
    projection = ((1, 1, 0, 0), (0, 0, 1, 1))
    check(multiply(projection, b) == multiply(a, projection), "marginal identity")
    check(
        all(min(row) > 0 and row[0] == row[1] and row[2] == row[3] for row in b)
        and det(a) == F(1, 9),
        "strict positivity and rank two",
    )
    check(mass(a) == (F(2, 3), F(1)), "nonconstant mass row")
    x, y = I, tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    samples = {}
    for length in range(33):
        xx, yy = multiply(a, x), multiply(b, y)
        r = ratios(x, xx)
        check(ratios(y, yy) == (r[0], r[0], r[1], r[1]), "lifted ratios")
        check(
            det(x) == F(1, 9) ** length and min(mass(x)) >= F(2, 3) ** length,
            "determinant and minimum column sum",
        )
        gap = r[1] - r[0]
        check(
            0 < gap == det(x) / (3 * prod(mass(x))) <= F(1, 3 * 4**length),
            "positive, decreasing upper bound on the spread",
        )
        if length in (0, 1, 2, 5, 10):
            samples[length] = str(gap)
        x, y = xx, yy
    return dict(
        rank_M0=2,
        rank_M0_tensor_R=2,
        lifted_dimension=4,
        lengths_checked=[0, 32],
        spread_samples=samples,
        upper_bound="1/(3*4^L)",
    )


def no_aa():
    modes = {"a": matrix(1, 0, 0, 2), "b": R}
    check(
        det(modes["a"]) == 2 and mass(modes["a"]) == (1, 2),
        "invertible mode and failure at length zero",
    )
    edges = {}
    for i, j in product(modes, repeat=2):
        r = ratios(modes[i], multiply(modes[j], modes[i]))
        if i + j == "aa":
            check(r == (1, 2), "excluded pair fails")
        else:
            check(r[0] == r[1], "admissible pair fails")
            edges[i + j] = r[0]
    check(edges == {"ab": 1, "ba": F(3, 2), "bb": 1}, "allowed transitions")
    check(set(cycle_paths(edges)) == {("ab", "ba"), ("bb",)}, "no-aa cycles")
    return dict(
        unrestricted_a_pure_multipliers=[1, 2],
        least_window_without_aa=1,
        edges={k: str(v) for k, v in edges.items()},
        b_loop_product=str(edges["bb"]),
        alternating_product=str(edges["ab"] * edges["ba"]),
    )


def cycle_paths(edges):
    vertices = sorted({e[:-1] for e in edges})
    for n in range(1, len(vertices) + 1):
        for walk in permutations(vertices, n):
            if walk[0] != min(walk):  # one representative per rotation
                continue
            steps = list(zip(walk, walk[1:] + walk[:1]))
            path = tuple(u + v[-1] for u, v in steps)
            if all(u[1:] == v[:-1] for u, v in steps) and set(path) <= set(edges):
                yield path


def approximation():
    # Forbid 11 and 000. All surviving pairs have infinite continuations.
    edges = [
        "".join(t)
        for t in product("01", repeat=3)
        if "11" not in "".join(t) and "".join(t) != "000"
    ]
    proxy, errors = {}, {}
    for e in edges:
        before = multiply(M[e[1]], M[e[0]])
        after = multiply(M[e[2]], before)
        g = proxy[e] = sum(mass(after)) / sum(mass(before))  # uniform reference
        errors[e] = max(max(r / g, g / r) for r in ratios(before, after))
    check(
        proxy == {"001": F(47, 39), "010": F(47, 54), "100": F(47, 54), "101": F(65, 54)},
        "proxy multipliers",
    )
    q = max(errors.values())
    check(
        q == F(329, 324) and {e for e in edges if errors[e] == q} == {"010", "100"},
        "worst pure-start ratio",
    )
    # Positive commuting matrices, with M1 = M0 + I/3. Enclose their Perron roots.
    check(multiply(M["0"], M["1"]) == multiply(M["1"], M["0"]), "commutation")
    low, high = F(2236067977499, 10**12), F(2236067977500, 10**12)
    check(low**2 < 5 < high**2, "sqrt(5) bracket")
    roots = {}
    for k, a in M.items():
        trace = a[0][0] + a[1][1]
        check(
            trace == F(3 + 2 * int(k), 3) and trace**2 - 4 * det(a) == F(5, 9),
            "characteristic polynomial",
        )
        roots[k] = tuple((trace + s / 3) / 2 for s in (low, high))
    check(roots["0"][1] < roots["1"][0], "Perron root order")
    cycles = {"001": ("001", "010", "100"), "01": ("010", "101")}
    check(set(cycle_paths(edges)) == set(cycles.values()), "all simple cycles")
    # M1-M0 = I/3, so the two positive modes share a left Perron vector.
    check(
        all(M["1"][i][j] - M["0"][i][j] == I[i][j] / 3 for i, j in product(range(2), repeat=2)),
        "common eigenvector",
    )
    frequencies = {w: F(w.count("1"), len(w)) for w in cycles}
    check(frequencies == {"001": F(1, 3), "01": F(1, 2)}, "mode frequencies")
    values = {}
    for word, path in cycles.items():
        n = len(path)
        check("".join(e[0] for e in path) == word, "cyclic input word")
        g = prod(proxy[e] for e in path)
        a, b = (prod(roots[t][i] for t in word) for i in (0, 1))
        check(g / q**n < a < b < g * q**n, "cycle log error below epsilon")
        # For x>1, log x >= 2(x-1)/(x+1), by differentiation.
        x = 1 / (g * q**n) if word == "001" else g / q**n
        threshold = F(150, 10000) if word == "001" else F(79, 10000)
        check(2 * (x - 1) / (n * (x + 1)) > threshold, "certified sign margin")
        values[word] = dict(
            proxy_period_product=str(g),
            proxy_log_mean=round(log(g) / n, 10),
            true_log_rate=round(log((a + b) / 2) / n, 10),
        )
    # 001 and 01 attain the extreme possible fractions of ones (1/3, 1/2).
    # Both proxy cycles are truly optimal here. The generic loss bound is conservative.
    return dict(
        exp_epsilon=str(q),
        epsilon=round(log(q), 10),
        twice_epsilon=round(2 * log(q), 10),
        cycles=values,
        actual_log_losses=[0, 0],
        proxy_edges={k: str(v) for k, v in proxy.items()},
    )


def cascade_words():
    """Count phases separately and include both triples that wrap around."""
    pairs = list(product((0, 1), repeat=2))
    groups = {r: [] for r in range(1, 6)}
    for w in product((0, 1), repeat=15):
        counts = Counter(zip(w, w[1:] + w[:1]))
        if [counts[t] for t in pairs] != [5, 5, 5, 0]:
            continue
        check(all(w[i - 1] * w[i] == 0 for i in range(15)), "cyclic no-11 rule")
        triples = Counter(zip(w, w[1:] + w[:1], w[2:] + w[:2]))
        r = triples[0, 0, 1]
        check(
            r in groups
            and [triples[t] for t in product((0, 1), repeat=3)] == [5 - r, r, 5, 0, r, 5 - r, 0, 0],
            "triple allocation",
        )
        least = next(i for i in range(1, 16) if w[i:] + w[:i] == w)
        check(least == (3 if r == 5 else 15), "least period")
        groups[r].append(w)
    check(list(map(len, groups.values())) == [15, 120, 180, 60, 3], "word counts")
    return groups


def cascade_timing():
    """Check the factorization and period gains using exact integer mass rows.

    Sum out B, which has no effect on the visible update or on reproduction.
    The numerator of each (A,C) update has denominator D. For a word w, the
    row after w followed by its first two symbols is the two-step row times
    Gamma(w). The common scale for the period gain is therefore D**15.
    """
    groups = cascade_words()
    states = tuple(product((0, 1), repeat=2))
    D = 40**3
    unit = D**15
    # Numerators over 40 in the order A_i, C_{s,A}, f_s(C).
    baseline = (4, 36, 4, 36, 4, 36, 60, 10, 10, 60)

    def evaluate(offsets):
        p = tuple(x + y for x, y in zip(baseline, offsets))

        # Store the matrix by source state, then destination state.
        def column(u, A, C):
            a, c, f = p[u], p[2 + 2 * u + A], p[6 + 2 * u + C]
            return (f * (40 - a) * (40 - c), f * (40 - a) * c, f * a * (40 - c), f * a * c)

        modes = [tuple(column(u, *x) for x in states) for u in (0, 1)]
        rows = {(): (1, 1, 1, 1)}

        def row(w):
            if w not in rows:
                a, b, c, d = row(w[1:])
                rows[w] = tuple(a * i + b * j + c * k + d * l for i, j, k, l in modes[w[0]])
            return rows[w]

        g = {}
        for t in product((0, 1), repeat=3):
            pre = row(t[:2])
            x = g[t] = row(t)[0] // pre[0]
            check(row(t) == tuple(x * y for y in pre), "pure-start multiplier")
        dets = []
        for s in (0, 1):
            value = g[0, s, 0] * g[1, s, 1] - g[0, s, 1] * g[1, s, 0]
            check(
                value
                == 40**2
                * (p[1] - p[0])
                * (p[3 + 2 * s] - p[2 + 2 * s])
                * (p[6] * p[9] - p[7] * p[8]),
                "determinant identity",
            )
            dets.append(value)
        gains = []
        for r, words in groups.items():
            gain = (
                g[0, 1, 0] ** 5
                * (g[0, 0, 0] * g[1, 0, 1]) ** (5 - r)
                * (g[0, 0, 1] * g[1, 0, 0]) ** r
            )
            for w in words:
                check(
                    row(w + w[:2]) == tuple(gain * x for x in row(w[:2])),
                    "direct period gain versus triple allocation",
                )
            gains.append(gain)
        check(gains[0] > gains[1] > gains[2] > gains[3] > gains[4], "strict order")
        check(gains[0] > unit > gains[2], "uniform sign classes")
        rows.clear()
        return gains, dets

    base, det0 = evaluate((0,) * 10)
    raised, _ = evaluate((0,) * 6 + (1,) * 4)
    check(det0 == [7 * D**2 // 5] * 2, "baseline determinants")
    check(base[1] < unit < raised[1], "common shift crossing")
    # These inequalities apply to the whole box by the analytic edge bounds.
    # Corner sampling alone would not prove the period bounds on its interior.
    check(F(191, 160) ** 13 * F(63, 160) ** 2 > F(1029, 1000) ** 15, "growth lower bound")
    check(F(217, 160) ** 9 * F(89, 160) ** 6 < F(9496, 10000) ** 15, "decay upper bound")
    floor = F(3, 4) ** 2 * (F(59, 40) ** 2 - F(11, 40) ** 2)
    corners = [evaluate(e) for e in product((-1, 1), repeat=10)]
    minima = [min(F(det[s], D**2) for _, det in corners) for s in (0, 1)]
    check(
        minima == [floor, floor] and any(det == [floor * D**2] * 2 for _, det in corners),
        "simultaneous determinant minima",
    )
    return dict(
        words_by_r=list(map(len, groups.values())),
        least_period_3=3,
        no_11_words=378,
        uniform_growth=15,
        uniform_decay=243,
        common_crossing=120,
        baseline_determinants=["7/5"] * 2,
        minimum_determinants=list(map(str, minima)),
        corners=len(corners),
        word_start_pairs_at_corners=len(corners) * 378 * len(states),
        r2_factors_for_shifts_0_and_1_over_40=[
            round((x[1] / unit) ** (1 / 15), 9) for x in (base, raised)
        ],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                fading=fading(),
                no_aa=no_aa(),
                approximation=approximation(),
                cascade_timing=cascade_timing(),
                status="passed",
            ),
            indent=2,
        )
    )
