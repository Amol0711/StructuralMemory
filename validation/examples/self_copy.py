"""Exact window certificate for the self-copy cascade in Section 8.

The two fixed periodic words are
tested with the finite-path estimate in the proof of Proposition 23.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import lcm, prod

STATES = tuple(product((0, 1), repeat=3))  # lexicographic (A, C, B)
COPY = F(1, 1000)
WORDS = {"growth": "000000101010101", "decay": "000101001001001"}


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def mode(u, d):
    """Construct M_u = P_u diag(m_u), with source states in the columns."""
    cols = []
    for x in STATES:
        a, c, b = x
        # First two bits follow u and A with independent 1/10 error.
        # For B convert the conditional mean spin to Pr(B'=1).
        spin = (2 * b - 1) * F(1, 4) + (2 * a - 1) * F(1, 8) + (2 * c - 1) * F(1, 8)
        base = (F(1 + 8 * u, 10), F(1 + 8 * a, 10), (1 + spin) / 2)
        probs = [d * old + (1 - d) * new for old, new in zip(x, base)]
        weight = F(3, 2) if c == u else F(1, 4)
        col = [weight * prod(p if yj else 1 - p for p, yj in zip(probs, y)) for y in STATES]
        check(min(col) > 0 and sum(col) == weight, "mode positivity or weight")
        cols.append(col)
    return list(zip(*cols))


def scaled_modes(d):
    """Clear denominators once. Both integer matrices equal scale * M_u."""
    modes = {str(u): mode(u, d) for u in (0, 1)}
    scale = lcm(*(x.denominator for M in modes.values() for row in M for x in row))
    return scale, {u: [[int(x * scale) for x in row] for row in M] for u, M in modes.items()}


def det(M):
    """Fraction-free elimination of a square integer matrix."""
    a = [row[:] for row in M]
    n, sign, prev = len(a), 1, 1
    for k in range(n - 1):
        t = next((j for j in range(k, n) if a[j][k]), None)
        if t is None:
            return 0
        if t != k:
            a[k], a[t] = a[t], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j], rem = divmod(num, prev)
                check(rem == 0, "fraction-free elimination failed")
        prev = a[k][k]
    return sign * a[-1][-1]


def edge_table(scale, modes, L):
    # Prepend a mode to a suffix. The stored row for w equals
    # scale**len(w) times the column sums of A_w.
    rows = {"": (1,) * len(STATES)}
    for length in range(1, L + 2):
        for w in map("".join, product("01", repeat=length)):
            rows[w] = tuple(
                sum(t * x for t, x in zip(rows[w[1:]], col)) for col in zip(*modes[w[0]])
            )
    table = {}
    for edge in map("".join, product("01", repeat=L + 1)):
        before, after = rows[edge[:-1]], rows[edge]
        # The factor 1/8 cancels for the uniform reference composition.
        g = F(sum(after), scale * sum(before))
        ratios = [F(y, scale * x) for x, y in zip(before, after)]
        check(min(ratios) <= g <= max(ratios), "reference outside pure-start range")
        E = max(g / min(ratios), max(ratios) / g)
        table[edge] = (g, E)
    return table


def proxy_gain(word, L, table):
    return prod(table[(word + word)[j : j + L + 1]][0] for j in range(len(word)))


def forward_ratio(modes, scale, word, start, prefix):
    """Forward propagation from a pure start, independent of the edge rows."""
    x = [int(i == start) for i in range(len(STATES))]
    first = 1
    for t, u in enumerate(word, 1):
        x = [sum(a * b for a, b in zip(row, x)) for row in modes[u]]
        if t == prefix:
            first = sum(x)
    return F(sum(x), first * scale ** (len(word) - prefix))


def exp_bounds(x):
    """Rational enclosure for exp(x) by Taylor terms and a geometric tail."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1 / hi, 1 / lo
    check(x <= 5, "exponent outside the range used here")
    term = total = F(1)
    for j in range(1, 41):
        term *= x / j
        total += term
    # After the first omitted term, each successive ratio is at most x/42.
    return total, total + term * x / 41 / (1 - x / 42)


def check_log_interval(lo, hi, T, left, right):
    """Verify left < log(lo)/T <= log(hi)/T < right without evaluating logs."""
    check(
        exp_bounds(T * F(left))[1] < lo <= hi < exp_bounds(T * F(right))[0],
        "log-rate enclosure failed",
    )
    return [left, right]


def run():
    # At zero copy probability the multiplier depends only on the lag-two match.
    nominal = edge_table(*scaled_modes(F(0)), 2)
    for e, (g, E) in nominal.items():
        check(
            g == F(51 if e[0] == e[2] else 19, 40) and E == 1,
            "baseline lag-two multiplier mismatch",
        )
    scale, modes = scaled_modes(COPY)
    det_M = {u: F(det(M), scale**8) for u, M in modes.items()}
    # Four columns have each weight, so det(M) = (3/8)^4 det(P).
    det_P = {u: x / F(3, 8) ** 4 for u, x in det_M.items()}
    for u in modes:
        check(det_M[u] == F(3009, 32_000_000_000) ** 4 > 0, "mode determinant")
        check(det_P[u] == F(1003, 4_000_000_000) ** 4 > 0, "kernel determinant")
    one, two = (edge_table(scale, modes, L) for L in (1, 2))
    E = max(error for g, error in two.values())
    check(E == F(46697844560665, 46564886197666), "window-two error")
    l1_gains = {proxy_gain(w, 1, one) for w in WORDS.values()}
    check(len(l1_gains) == 1, "the two window-one proxy products must agree")
    data = {
        "copy_probability": str(COPY),
        "reference": "uniform over all eight states (A,C,B)",
        "det_M_each_mode": str(det_M["0"]),
        "det_P_each_mode": str(det_P["0"]),
        "common_L1_proxy_product": str(next(iter(l1_gains))),
        "L2_edges": {
            e: {"proxy": str(g), "exp_max_abs_log_error": str(r)} for e, (g, r) in two.items()
        },
        "L2_pure_start_tests": len(two) * len(STATES),
        "exp_epsilon_2": str(E),
        "epsilon_2_enclosure": check_log_interval(E, E, 1, "0.00285126656", "0.00285126657"),
        "fixed_words": {},
    }
    for name, w in WORDS.items():
        T = len(w)
        phases = [w[k:] + w[:k] for k in range(T)]
        check(len(set(phases)) == T == 15, "least period")
        check(
            Counter((w + w)[k : k + 2] for k in range(T)) == {"00": 5, "01": 5, "10": 5},
            "wrong pair counts",
        )
        G = proxy_gain(w, 2, two)
        lower, upper = G / E**T, G * E**T
        # Each 15-step window after two initial steps sees all cyclic triples,
        # counted with multiplicity. Check all phases and all entering states.
        for z in phases:
            check(proxy_gain(z, 2, two) == G, "rotation changed proxy product")
            for k in range(len(STATES)):
                ratio = forward_ratio(modes, scale, z + z[:2], k, 2)
                check(lower <= ratio <= upper, "period gain after the prefix")
        # Check both periods directly from time zero.
        raw = [forward_ratio(modes, scale, w + w, k, 0) for k in range(len(STATES))]
        if name == "growth":
            check(lower > 5 and min(raw) > F(427, 100), "growth bounds")
            interval = check_log_interval(lower, upper, T, "0.1079", "0.1137")
            certificate = "G/E^15 > 5"
        else:
            check(upper < F(3, 200) and max(raw) < F(71, 100_000), "decay bounds")
            interval = check_log_interval(lower, upper, T, "-0.2861", "-0.2803")
            certificate = "G*E^15 < 3/200"
        data["fixed_words"][name] = {
            "word": w,
            "G": str(G),
            "post_prefix_period_bound": certificate,
            "per_update_log_rate_enclosure": interval,
            "phases_times_pure_starts": T * len(STATES),
            "two_period_check_from_time_zero": "passed",
        }
    return dict(status="passed", **data)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
