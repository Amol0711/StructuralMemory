"""Exact checks of the baseline cascade under stationary common inputs.

The calculation uses rational arithmetic throughout.
The limit arguments use the pointwise ergodic and Perron-Frobenius theorems.
This code checks their inputs, the exact rate comparisons and finite identities.
"""

from fractions import Fraction as F
from itertools import product
from math import prod
import json


BITS = (0, 1)
STATES = tuple(product(BITS, repeat=3))  # (A, C, B)
HISTORIES = ((0, 0), (0, 1), (1, 0))
Q = ((F(1, 2), F(1, 2)), (F(1), F(0)))  # current input in rows
PI = (F(2, 3), F(1, 3))
H, LOW = F(51, 40), F(19, 40)
WORDS = ("000101001001001", "000000101010101")


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def matvec(matrix, vec):
    return tuple(sum(a * b for a, b in zip(row, vec)) for row in matrix)


def left(vec, matrix):
    return matvec(tuple(zip(*matrix)), vec)


def mode(u):
    """Unreduced 8-by-8 population matrix, with parental states in columns."""
    columns = []
    for a, c, b in STATES:
        weight = F(3, 2) if c == u else F(1, 4)
        spin = F(2 * b - 1, 4) + F(2 * a - 1, 8) + F(2 * c - 1, 8)
        col = [
            weight
            * F(9 if x == u else 1, 10)
            * F(9 if y == a else 1, 10)
            * (1 + (2 * z - 1) * spin)
            / 2
            for x, y, z in STATES
        ]
        check(min(col) > 0 and sum(col) == weight, "invalid population column")
        columns.append(col)
    return tuple(zip(*columns))


def factor(is_match):
    return H if is_match else LOW


def enclose(f, rounded):
    """Certify the stated six decimals and a narrower open bracket.

    f is strictly increasing on the relevant bracket. Every sign is exact.
    """
    mid, half = F(rounded), F(1, 2_000_000)
    check(f(mid - half) < 0 < f(mid + half), "incorrect rounded factor")
    scale = 10**13
    lo, hi = int((mid - half) * scale), int((mid + half) * scale)
    while hi - lo > 1:
        n = (lo + hi) // 2
        if f(F(n, scale)) < 0:
            lo = n
        else:
            hi = n
    check(f(F(lo, scale)) < 0 < f(F(hi, scale)), "open root bounds")
    endpoints = [f"{n//scale}.{n%scale:013d}" for n in (lo, hi)]
    return {"factor": rounded, "strict_bounds": endpoints}


def geometric(match, rounded):
    """For stationary ergodic inputs the limit of W_T^(1/T) is almost sure."""
    a, n = match.numerator, match.denominator
    p = H**a * LOW ** (n - a)
    return dict(
        lag_two_agreement=str(match),
        power=n,
        factor_to_power=str(p),
        **enclose(lambda x: x**n - p, rounded),
    )


def as_text(law):
    return {"".join(map(str, w)): str(p) for w, p in law.items()}


def law_and_matrix():
    check(all(min(row) >= 0 and sum(row) == 1 for row in Q), "transition law")
    check(sum(PI) == 1 and min(PI) > 0 and left(PI, Q) == PI, "stationarity")
    check(all(min(left(row, Q)) > 0 for row in Q), "Q squared must be positive")
    pairs = {(i, j): PI[i] * Q[i][j] for i, j in product(BITS, repeat=2)}
    check(
        pairs[(1, 1)] == 0 and all(pairs[w] == F(1, 3) for w in HISTORIES),
        "stationary pair probabilities",
    )
    triples = {(i, j, k): pairs[i, j] * Q[j][k] for i, j, k in product(BITS, repeat=3)}
    for (i, j), p in pairs.items():
        check(
            sum(triples[i, j, k] for k in BITS) == p == sum(triples[k, i, j] for k in BITS),
            "triple marginals",
        )
    match = sum(p for (i, j, k), p in triples.items() if i == k)
    check(match == F(2, 3) and H**2 * LOW < 1, "typical-path sign")
    mean_step = sum(p * factor(i == k) for (i, j, k), p in triples.items())
    check(mean_step == F(121, 120), "stationary arithmetic mean of one multiplier")
    # Row x, column y contains the probability of x -> y times the new gain.
    K = tuple(
        tuple(Q[j][k] * factor(i == k) if j == b else F(0) for b, k in HISTORIES)
        for i, j in HISTORIES
    )
    check(K == ((H / 2, LOW / 2, 0), (0, 0, H), (LOW / 2, H / 2, 0)), "history matrix")
    check(all(min(left(left(row, K), K)) > 0 for row in K), "K cubed must be positive")
    law = dict(
        input_stationary_distribution=list(map(str, PI)),
        transition_rows=[list(map(str, r)) for r in Q],
        pair_probabilities=as_text(pairs),
        triple_probabilities=as_text(triples),
        typical_path=geometric(match, "0.917427"),
        stationary_mean_single_multiplier=str(mean_step),
    )
    return pairs, K, law


def perron(K):
    """Identify det(zI-K) by four values of a polynomial of degree at most three."""

    def determinant(z):
        (a, b, c), (d, e, f), (g, h, i) = [
            [z * int(r == s) - x for s, x in enumerate(row)] for r, row in enumerate(K)
        ]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    def scaled(z):
        return ((3200 * z - 2040) * z - 2601) * z + 1428

    for z in range(4):
        check(3200 * determinant(z) == scaled(z), "characteristic polynomial")
    check(determinant(1) == F(-13, 3200) and determinant(H) > 0, "crossing above one")
    # The derivative at 1 is positive, and the second derivative increases
    # from a positive value. This isolates the unique real root above 1.
    check(3 * 3200 - 2 * 2040 - 2601 == 2919 and 6 * 3200 - 2 * 2040 > 0, "monotonicity")
    # K^3 > 0, so the spectral radius is a positive eigenvalue. It is at
    # least the root above 1 and thus must coincide with that unique root.
    bounds = enclose(scaled, "1.004403")
    check(
        1 < F(bounds["strict_bounds"][0]) < F(bounds["strict_bounds"][1]) < F(121, 120),
        "growth of expected mass differs from the mean step",
    )
    return dict(
        history_order=["00", "01", "10"],
        K=[list(map(str, r)) for r in K],
        scaled_characteristic_polynomial="3200 det(zI-K) = 3200 z^3 - 2040 z^2 - 2601 z + 1428",
        det_I_minus_K=str(determinant(1)),
        **bounds,
    )


def independent_inputs():
    rows = {}
    for p, target, rounded in ((F(1, 2), F(1, 2), "0.778219"), (F(1, 3), F(5, 9), "0.822101")):
        law = (1 - p, p)
        match = sum(law[i] * law[j] * law[k] for i, j, k in product(BITS, repeat=3) if i == k)
        check(match == p * p + (1 - p) ** 2 == target, "independent-input agreement")
        rows[str(p)] = geometric(match, rounded)
    return rows


def periodic(pairs):
    rows = {}
    for w, m, rounded in zip(WORDS, (7, 13), ("0.753023", "1.117724")):
        T = len(w)
        check(T == 15 and w not in (w + w)[1:-1], "least period")
        counts = {(i, j): sum((w + w)[t : t + 2] == f"{i}{j}" for t in range(T)) for i, j in pairs}
        check(all(F(counts[k], T) == pairs[k] for k in pairs), "pair frequencies")
        check(sum(w[t] == w[t - 2] for t in range(T)) == m, "cyclic agreement count")
        gain = prod(factor(w[t] == w[t - 2]) for t in range(T))
        check(gain == H**m * LOW ** (T - m) and (gain < 1 if m == 7 else gain > 1), "period gain")
        rows[w] = dict(matches=m, period_gain=str(gain), **geometric(F(m, T), rounded))
    return rows


def full_checks(pairs, K, periodic_rows, last=32):
    """Compare K with direct propagation on the full state and last input.

    The eight pure starts span all fixed initial compositions by linearity.
    Their two-step masses depend on the starting state, so a bare stationary
    pair row is generally incorrect for finite times.
    """
    M = tuple(mode(u) for u in BITS)
    prefix_means = set()
    for idx, (a, c, _) in enumerate(STATES):
        pure = tuple(F(j == idx) for j in range(8))
        for i, j, k in product(BITS, repeat=3):
            v = matvec(M[j], matvec(M[i], pure))
            check(sum(matvec(M[k], v)) == sum(v) * factor(i == k), "reset on triple")
        for w in WORDS:
            v = pure
            for t, u in enumerate(w + w[:2], 1):
                v = matvec(M[int(u)], v)
                if t == 2:
                    prefix = sum(v)
            check(sum(v) / prefix == F(periodic_rows[w]["period_gain"]), "period on all states")

        # On a pure state the second weight averages only over C_1, a noisy
        # copy of A_0. Compute b independently of full matrix propagation.
        b = tuple(
            pairs[i, j] * (F(3, 2) if c == i else F(1, 4)) * (F(11, 8) if a == j else F(3, 8))
            for i, j in HISTORIES
        )
        check(min(b) > 0, "positive weighted prefix")
        prefix_means.add(sum(b))
        # z[i] = E[z_t 1{U_(t-1)=i}]. No reset assumption in this recursion.
        z = [tuple(PI[i] * x for x in matvec(M[i], pure)) for i in BITS]
        for T in range(2, last + 1):
            joint = {
                (i, j): tuple(Q[i][j] * x for x in matvec(M[j], z[i]))
                for i, j in product(BITS, repeat=2)
            }
            check(sum(joint[1, 1]) == 0, "forbidden transition")
            check(
                tuple(sum(joint[w]) for w in HISTORIES) == b,
                f"history masses at T={T}, pure start {idx}",
            )
            z = [tuple(x + y for x, y in zip(joint[0, j], joint[1, j])) for j in BITS]
            check(sum(map(sum, z)) == sum(b), "expected total mass")
            b = left(b, K)
    check(len(prefix_means) > 1, "nonconstant expected prefix mass")
    return dict(
        pure_starts=len(STATES),
        triple_checks=8 * len(STATES),
        periodic_checks=len(WORDS) * len(STATES),
        direct_expected_mass_steps_inclusive=[2, last],
        expected_mass_comparisons=(last - 1) * len(STATES),
        history_mass_comparisons=3 * (last - 1) * len(STATES),
        distinct_expected_prefix_masses=sorted(map(str, prefix_means)),
    )


def run():
    pairs, K, markov = law_and_matrix()
    markov["growth_of_expected_mass"] = perron(K)
    rows = periodic(pairs)
    return dict(
        status="passed",
        match_multiplier=str(H),
        mismatch_multiplier=str(LOW),
        stationary_markov=markov,
        iid_typical_by_probability_of_one=independent_inputs(),
        periodic=rows,
        full_eight_state_checks=full_checks(pairs, K, rows),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
