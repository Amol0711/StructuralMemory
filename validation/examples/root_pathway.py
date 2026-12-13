"""Check selected root paths in Sections 2 and 4 using only rational arithmetic.

The four retained bits are closed under their parents and include all weight
arguments in the PLT model. Thus summing out JKD, MGP, SCR and WOX5 is exact.
Use the full eight-bit rules separately for the deterministic fixed profiles.
This numerical check supplements the proof for unrestricted lengths and errors.
"""

from fractions import Fraction as F
from itertools import product
from math import prod
import json


def check(test, msg):
    if not test:
        raise ValueError(msg)


def rules(x, u):
    iaa, arf, plt, shr, jkd, mgp, scr, wox = x
    d = shr & scr
    return (
        1 - u,
        1 - iaa,
        arf,
        shr,
        d,
        d & (1 - wox),
        d & (jkd | (1 - mgp)),
        d & arf & ((1 - mgp) | wox),
    )


X = list(product((0, 1), repeat=4))
b = ((7, 19), (23, 4))  # Weight numerators, common denominator 10.


def verify(nu):
    r, q = nu.numerator, nu.denominator
    rho = 1 - 2 * nu

    def column(x, u):
        target = rules(x + (0,) * 4, u)[:4]
        # Common denominator 10*q**4 per update cancels on normalization.
        col = [b[u][x[2]] * prod(q - r if a == c else r for a, c in zip(target, y)) for y in X]
        check(sum(col) == b[u][x[2]] * q**4, "column total")
        return col

    matrices = [[column(x, u) for x in X] for u in (0, 1)]

    def step(v, u):
        return [sum(c * z for c, z in zip(row, v)) for row in zip(*matrices[u])]

    def average(v, f):
        return F(sum(m * f(x) for m, x in zip(v, X)), sum(v))

    def multiplier(v, a):
        return average(v, lambda x: b[a][x[2]]) / 10

    def flip(x, k):
        return x[:k] + (1 - x[k],) + x[k + 1 :]

    def trial(w):
        vs = {}
        for x in X:
            v = [int(y == x) for y in X]
            for u in w:
                v = step(v, u)
            vs[x] = v
        for x, v in vs.items():
            if not x[3]:
                check(
                    average(vs[flip(x, 3)], lambda y: y[3]) - average(v, lambda y: y[3])
                    == rho ** len(w),
                    "SHR separation",
                )
            if len(w) >= 3:
                # Full normalized distribution of the three pathway coordinates.
                p = [
                    F(1, 2) + (bit - F(1, 2)) * rho**j
                    for j, bit in enumerate((1 - w[-1], w[-2], w[-3]), 1)
                ]
                for i, y in enumerate(X[::2]):
                    expect = prod(t if bit else 1 - t for bit, t in zip(y[:3], p))
                    check(
                        F(v[2 * i] + v[2 * i + 1], sum(v)) == expect, "selected joint pathway law"
                    )
            for a in (0, 1):
                delta = F(b[a][1] - b[a][0], 10)
                if len(w) == 2 and not x[0]:
                    check(
                        abs(multiplier(v, a) - multiplier(vs[flip(x, 0)], a))
                        == abs(delta) * rho**2,
                        "two-step IAA difference",
                    )
                if len(w) >= 3:
                    check(multiplier(v, a) == F(b[a][0], 10) + delta * p[2], "three-step PLT rule")

    words = [w for length in range(5) for w in product((0, 1), repeat=length)]
    for w in words:
        trial(w)
    return dict(
        nu=str(nu),
        words=len(words),
        lengths=[0, 4],
        pure_starts=len(X),
        shr_gaps=[str(rho**k) for k in range(5)],
        two_step_gaps=[str(abs(F(c - a, 10)) * rho**2) for a, c in b],
    )


def fixed():
    qc, cei = (0, 1, 1, 1, 1, 0, 1, 1), (0, 1, 1, 1, 1, 1, 1, 0)
    check(all(rules(x, 1) == x for x in (qc, cei)), "fixed profiles under high auxin")
    check(qc[2] == cei[2] and qc[7] != cei[7], "PLT and WOX5 profiles")
    weights = [1 + x[7] for x in (qc, cei)]
    check(weights == [2, 1], "different WOX5 readout")
    return dict(high_auxin_fixed_profiles={"QC": qc, "CEI": cei}, alternative_weights=weights)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(**fixed(), tests=[verify(n) for n in (F(0), F(13, 100))], status="passed"),
            indent=2,
        )
    )
