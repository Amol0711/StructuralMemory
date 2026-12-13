"""Check perturbations, history weights and simple cycles for the three-bit cascade."""

from fractions import Fraction as F
from itertools import product
import json
from math import log, prod
from pathlib import Path
from random import Random


BITS = (0, 1)
PAIRS = tuple(product(BITS, repeat=2))
TRIPLES = tuple(product(BITS, repeat=3))
LOW, HIGH = F(19, 40), F(51, 40)
VISIBLE, HIDDEN = F(1, 40), F(1, 16)
EDGE_ERROR = F(13, 160)
SEED = 4612026
SAMPLES = 256
CYCLES = {"unrestricted": "0011", "no11": "001", "alternating": "01"}


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def parameters():
    """Flatten theta^A[u], theta^C[u,A], f[u,C], theta^B[u,A,C,B] in binary order."""
    channel = [F(1, 10), F(9, 10)]
    fitness = [F(3, 2) if u == c else F(1, 4) for u, c in PAIRS]
    hidden = [(1 + F(2 * b - 1, 4) + F(2 * a - 1, 8) + F(2 * c - 1, 8)) / 2 for a, c, b in TRIPLES]
    return channel * 3 + fitness + hidden * 2


def draw_samples():
    rng = Random(SEED)
    base = parameters()
    radii = [VISIBLE] * 10 + [HIDDEN] * 16
    for _ in range(SAMPLES):
        yield [v + width * F(rng.randint(-1024, 1024), 1024) for v, width in zip(base, radii)]


def columns(params):
    """The complete population update and its projection on (A,C)."""

    def prob(bit, p):
        return p if bit else 1 - p

    full, visible = {}, {}
    for u in BITS:
        x = params[u]
        for a, c in PAIRS:
            y = params[2 + 2 * u + a]
            f = params[6 + 2 * u + c]
            visible[u, a, c] = [f * prob(i, x) * prob(j, y) for i, j in PAIRS]
            for b in BITS:
                z = params[10 + 8 * u + 4 * a + 2 * c + b]
                row = [f * prob(i, x) * prob(j, y) * prob(k, z) for i, j, k in TRIPLES]
                full[u, a, c, b] = row
                check(sum(row) == f and min(row) > 0, "reproductive weights")
                check(marginal(row) == visible[u, a, c], "visible projection")
    return full, visible


def marginal(v):
    return [a + b for a, b in zip(v[::2], v[1::2])]


def check_baseline():
    model = json.loads(Path(__file__).with_name("input.json").read_text(encoding="utf-8"))
    check(model["fixed_periodic_phases"] == CYCLES, "baseline schedules")
    for name, states, cols in zip(("full", "visible"), (TRIPLES, PAIRS), columns(parameters())):
        check(model["state_order_" + name] == ["".join(map(str, x)) for x in states], "state order")
        for u in BITS:
            actual = [cols[(u,) + x] for x in states]
            expected = [[F(v) for v in col] for col in zip(*model[name + "_matrices"][u])]
            check(actual == expected, "baseline matrices")


def terms(p, i, j, a):
    return p[i], p[2 + 2 * j], p[3 + 2 * j], p[6 + 2 * a], p[7 + 2 * a]


def multiplier(x, c0, c1, f0, f1):
    pi = (1 - x) * c0 + x * c1
    return pi, (1 - pi) * f0 + pi * f1


def verify_columns(p, weights):
    """For each initial column, check next mass after every two-mode history."""
    full, visible = columns(p)
    fitness = [[p[6 + 2 * u + c] for _, c in PAIRS] for u in BITS]
    for i, j in PAIRS:
        one_step = []
        for a, c, b in TRIPLES:
            z = full[i, a, c, b]
            after = [
                sum(k * v for k, v in zip(row, z))
                for row in zip(*(full[(j,) + s] for s in TRIPLES))
            ]
            projected = [
                sum(k * v for k, v in zip(row, visible[i, a, c]))
                for row in zip(*(visible[(j,) + s] for s in PAIRS))
            ]
            check(marginal(after) == projected, "two-step projection")
            if c == b == 0:
                one_step.append(sum(after) / sum(z))
            for u in BITS:
                mass = sum(v * f for v, f in zip(projected, fitness[u]))
                direct = sum(v * f for v, f in zip(after, (x for x in fitness[u] for _ in BITS)))
                check(mass == direct == sum(after) * weights[i, j, u], "two-step growth identity")
        check(abs(one_step[0] - one_step[1]) >= F(9, 10), "one-step dependence")
    check(min(p[k + 1] - p[k] for k in range(10, 26, 2)) >= F(1, 8), "hidden persistence")


def simple_cycles(rule):
    """Each cycle visits at most four distinct histories. Use its least rotation."""
    result = {}
    for length in range(1, 5):
        for w in product(BITS, repeat=length):
            if w != min(w[j:] + w[:j] for j in range(length)):
                continue
            edges = [(w[(j - 2) % length], w[j - 1], w[j]) for j in range(length)]
            if len({e[:2] for e in edges}) != length:
                continue
            if rule == "no11" and any(i == j == 1 for i, j, _ in edges):
                continue
            if rule == "alternating" and any(i == j for i, j, _ in edges):
                continue
            result["".join(map(str, w))] = edges
    return result


def check_box(cycles):
    base = parameters()
    check(
        min(base[10:]) - HIDDEN == F(3, 16) and max(base[10:]) + HIDDEN == F(13, 16),
        "hidden probabilities",
    )
    check(F(1, 4) - 2 * HIDDEN == F(1, 8), "hidden contrast")
    check((F(4, 5) - 2 * VISIBLE) * (F(5, 4) - 2 * VISIBLE) == F(9, 10), "visible contrast")
    intervals = {}
    for e in TRIPLES:
        nominal = terms(base, *e)
        pi, g = multiplier(*nominal)
        check(g == (HIGH if e[0] == e[2] else LOW), "lag-two multiplier")
        # Each term is separately affine in five entries, so corners suffice.
        for signs in product((-1, 1), repeat=5):
            r, y = multiplier(*(v + s * VISIBLE for v, s in zip(nominal, signs)))
            check(abs(r - pi) <= F(9, 200) and abs(y - g) <= EDGE_ERROR, "corner bounds")
            if e == (0, 0, 1) and all(s == 1 for s in signs):
                check((r - pi, y - g) == (F(9, 200), EDGE_ERROR), "attained bounds")
        intervals[e] = g - EDGE_ERROR, g, g + EDGE_ERROR
    box = {}
    for rule, choices in cycles.items():
        winner = CYCLES[rule]
        low, nominal, high = [prod(intervals[e][k] for e in choices[winner]) for k in range(3)]
        for word, edges in choices.items():
            if word != winner:
                other = prod(intervals[e][0] for e in edges)
                check(high ** len(word) < other ** len(winner), "strict minimum over box")
        box[rule] = dict(
            minimum_cycle=winner,
            period=len(winner),
            lower_product=str(low),
            nominal_product=str(nominal),
            upper_product=str(high),
        )
    check(F(box["unrestricted"]["upper_product"]) == F(89, 160) ** 4, "unrestricted bound")
    check(F(box["no11"]["upper_product"]) < F(3, 4) ** 3, "constrained decay")
    check(F(box["alternating"]["lower_product"]) == F(191, 160) ** 2, "forced growth")
    # Compare the two cycle gaps with twice the uniform log error via powers.
    scale = LOW / (LOW - EDGE_ERROR)
    check(scale == F(76, 63) and HIGH / LOW < scale**6 < (HIGH / LOW) ** 2, "log gaps")
    check(scale * LOW < 1 and scale**3 * LOW**2 * HIGH < 1 and HIGH > scale, "growth signs")
    check(
        (round(log(HIGH / LOW) / 3, 3), round(2 * log(scale), 3)) == (0.329, 0.375),
        "rounded log comparisons",
    )
    return box


def verify_samples(cycles):
    # Every cycle length divides twelve. Comparing twelfth powers avoids root rounding.
    minima = {rule: [] for rule in cycles}
    for p in draw_samples():
        weights = {e: multiplier(*terms(p, *e))[1] for e in TRIPLES}
        verify_columns(p, weights)
        for rule, choices in cycles.items():
            powers = {
                w: prod(weights[e] for e in edges) ** (12 // len(w)) for w, edges in choices.items()
            }
            best = min(powers.values())
            check([w for w in powers if powers[w] == best] == [CYCLES[rule]], "sample optimum")
            minima[rule].append(best)
    limits = {"unrestricted": (4284, 5109), "no11": (6153, 6974), "alternating": (12209, 13233)}
    for rule, (low, high) in limits.items():
        check(F(low, 10000) ** 12 <= min(minima[rule]) < F(low + 1, 10000) ** 12, "lower rounding")
        check(
            F(high - 1, 10000) ** 12 < max(minima[rule]) <= F(high, 10000) ** 12, "upper rounding"
        )
    return {r: [f"{x/10000:.4f}" for x in limits[r]] for r in limits}


def main():
    check_baseline()
    cycles = {r: simple_cycles(r) for r in CYCLES}
    check([len(cycles[r]) for r in cycles] == [6, 3, 1], "simple cycle counts")
    bounds = check_box(cycles)
    sampled = verify_samples(cycles)
    print(
        json.dumps(
            dict(
                status="passed",
                seed=SEED,
                perturbation_samples=SAMPLES,
                grid_coordinates_per_sample=len(parameters()),
                sample_edge_weights=8 * SAMPLES,
                sample_regime_extrema=len(cycles) * SAMPLES,
                two_step_growth_identities=64 * SAMPLES,
                whole_box_edge_corners=32 * len(TRIPLES),
                whole_box_minimizing_cycle_enclosures=bounds,
                sampled_minimum_ranges=sampled,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
