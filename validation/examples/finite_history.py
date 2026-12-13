"""Check finite-history growth bounds for two positive, invertible one-bit updates.

The exact matrices are A/3 for A in MATRICES.
For each history the reference composition is (1/2, 1/2). All graph weights,
extreme column ratios and cycle certificates use rational arithmetic.
"""

from collections import deque
from fractions import Fraction
from math import isqrt, log, sqrt


MATRICES = (((1, 1), (1, 2)), ((2, 1), (1, 3)))
# The constrained regime records the current run of zeroes. State -1 denotes
# the empty initial history. In the free regime a single state suffices.
RULES = {
    "free": ({0: {0: 0, 1: 0}}, 0, ((0,), (1,))),
    "constrained": (
        {-1: {0: 1, 1: 0}, 0: {0: 1}, 1: {0: 2, 1: 0}, 2: {1: 0}},
        -1,
        ((0, 0, 1), (0, 1)),
    ),
}


def verify_matrix_facts():
    """Certify persistence of memory and the cross ratios from the input entries."""
    largest_cross_ratio = Fraction(1)
    for (a, b), (c, d) in MATRICES:
        assert min(a, b, c, d) > 0 and a * d != b * c
        # Right multiplication by an invertible word cannot make the mass
        # row proportional to the all-ones row, for either next action.
        assert a + c != b + d
        cross_ratio = Fraction(a * d, b * c)
        largest_cross_ratio = max(largest_cross_ratio, cross_ratio, 1 / cross_ratio)
        # (1,phi) is a left eigenvector of this integer matrix, where
        # phi=(1+sqrt(5))/2. Its eigenvalue is a+c*phi. The second component
        # checks b+d*phi = (a+c*phi)*phi using phi^2 = 1+phi.
        assert b == c and d == a + c
    assert largest_cross_ratio == 6
    return largest_cross_ratio


def advance(model, vector):
    x, y = vector
    (a, b), (c, d) = MATRICES[model]
    return a * x + b * y, c * x + d * y


def multiplier(history, action, start):
    """The factors 3^{-L} and the initial normalization cancel in this ratio."""
    v = start
    for letter in history:
        v = advance(letter, v)
    return Fraction(sum(advance(action, v)), 3 * sum(v))


def make_graph(length, transitions, initial):
    layer = {((), initial)}
    for _ in range(length):
        layer = {(w + (a,), q1) for w, q in layer for a, q1 in transitions[q].items()}
    # Every automaton state in these two graphs has an infinite continuation.
    pending = deque(sorted(layer))
    vertices = set(layer)
    edges = []
    while pending:
        v = pending.popleft()
        w, q = v
        for a, q1 in transitions[q].items():
            target = (w[1:] + (a,), q1)
            g = multiplier(w, a, (1, 1))
            pure = [multiplier(w, a, p) for p in ((0, 1), (1, 0))]
            assert min(pure) <= g <= max(pure)
            error_factor = max(max(pure) / g, g / min(pure))
            edges.append((v, target, a, g, error_factor))
            if target not in vertices:
                vertices.add(target)
                pending.append(target)
    return vertices, edges


def period_product(period, length, edges):
    """Find and check a closed labeled path bearing a given periodic word."""
    lookup = {(u, a): (v, g) for u, v, a, g, _ in edges}
    history = tuple(period[i % len(period)] for i in range(-length, 0))
    for start, _ in lookup:
        if start[0] != history:
            continue
        vertex = start
        weight = Fraction(1)
        for action in period:
            if (vertex, action) not in lookup:
                break
            vertex, g = lookup[vertex, action]
            weight *= g
        else:
            if vertex == start:
                return weight
    raise AssertionError("No closed path reads the candidate word")


def certify_extremal_cycle(vertices, edges, period, cycle_product, minimize):
    """Exact potential inequalities certify the extremum over all graph cycles.

    For a lower bound the rescaled weights h_e=g_e^period/cycle_product
    must admit P(v)<=P(u) h_e on each edge; multiply round any cycle.
    Use reciprocal scaled weights for the corresponding upper bound.
    """
    scaled = []
    for u, v, _, g, _ in edges:
        h = g**period / cycle_product
        scaled.append((u, v, h if minimize else 1 / h))
    potential = dict.fromkeys(vertices, Fraction(1))
    for _ in range(len(vertices) - 1):
        changed = False
        for u, v, h in scaled:
            bound = potential[u] * h
            if bound < potential[v]:
                potential[v] = bound
                changed = True
        if not changed:
            break
    if any(potential[v] > potential[u] * h for u, v, h in scaled):
        raise ValueError("Candidate cycle does not attain the extremum")


def reference_products(cycle):
    """Enclose the exact product alpha^s beta^t by rational endpoints.

    For either action the positive row (1,(1+sqrt(5))/2) is a left Perron
    vector. For every nonnegative abundance, the ratio of its ordinary mass
    to this weighted mass is bounded above and below. Thus the logarithmic
    rates for any word differ from the average log of its Perron factors by
    O(1/T), uniformly in the initial composition. Under the constrained
    rules, between successive ones there are one or two zeroes, giving
    limiting frequency bounds 1/3 and 1/2 attained by 001 and 01.
    """
    scale = 10**48
    low = Fraction(isqrt(5 * scale**2), scale)
    high = low + Fraction(1, scale)
    assert low**2 < 5 < high**2
    products = []
    for r in (low, high):
        factors = ((3 + r) / 6, (5 + r) / 6)
        value = Fraction(1)
        for a in cycle:
            value *= factors[a]
        products.append(value)
    return products


def compare(length, transitions, initial, cycles, cross_ratio):
    vertices, edges = make_graph(length, transitions, initial)
    max_edge_factor = max(e[-1] for e in edges)
    results = []
    for which, cycle in enumerate(cycles):
        k = len(cycle)
        p = period_product(cycle, length, edges)
        certify_extremal_cycle(vertices, edges, k, p, minimize=(which == 0))
        lo, hi = reference_products(cycle)
        # Compare against both algebraic reference endpoints, before rounding.
        assert p / max_edge_factor**k <= lo <= hi <= p * max_edge_factor**k
        estimated_log = log(float(p)) / k
        true_log = log(float((lo + hi) / 2)) / k
        results.append((estimated_log, abs(estimated_log - true_log)))
    delta = log(cross_ratio)
    tau = (sqrt(cross_ratio) - 1) / (sqrt(cross_ratio) + 1)
    return delta * tau ** (length - 1), log(float(max_edge_factor)), results


def main():
    cross_ratio = verify_matrix_facts()
    for name, (transitions, initial, cycles) in RULES.items():
        print(name)
        print(
            "L    Hilbert bound   sharp edge err   proxy log min    proxy log max    actual min err   actual max err"
        )
        for length in (1, 2, 3, 4, 6):
            hilbert, edge_err, ((proxy_min, err_min), (proxy_max, err_max)) = compare(
                length, transitions, initial, cycles, cross_ratio
            )
            print(
                f"{length:<3}  {hilbert:14.9f} {edge_err:15.9f} {proxy_min:16.9f}"
                f" {proxy_max:16.9f} {err_min:16.9f} {err_max:16.9f}"
            )
        print()


if __name__ == "__main__":
    main()
