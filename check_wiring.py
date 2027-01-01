"""Check the unrestricted quotient and state-dependent fitness ancestors.

Run with Python 3.10+ from the directory containing check_windows.py.
The matrices below are multiplied by positive scalars to clear denominators.
The projection test restores a common scale on both sides of each identity.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import prod, inf
from random import Random
from check_windows import basis, compound, eye, mass, mm, recursion, trim, parts


def allsubsets(n):
    return tuple(frozenset(i for i in range(n) if code & (1 << i))
                 for code in range(1 << n))


def step(state, mode):
    marked, pairs = state
    parents, scopes = mode
    for scope in scopes:
        support = frozenset(j for i, j in pairs if i in scope)
        pairs = pairs.union(product(support, repeat=2))
        if marked & scope:
            marked = marked | support
    indices = range(len(parents))
    active = frozenset(i for i in indices if marked & parents[i])
    links = frozenset((i, j) for i, j in product(indices, repeat=2)
                      if i == j or any((a, b) in pairs
                                       for a in parents[i] for b in parents[j]))
    return active, links


def graphical(Q, E, modes):
    n = len(modes[0][0])
    I = frozenset(range(n))
    initial = I, frozenset(product(I, repeat=2))
    frontier = frozenset((q, initial) for q in Q)
    seen = set()
    while frontier not in seen:
        if not any(marked & f for q, (marked, links) in frontier
                   for p, a, r in E if p == q for f in modes[a][1]):
            return len(seen)
        seen.add(frontier)
        frontier = frozenset((r, step(pair, modes[a])) for q, pair in frontier
                             for p, a, r in E if p == q)
    return inf


def matrices(X, sizes, modes, mix):
    # On the boundary, a coordinate is 1 with probability 1/2 if all
    # parents are 1, and is 0 otherwise. With mix=m>0 apply uniform
    # refreshment with probability 1/(m+1) at each coordinate.
    def entry(x, y, parents, scopes):
        w = prod(2+int(all(x[i] == 1 for i in F)) for F in scopes)
        for i, pa in enumerate(parents):
            bit = int(all(x[j] == 1 for j in pa))
            h = (2-bit, bit, 0)[y[i]]
            w *= h if not mix else mix*sizes[i]*h+2
        return w
    return tuple(tuple(tuple(entry(x, y, pa, scopes) for x in X) for y in X)
                 for pa, scopes in modes)


def ancestry(Q, E, modes):
    J = {q: set() for q in Q}
    while True:
        before = sum(map(len, J.values()))
        for q, a, r in E:
            parents, scopes = modes[a]
            J[q].update(*scopes)
            for i in list(J[r]):
                J[q].update(parents[i])
        if sum(map(len, J.values())) == before:
            return J


def projection(X, J):
    keys = [tuple(x[i] for i in sorted(J)) for x in X]
    return tuple(tuple(int(x == label) for x in keys) for label in sorted(set(keys)))


def marginal(Q, E, A, Pi):
    # Rank-one test on terminal marginal rows. The spaces descend because
    # each projected next-state matrix factors through the source marginal.
    V = {q: compound(Pi[q]) for q in Q}
    compounds = tuple(map(compound, A))
    for k in range(1+sum(len(U) for U in V.values())):
        if not any(V.values()):
            return k
        W = {q: basis(x for p, a, r in E if p == q
                      for x in mm(V[r], compounds[a])) for q in Q}
        assert all(len(basis(V[q]+W[q])) == len(V[q]) for q in Q)
        if all(len(W[q]) == len(V[q]) for q in Q):
            return inf
        V = W
    raise AssertionError("The marginal iteration did not terminate")


def case(sizes, modes, Q, E, stats):
    X = tuple(product(*(range(n) for n in sizes)))
    A0 = matrices(X, sizes, modes, 0)
    A1 = matrices(X, sizes, modes, 20)
    assert min(min(r) for M in A1 for r in M) > 0
    restrictions = list(parts(Q, E))
    for j, (states, edges) in enumerate([(Q, E)]+restrictions):
        stats['automata' if j == 0 else 'component checks'] += 1
        G = graphical(states, edges, modes)
        J = ancestry(states, edges, modes)
        Pi = {q: projection(X, J[q]) for q in states}
        for q in states:
            assert len(Pi[q]) == prod(sizes[i] for i in J[q])
        if j == 0:
            stats['varying ancestor sets'] += len({frozenset(S) for S in J.values()}) > 1
            stats['graphical '+str(G)] += 1
        for positive, A in enumerate((A0, A1)):
            for q, a, r in edges:
                P = mm(Pi[r], A[a])
                assert len(basis(Pi[q]+P)) == len(Pi[q])
            H, O = recursion(states, edges, A)
            assert all(len(O[q]) <= len(Pi[q]) for q in states)
            F = marginal(states, edges, A, Pi)
            assert H <= F <= G
            if not positive:
                assert H == F == G
            else:
                stats['strict positive discrepancies'] += H != G
    return len(restrictions)


@cache
def reduced_binary_mode(mode, mix):
    """Build one quotient mode from its own parent sets, after relabeling.

    Each weight is 1 or 3/2. At the boundary, kernel probabilities of one
    are 0 or 1/2. With a uniform mixture of weight 1/16 they are 1/32 or
    1/2. Use the full two-bit mode's denominator even when |J| is 0 or 1.
    """
    parents, (scope,) = mode
    assert mix in (0, 15)
    D = 2 if mix == 0 else 64   # full kernel denominator in matrices()
    configs = tuple(product((0, 1), repeat=len(parents)))

    def entry(x, y):
        value = (2 + int(all(x[i] for i in scope))) * D**(2-len(parents))
        for bit, pa in zip(y, parents):
            one = D//2 if all(x[i] for i in pa) else (2 if mix else 0)
            value *= one if bit else D-one
        return value
    return tuple(tuple(entry(x, y) for x in configs) for y in configs)


def graphical_composition(modes):
    """First length at which every marked union is empty."""
    coordinates = frozenset(range(len(modes[0][0])))
    root = coordinates, frozenset(product(coordinates, repeat=2))
    frontier = frozenset([root])
    seen = set()
    while frontier not in seen:
        if not any(marked for marked, _ in frontier):
            return len(seen)
        seen.add(frontier)
        frontier = frozenset(step(pair, mode) for pair in frontier for mode in modes)
    return inf


def quotient_tests():
    """Proposition 5, separate from the history and successor counts of Table S2."""
    Q, E = {0}, {(0, 0, 0), (0, 1, 0)}
    X = tuple(product((0, 1), repeat=2))
    family = [((pa, pb), (f,)) for pa, pb, f in product(allsubsets(2), repeat=3)]
    sizes = Counter()
    settings = {0: Counter(), 15: Counter()}
    identities = Counter()
    for modes in product(family, repeat=2):
        J = tuple(sorted(ancestry(Q, E, modes)[0]))
        sizes[len(J)] += 1
        Pi = projection(X, J)
        assert mass(Pi) == (1,)*4 and len(Pi) == 2**len(J)
        # Every needed parent and fitness argument must be in J.
        def remap(indices):
            return frozenset(J.index(i) for i in indices)
        reduced = tuple((tuple(remap(pa[i]) for i in J), (remap(f),))
                        for pa, (f,) in modes)
        h = graphical(Q, E, modes)
        assert h == graphical_composition(reduced)
        for mix in settings:
            full = matrices(X, (2, 2), modes, mix)
            small = tuple(reduced_binary_mode(mode, mix) for mode in reduced)
            for A, B in zip(full, small):
                assert mm(Pi, A) == mm(B, Pi)
                identities[mix] += 1
            hg = recursion(Q, E, full)[0]
            hg_reduced = recursion(Q, E, small)[0]
            hf_reduced = marginal(Q, E, small, {0: eye(len(Pi))})
            # Equality of all four horizons is an observation for this family.
            assert hg == hg_reduced == hf_reduced == h
            settings[mix][hg] += 1
    assert sizes == {0: 256, 1: 384, 2: 3456}
    for mix, counts in settings.items():
        assert counts == {0: 256, 1: 105, 2: 42, inf: 3693}
        assert identities[mix] == 8192
        label = "boundary" if mix == 0 else "uniform mixture of weight 1/16"
        print("Quotients at", label, "with horizons 0, 1, 2, infinity:",
              [counts[k] for k in (0, 1, 2, inf)])
    assert sum(identities.values()) == 16384
    print("Projection identities:", sum(identities.values()),
          "settings:", sum(sum(counts.values()) for counts in settings.values()))


def run():
    seed = 17041
    rng = Random(seed)
    component_hist = Counter()
    counts = Counter()
    for sizes, trials in [((2, 2), 144), ((2, 3), 48), ((3,), 48)]:
        n = len(sizes)
        choices = allsubsets(n)
        for _ in range(trials):
            modes = [(tuple(rng.choices(choices, k=n)),
                      tuple(rng.choices(choices, k=rng.randrange(3)))) for _ in range(2)]
            while True:
                E = {(q, a, r) for q, a in product(range(3), range(2))
                     if (r := rng.randrange(-1, 3)) >= 0}
                states, edges = trim([0], E)
                if states:
                    break
            component_hist[case(sizes, modes, states, edges, counts)] += 1
    assert component_hist == {1: 211, 2: 28, 3: 1}
    assert sum(component_hist.values()) == counts['automata']
    assert sum(k*v for k, v in component_hist.items()) == counts['component checks']
    print(f"S2 Corollary 8, two modes, seed {seed}: {counts['automata']} systems + "
          f"{counts['component checks']} cyclic restrictions. Systems by component count:",
          dict(sorted(component_hist.items())))
    assert counts['automata'] == 240 and counts['component checks'] == 270
    assert counts['strict positive discrepancies'] == 0
    quotient_tests()
    print('Boundary and positive local tables:', dict(sorted(counts.items())))
    print('All wiring, ancestry and marginal checks passed.')


if __name__ == '__main__':
    run()
