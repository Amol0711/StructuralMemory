"""Exact checks of the reset polynomials, ties and finite alphabets.

Run with Python 3.10+ in the same directory as check_windows.py and
check_wiring.py. Uses integer matrix products and rational comparisons.
"""
from collections import Counter
from itertools import combinations, product
from math import inf, prod
from check_windows import basis, eye, mass, mm, proportional, recursion
from check_wiring import graphical, marginal, matrices

Q, E = (0,), ((0, 0, 0),)
B = frozenset({0})


def check(A, hf, hg):
    """Compare recursions to the predicted pair and direct tests up to length 3."""
    assert marginal(Q, E, (A,), {0: eye(len(A))}) == hf
    assert recursion(Q, E, (A,))[0] == hg
    W = eye(len(A))
    for k in range(4):
        U = mm(A, W)
        assert (len(basis(W)) == 1) == (k >= hf)
        assert proportional(mass(U), mass(W)) == (k >= hg)
        W = U


def ties():
    # The mode always reads the bit and its fitness scope is the same bit.
    assert graphical(Q, E, (((B,), (B,)),)) == inf
    stats = Counter()
    for a, b in product(range(1, 5), repeat=2):
        for r, s in product(range(1, 4), repeat=2):
            # Five times a column-stochastic kernel times diag(r,s).
            A = (((5-a)*r, (5-b)*s), (a*r, b*s))
            det = A[0][0]*A[1][1] - A[0][1]*A[1][0]
            assert det == 5*r*s*(b-a)  # det(5 M) = 25 det(M)
            hf = 1 if a == b else inf
            hg = 0 if r == s else hf
            check(A, hf, hg)
            stats[(a == b, r == s)] += 1
    assert stats == {(True, True):12, (True, False):24,
                     (False, True):36, (False, False):72}
    # One constant tied factor and one free factor on the same scope.
    # Cross-context ties can preserve both horizons.
    assert graphical(Q, E, (((B,), (B, B)),)) == inf
    check(((8, 4), (2, 16)), inf, inf)
    # No coordinates, one configuration. No failure even at the empty word.
    check(((7,),), 0, 0)
    print("Binary parameter grid (transition tied, weight tied):", dict(stats))
    print("Redundant tied factor and one-configuration case passed.")


def alphabets():
    A = ((10, 5, 4), (12, 6, 24), (8, 4, 8))
    assert mass(A) == (30, 15, 36)
    assert mass(mm(A, A)) == (768, 384, 768)
    assert len(basis(A)) == 2
    check(A, 2, 2)
    P = ((5, 5, 2), (3, 3, 6), (4, 4, 4))
    assert mass(P) == (12,)*3 and mm(P, P) == ((48,)*3,)*3
    check(P, 2, 0)
    wiring = (((B,), (B,)),)
    assert graphical(Q, E, wiring) == inf
    for t in (0, 1, 2, 3, 9, 17, 100):
        # t=0 gives the embedded binary boundary. For t>0 the uniform
        # refreshment probability is 1/(1+t).
        M, = matrices(((0,), (1,), (2,)), (3,), wiring, t)
        assert (min(map(min, M)) > 0) == (t > 0)
        check(M, inf, inf)
    print("Ternary cases passed: (2,2), (2,0), embedded witness and six mixtures.")


def selection():
    # Acyclic physical graph. Joint selection opens a path via a leaf.
    empty, a, b, d = (frozenset(x) for x in ((), (0,), (1,), (2,)))
    # Or a two-parent child is a collider with an observed descendant.
    for parents, scopes, expected in (
        ((empty, a), (a | b,), inf),
        ((empty, a), (a, b), 2),
        ((empty, a, a | b), (d,), inf),
        ((empty, a, b), (d,), 3),
    ):
        modes = ((parents, scopes),)
        n = len(parents)
        assert graphical(Q, E, modes) == expected
        A = matrices(tuple(product((0, 1), repeat=n)), (2,)*n, modes, 0)
        assert recursion(Q, E, A)[0] == expected
    print("Both acyclic counterexamples and their unary controls passed.")


def constrained_bit():
    # Exactly one memory-preserving step followed by compulsory refreshes.
    # Both graphical and numerical windows can exceed the single-bit cutoff.
    from check_certificates import certify, valid, root
    q, e = {0, 1}, {(0, 0, 1), (1, 1, 1)}
    modes = (((B,), ()), ((frozenset(),), (B,)))
    c = certify(q, e, modes)
    assert valid(c, q, e, modes) and c.length == 2
    assert c.start == 0 and c.next_mode == 1
    assert [c.ranks[root(i, modes)] for i in (0, 1)] == [1, 0]
    assert graphical(q, e, modes) == 2
    X = ((0,), (1,))
    for t in (0, 1, 2, 4, 16):
        A = matrices(X, (2,), modes, t)
        assert recursion(q, e, A)[0] == 2
        assert recursion({1}, {(1, 1, 1)}, A)[0] == 1
    print("One-bit chain passed: all-edge window 2, cycle window 1.")


def covariance():
    # On four spins use J_A=log(3) for active nonempty subsets A.
    # Scale each Gibbs weight by 3 per active subset to clear denominators.
    n = 4
    spins = list(product((-1, 1), repeat=n))
    signs = [[prod(s[i] for i in range(n) if mask & (1 << i))
              for mask in range(1 << n)] for s in spins]
    pairs = tuple((1 << i) | (1 << j) for i,j in combinations(range(n), 2))
    alltests = strict = 0
    for choice in product((0, 1), repeat=len(pairs)):
        edges = [e for e, bit in zip(pairs, choice) if bit]
        for other in [[], [1, 2, 4, 8], [7, 14, 15], [4, 7, 11, 13]]:
            masks = edges + other
            weights = [3**sum(1+row[k] for k in masks) for row in signs]
            T = [sum(w*x for w, x in zip(weights, col)) for col in zip(*signs)]
            def numerator(j, k):
                return T[0]*T[j ^ k] - T[j]*T[k]
            for j, k in product(range(1 << n), repeat=2):
                assert numerator(j, k) >= 0
                alltests += 1
            for i in range(n):
                start = 1 << i
                dist = {start: 0}
                queue = [start]
                for u in queue:
                    for e in edges:
                        if e & u and e ^ u not in dist:
                            dist[e ^ u] = dist[u] + 1
                            queue.append(e ^ u)
                assert numerator(start, start) > 0
                for v, k in dist.items():
                    if start >= v:
                        continue
                    # Stronger integer check here since log(3) < 2.
                    assert numerator(start, v) >= (2**n * 3**len(masks))**2 * 2**k
                    strict += 1
    assert alltests == 65536 and strict == 1152
    print("Gibbs laws:", 64*4, "ordered monomial pairs:", alltests,
          "connected unordered spin pairs:", strict)


if __name__ == "__main__":
    ties()
    alphabets()
    selection()
    constrained_bit()
    covariance()

