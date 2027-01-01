"""Sharpness of the sum of local exterior dimensions, using exact integers.

Run with Python 3.10+ and no extra packages: python3 sharpness.py
Each edge has a distinct input. Its matrix is scaled by (2N)(8N).
The common positive scale leaves all ranks and reset tests unchanged.
"""

from collections import Counter
from itertools import combinations
from math import comb


if not __debug__:
    raise RuntimeError("Run without -O so that the checks execute.")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mm(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(dot(x, y) for y in cols) for x in A)


def outer(x, y):
    return tuple(tuple(a*b for b in y) for a in x)


def wedge(x, y):
    return tuple(x[i]*y[j] - x[j]*y[i] for i, j in combinations(range(len(x)), 2))


def mass(A):
    return tuple(map(sum, zip(*A)))


def check(n, dims):
    """n is the ambient dimension. dims gives the required dimension at each vertex."""
    assert dims and min(dims) >= 1 and max(dims) <= n
    p, c = 2*n, 8*n  # p scales columns, epsilon = 1/c
    t, U = (1,)*n, (2,)*n
    V = [(0,)*n] + [tuple((i == j)-(j == n) for j in range(1, n+1))
                    for i in range(1, n)]
    f = [t] + [tuple(p*(i == j)-2 for j in range(1, n+1)) for i in range(1, n)]
    T = tuple(c*x for x in t)
    H = [T] + [tuple(c+x for x in y) for y in f[1:]]
    # The scaled coordinate basis and its dual.
    assert all(dot(x, y) == p*(i == j) for i, x in enumerate(f)
               for j, y in enumerate([U]+V[1:]))
    slots = [(q, s, r) for q, d in enumerate(dims) for s in range(1, d)
             for r in [*range(1, s), 0]]
    D = sum(comb(d, 2) for d in dims)
    assert len(slots) == D
    X = [tuple(2+x for x in V[r]) for _, _, r in slots]
    z = [wedge(x, V[s]) for x, (_, s, _) in zip(X, slots)]
    hb = [(H[s], f[r]) if r else (T, f[s]) for _, s, r in slots]
    beta = [wedge(h, b) for h, b in hb]
    for i, (q, s, r) in enumerate(slots):
        for j, (v, k, l) in enumerate(slots):
            if q == v:
                expected = c*(r == k) - (r == l)*(s == k) if r else c*(s == k)
                assert dot(beta[i], z[j]) == p*p*expected
                assert j < i or (expected != 0) == (j == i)

    # A chain through the slots, plus rank-one loops and a directed ring.
    edges = []
    for i in range(D-1):
        q, v, k = slots[i][0], slots[i+1][0], slots[i+1][1]
        h, b = hb[i]
        A = tuple(tuple(x*a+y*d for a, d in zip(h, b)) for x, y in zip(X[i+1], V[k]))
        edges.append((q, v, A, z[i+1], beta[i]))
    zero = (0,)*comb(n, 2)
    for q, d in enumerate(dims):
        for s in range(1, d):
            edges.append((q, q, outer(U, H[s]), zero, zero))
        edges.append((q, (q+1) % len(dims), outer(U, T), zero, zero))

    # The loop masses and t span the desired rows. Every outgoing row
    # annihilates all omitted dual coordinates, proving the reverse inclusion.
    for q, d in enumerate(dims):
        rows = {mass(A) for a, v, A, _, _ in edges if q == a == v}
        assert all(tuple(p*x for x in H[s]) in rows for s in range(1, d))
    for q, v, A, y, b in edges:
        assert min(map(min, A)) > 0
        assert all(dot(x, w) == 0 for x in A for w in V[dims[q]:])
        assert tuple(wedge(a, d) for a, d in combinations(A, 2)) == outer(y, b)

    # Check Cauchy--Binet entry by entry on every legal adjacent pair.
    # A surviving product must follow strictly increasing chain indices.
    pairs = 0
    for i, (_, v, A, y, b) in enumerate(edges):
        for j, (q, _, B, w, h) in enumerate(edges):
            if q != v:
                continue
            pairs += 1
            k = dot(h, y)
            C = mm(B, A)
            assert tuple(wedge(a, d) for a, d in combinations(C, 2)) == outer(
                tuple(k*x for x in w), b)
            assert k == 0 or i < j < D-1
            assert j != i+1 or j >= D-1 or k != 0

    # Independent count of ordered, consecutive labeled edges at each state.
    incoming = Counter(e[1] for e in edges)
    outgoing = Counter(e[0] for e in edges)
    assert pairs == sum(incoming[q]*outgoing[q] for q in range(len(dims)))
    if D:
        # An explicit failure after D-1 inputs, also when this word is empty.
        P = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
        for _, _, A, _, _ in edges[:D-1]:
            P = mm(A, P)
        q, s, r = slots[-1]
        exit_mode = outer(U, H[s])
        assert r == 0 and (q, q, exit_mode, zero, zero) in edges
        assert any(wedge(mass(P), mass(mm(exit_mode, P))))
    else:
        assert all(len(set(mass(A))) == 1 for _, _, A, _, _ in edges)
    assert len(edges) == sum(dims) + max(D-1, 0)
    if dims in ((6, 6, 6), (10,)):
        assert D == 45
    print(f"N={n}, dimensions={dims}, window={D}, edges={len(edges)}, pairs={pairs}")
    return pairs


if __name__ == "__main__":
    cases = [(n, (n,)) for n in range(1, 11)]
    cases += [(1, (1, 1, 1)), (4, (1, 1)), (2, (1, 2, 1, 1)), (3, (3, 2, 1, 3)),
              (5, (3, 4, 5)), (5, (2, 5, 3, 4)), (6, (6, 6, 6)), (8, (1, 6, 2, 3))]
    single = sum(check(n, dims) for n, dims in cases if len(dims) == 1)
    multi = sum(check(n, dims) for n, dims in cases if len(dims) > 1)
    assert (single, multi) == (7513, 2520)
    count = single + multi
    print(f"S1 adjacent edge pairs: {single} single-state + {multi} multi-state = {count}.")
    assert len(cases) == len(set(cases)) == 18 and count == 10033
    print(f"All {len(cases)} profiles and {count} legal adjacent pairs passed.")
