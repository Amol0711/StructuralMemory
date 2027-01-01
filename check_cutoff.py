"""Compare the two exterior-square initializations in Theorem 1.

Use primitive integer rows for rank tests. Nonzero scalar factors on
individual modes affect neither span nor vanishing of the generators.
"""
from collections import Counter
from math import comb, inf

from check_bounds import MODELS, systems
from check_cascade import M
from check_windows import basis, compound, mass, mm, parts, recursion

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def compare(Q, E, matrices):
    window, O = recursion(Q, E, matrices)
    cap = sum(comb(len(O[q]), 2) for q in Q)
    n = len(matrices[0])
    C = tuple(compound(A) for A in matrices)
    zeta = tuple(compound((mass(A), (1,)*n))[0] for A in matrices)
    out = {q: [(a, r) for i, a, r in E if i == q] for q in Q}

    def image(U, q):
        return tuple(x for a, r in out[q] for x in mm(U[r], C[a]))

    # Retain earlier rows during closure. A simultaneous round prepends
    # one edge to every represented continuation at its target.
    U = {q: basis(tuple(zeta[a] for a, r in out[q])) for q in Q}
    for _ in range(cap+1):
        V = {q: basis(U[q]+image(U, q)) for q in Q}
        if all(len(V[q]) == len(U[q]) for q in Q):
            break
        U = V
    else:
        raise AssertionError("Closure did not stabilize")
    for q in Q:
        wedge = compound(O[q])
        assert len(basis(wedge+U[q])) == len(wedge)
    refined = sum(map(len, U.values()))
    assert refined <= cap

    # Without retention, zero certifies a finite window, while an
    # unchanged nonzero family certifies persistence at all lengths.
    for k in range(refined+1):
        if not any(U.values()):
            measured = k
            break
        V = {q: basis(image(U, q)) for q in Q}
        for q in Q:
            assert len(basis(U[q]+V[q])) == len(U[q])
        if all(len(V[q]) == len(U[q]) for q in Q):
            measured = inf
            break
        U = V
    else:
        raise AssertionError("Strict drops exceeded the available dimension")
    assert window == measured and (window == inf or window <= refined)
    return window, refined, cap


def survey():
    outcomes = Counter()
    components = 0
    for key, Q, E in systems():
        modes = MODELS[key[2]-1][:2]
        outcomes[compare(Q, E, modes)] += 1
        for C, B in parts(Q, E):
            compare(C, B, modes)
            components += 1
    sub = [(h, r, d, k) for (h, r, d), k in outcomes.items() if 0 < h < inf]
    counts = (sum(outcomes.values()), sum(k for h, r, d, k in sub),
              sum(k for h, r, d, k in sub if r < d),
              sum(k for h, r, d, k in sub if h == r),
              sum(k for h, r, d, k in sub if h == d))
    assert counts == (1272, 610, 244, 288, 178)
    print("Systems, positive finite, smaller, refined attained, dimension bound attained:", counts)
    assert components == 1470
    print("Cyclic component comparisons:", components)
    case = compare({0}, {(0, 0, 0), (0, 1, 0)}, (M['0'], M['1']))
    assert case == (2, 3, 6)
    print("Cascade (window, refined, dimension bound):", case)


if __name__ == "__main__":
    survey()
