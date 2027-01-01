"""Exact finite-window checks for positive switched systems.

Run with Python 3.10+ and no extra packages: python3 check_windows.py
Each matrix is row-major. Each transition is (source, mode, target).
Null words have identity products. Symbols act by left multiplication.
All rank computations use primitive integer rows, and no tolerance is used.
Per-mode positive scalar factors may be removed in rank/ratio-constancy tests.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, inf
from random import Random

if not __debug__:
    raise RuntimeError("Run Python without -O so the assertions execute.")


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mm(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) for c in cols) for r in A)


def power(A, k):
    C = eye(len(A))
    for _ in range(k):
        C = mm(A, C)
    return C


def kron(A, B):
    return tuple(tuple(x*y for x in a for y in b) for a in A for b in B)


def mass(A):
    return tuple(map(sum, zip(*A)))


def proportional(s, t):
    # t is a positive mass row. Compare every pure start with start zero.
    assert min(t) > 0
    return all(x*t[0] == y*s[0] for x, y in zip(s, t))


def basis(rows):
    """Row-echelon reduction with arbitrary precision integers."""
    pivots = {}
    for r in rows:
        for i in sorted(pivots):
            if r[i]:
                u = pivots[i]
                r = tuple(u[i]*x - r[i]*y for x, y in zip(r, u))
        if any(r):
            j = next(i for i, x in enumerate(r) if x)
            h = gcd(*r) * (1 if r[j] > 0 else -1)
            pivots[j] = tuple(x // h for x in r)
    return tuple(pivots[j] for j in sorted(pivots))


def compound(A):
    return tuple(tuple(x[i]*y[j] - x[j]*y[i]
                       for i, j in combinations(range(len(x)), 2))
                 for x, y in combinations(A, 2))


def reachable(starts, edges):
    seen = set(starts)
    while True:
        new = seen | {v for u, a, v in edges if u in seen}
        if new == seen:
            return seen
        seen = new


def trim(starts, edges):
    # Fixed point of removing states with no surviving successor.
    Q = reachable(starts, edges)
    while True:
        keep = {q for q, _, r in edges if q in Q and r in Q}
        if keep == Q:
            return Q, {(q, a, r) for q, a, r in edges if q in Q and r in Q}
        Q = keep


def parts(Q, E):
    """All cyclic SCCs of the small automaton, via mutual reachability."""
    reach = {q: reachable([q], E) for q in Q}
    unseen = set(Q)
    while unseen:
        q = min(unseen)
        C = {r for r in reach[q] if q in reach[r]}
        unseen -= C
        inside = {(i, a, j) for i, a, j in E if i in C and j in C}
        if inside:
            yield C, inside


def recursion(Q, E, matrices):
    """Observable spaces and the descending exterior-square iteration."""
    n = len(matrices[0])
    t = (1,)*n
    O = {q: (t,) for q in Q}
    out = {q: [(a, r) for x, a, r in E if x == q] for q in Q}
    assert Q and all(out.values())
    for _ in range(len(Q)*(n-1)+1):
        U = {q: basis(O[q] + tuple(b for a, r in out[q]
                                    for b in mm(O[r], matrices[a]))) for q in Q}
        if all(len(U[q]) == len(O[q]) for q in Q):
            break
        O = U
    else:
        raise AssertionError("Observable spaces failed to stabilize")
    # Solve O[r] M_a = H_e O[q] in the echelon basis, including
    # rectangular transitions. Verify the full matrix identity exactly.
    for q, a, r in E:
        target = mm(O[r], matrices[a])
        H = []
        for t0 in target:
            residue = t0
            coeffs = []
            for b in O[q]:
                j = next(i for i, x in enumerate(b) if x)
                h = F(residue[j], b[j])
                coeffs.append(h)
                residue = tuple(x - h*y for x, y in zip(residue, b))
            assert not any(residue)
            H.append(tuple(coeffs))
        assert mm(H, O[q]) == target
    C = tuple(map(compound, matrices))
    V = {q: compound(O[q]) for q in Q}
    cap = sum(comb(len(o), 2) for o in O.values())
    for k in range(cap+1):
        if not any(V.values()):
            return k, O
        U = {q: basis(b for a, r in out[q] for b in mm(V[r], C[a]))
             for q in Q}
        for q in Q:
            assert len(basis(V[q]+U[q])) == len(V[q])
        if all(len(U[q]) == len(V[q]) for q in Q):
            return inf, O
        V = U
    raise AssertionError("Exterior-space dimension bound exceeded")


def classify_lift(vertices, edges):
    """Compute cycle edges in the history graph by two iterative DFS passes.

    Also recover all edges on paths with infinite continuations, by reverse
    reachability from cycles. This construction starts on the untrimmed graph.
    """
    fwd = {q: [] for q in vertices}
    rev = {q: [] for q in vertices}
    for u, a, v in edges:
        fwd[u].append(v)
        rev[v].append(u)
    done, order = set(), []
    for x in vertices:
        if x in done:
            continue
        stack = [(x, False)]
        while stack:
            v, close = stack.pop()
            if close:
                order.append(v)
            elif v not in done:
                done.add(v)
                stack.append((v, True))
                stack.extend((u, False) for u in fwd[v] if u not in done)
    label = {}
    for x in reversed(order):
        if x in label:
            continue
        stack = [x]
        while stack:
            v = stack.pop()
            if v not in label:
                label[v] = x
                stack.extend(rev[v])
    cyclic = {(u, a, v) for u, a, v in edges if label[u] == label[v]}
    live = {u for u, _, _ in cyclic}
    stack = list(live)
    while stack:
        for u in rev[stack.pop()]:
            if u not in live:
                live.add(u)
                stack.append(u)
    return {(u, a, v) for u, a, v in edges if v in live}, cyclic


def history(k, starts, original):
    """Construct the lifted graph from the original starts, then classify it."""
    V = {((), s) for s in starts}
    for _ in range(k):
        V = {(w+(a,), r) for w, q in V for i, a, r in original if q == i}
    stack, edges = list(V), set()
    while stack:
        u = stack.pop()
        w, q = u
        for i, a, r in original:
            if i != q:
                continue
            v = ((w+(a,))[1:], r)
            edges.add((u, a, v))
            if v not in V:
                V.add(v)
                stack.append(v)
    return classify_lift(V, edges)


def windows(k, Q, E):
    """Every k-history plus one legal successor, starting at every state."""
    nodes = {((), q) for q in Q}
    for _ in range(k):
        nodes = {(w+(a,), r) for w, q in nodes for i, a, r in E if i == q}
    return nodes, {((w, q), a, ((w+(a,))[1:], r))
                   for w, q in nodes for i, a, r in E if i == q}


totals = Counter()
full_hist, cyc_hist = Counter(), Counter()


def path_bound(Q, E, O):
    """Weight components by full observable dimensions, retaining exits."""
    reach = {q: reachable([q], E) for q in Q}
    group = {q: min(r for r in reach[q] if q in reach[r]) for q in Q}
    weights = Counter()
    for q in Q:
        weights[group[q]] += comb(len(O[q]), 2)
    costs = dict(weights)
    arcs = {(group[q], group[r]) for q, _, r in E if group[q] != group[r]}
    for _ in range(len(weights)-1):
        for i, j in arcs:
            costs[j] = max(costs[j], costs[i]+weights[j])
    assert all(costs[j] >= costs[i]+weights[j] for i, j in arcs)
    return max(costs.values())



def verify(starts, edges, matrices, *, survey=False):
    n = len(matrices[0])
    assert all(len(A) == n and all(len(x) == n and min(x) >= 0 for x in A)
               and min(mass(A)) > 0 for A in matrices)
    assert len(edges) == len({(q, a) for q, a, _ in edges})
    Q, E = trim(starts, edges)
    if not Q:
        for k in range(4):
            assert history(k, starts, edges) == (set(), set())
        return None
    H, O = recursion(Q, E, matrices)
    bound = path_bound(Q, E, O)
    total = sum(comb(len(O[q]), 2) for q in Q)
    assert bound <= total and (H == inf or H <= bound)
    pieces = list(parts(Q, E))
    assert pieces
    # Recompute the spaces inside each cyclic SCC using only its own edges.
    component_results = [recursion(C, F0, matrices) for C, F0 in pieces]
    K = max(h for h, _ in component_results)
    assert K <= H
    if survey:
        totals["systems"] += 1
        totals["finite full window"] += H != inf
        totals["finite with smaller path bound"] += H != inf and bound < total
        full_hist[H] += 1
        cyc_hist[K] += 1
        totals["strict separation"] += (K < H)
        totals["varied observable dimensions"] += (len(set(map(len, O.values()))) > 1)
        totals["partial starts"] += bool(Q - set(starts))
        totals["retained fewer states than reachable"] += bool(reachable(starts, edges) - Q)
        totals["multiple cyclic components"] += (len(pieces) > 1)
        totals["states with smaller local observability in cyclic components"] += sum(
            len(B) < len(O[q]) for h, P in component_results for q, B in P.items())

    words = {(): eye(n)}
    def matrix(w):
        if w not in words:
            words[w] = mm(matrices[w[-1]], matrix(w[:-1]))
        return words[w]

    # This test is independent of observability, exterior squares and bases.
    def direct(edges_at_k):
        ok = True
        for (w, q), a, _ in edges_at_k:
            # Evaluate every retained edge, even after a first failure.
            ok &= proportional(mass(matrix(w+(a,))), mass(matrix(w)))
        return ok

    def rank_one(nodes, Obs):
        ok = True
        for w, q in nodes:
            D = matrix(w)
            ok &= all(proportional(row, mass(D)) for row in mm(Obs[q], D))
        return ok

    for k in range(len(Q)*comb(n, 2)+1):
        full_edges, cycle_edges = history(k, starts, edges)
        full_nodes, expected = windows(k, Q, E)
        assert full_edges == expected
        assert direct(full_edges) == (H <= k) == rank_one(full_nodes, O)
        union = set()
        for (C, F0), (h, Obs) in zip(pieces, component_results):
            subnodes, subedges = windows(k, C, F0)
            union.update(subedges)
            assert direct(subedges) == (h <= k) == rank_one(subnodes, Obs)
        assert cycle_edges == union
        assert direct(cycle_edges) == (K <= k)
        if survey:
            totals["window lengths"] += 1
            totals["retained edge occurrences"] += len(full_edges)
            totals["cycle edge occurrences"] += len(cycle_edges)
    return H, K, tuple(len(O[q]) for q in sorted(Q))


# Positive 3x3 matrices, used for exact equality in the dimension bound.
A3 = ((2, 2, 3), (2, 2, 1), (2, 2, 2))
B3 = ((4, 1, 2), (3, 1, 1), (7, 2, 3))


def examples():
    free = {(0, 0, 0), (0, 1, 0)}
    no_AA = {(0, 0, 1), (0, 1, 0), (1, 1, 0)}
    R = ((3, 1), (1, 3))
    S = ((9, 1), (3, 3))
    # The two positive modes are A/16 and B/32, respectively.
    A, B = kron(S, R), kron(((3, 3), (3, 3)), R)
    assert verify([0], free, (A, B)) == (inf, inf, (2,))
    assert verify([0], no_AA, (A, B)) == (1, 1, (2, 1))
    # State 1 permits B alone. Test that state as the only start and as
    # an additional start. State 2 is an optional transient B-only start.
    assert verify([1], no_AA, (A, B)) == (1, 1, (2, 1))
    assert verify([0, 1], no_AA, (A, B)) == (1, 1, (2, 1))
    forced = no_AA | {(2, 1, 0)}
    assert verify([2], forced, (A, B)) == (1, 1, (2, 1, 1))
    assert verify([0, 2], forced, (A, B)) == (1, 1, (2, 1, 1))
    assert len(basis(A)) == 4 and len(set(mass(A))) > 1
    assert all(F(x, 32) == F(3, 4) for x in mass(B))
    assert all(F(y, 16*x) == 2 for x, y in zip(mass(B), mass(mm(A, B))))
    # Section IV-B. The upper scale is squared to avoid irrational entries.
    gains = {}
    for i, j in ((0, 1), (1, 0), (1, 1)):
        X, Y = (A, B)[i], (A, B)[j]
        ratios = {F(y, x*(16, 32)[j]) for x, y in zip(mass(X), mass(mm(Y, X)))}
        assert len(ratios) == 1
        gains[i, j] = ratios.pop()
    assert gains == {(0, 1): F(3, 4), (1, 0): 2, (1, 1): F(3, 4)}
    s2 = (1, F(8, 3))
    for (i, j), g in gains.items():
        assert g >= F(3, 4) and g*g*s2[j] <= F(3, 2)*s2[i]
        assert (g*g*s2[j] == F(3, 2)*s2[i]) == (i != j)
    assert max(mass(A)) == 3*16 and gains[1, 0]*gains[0, 1] == F(3, 2)
    for k in range(1, 11):
        C = power(B, k)
        assert len(basis(C)) == 2
        marginal = lambda j: F(C[1][j]+C[3][j], mass(C)[j])
        assert marginal(1)-marginal(0) == F(1, 2**k)
    print("Positive two-bit system: unrestricted infinity, no AA 1, dimensions (2, 1).")
    print("Additional and forced B-only starts: window 1.")
    print("Cycle gains: B = 3/4, BA = 3/2 over two steps.")

    # Equalizing the two first-bit fitness values keeps the declared wiring.
    assert verify([0], no_AA, (kron(R, R), B)) == (0, 0, (1, 1))
    assert verify([2], forced, (kron(R, R), B)) == (0, 0, (1, 1, 1))
    print("Equal weights with unchanged wiring: numerical window zero.")

    # R and S each have denominator 4 in the exit example.
    exit_graph = {(0, 0, 0), (0, 1, 1), (1, 0, 1)}
    assert verify([0], exit_graph, (R, S)) == (inf, 0, (2, 1))
    for k in range(11):
        gain = mass(mm(S, power(R, k)))
        assert F(gain[0]-gain[1], 4**(k+1)) == F(2, 2**k)
    print("One-way exit: full infinity, cycle zero, gain gap 2^(1-k).")

    # Section IV-A. Every prefix has form a^k b^(T-k). Keep denominators.
    D, E = ((2, 0), (0, 1)), ((1, 0), (0, 2))
    switch_once = {(0, 0, 0), (0, 1, 1), (1, 1, 1)}
    assert verify([0], switch_once, (D, E))[:2] == (inf, inf)
    for T in range(21):
        norms = []
        for k in range(T+1):
            P = mm(power(E, T-k), power(D, k))
            norms.append(F(max(mass(P)), 2**T))
            assert norms[-1] == F(1, 2**min(k, T-k))
        assert min(norms) == F(1, 2**(T//2))
    print("Diagonal prefixes through length 20 and both history scales passed.")

    # From the only listed start, 0, a rank-one prefix hides all differences.
    # Starting a window at state 1 gives an invertible, nonconstant loop.
    late = {(0, 0, 1), (1, 1, 1)}
    assert verify([0], late, (((1, 1), (1, 1)), S)) == (inf, inf, (1, 2))
    assert verify([0], free, (((3,),), ((7,),))) == (0, 0, (1,))
    assert verify([0], {(0, 0, 1)}, (R, S)) is None
    print("Late window start, scalar modes and empty language: passed.")


def sharp():
    # Every two-letter product except B3*A3 has rank one.
    assert [len(basis(mm(X, Y))) for X, Y in product((A3, B3), repeat=2)] == [1, 1, 2, 1]
    BA = mm(B3, A3)
    assert mass(BA) == (48, 48, 58)
    assert mass(mm(B3, BA)) == (380, 380, 460)
    assert not proportional(mass(mm(B3, BA)), mass(BA))
    for m in range(1, 6):
        # D=cI+J and K=(c+3)I-J obey KD=c(c+3)I.
        # With c=30m-3, U=D/(c+3) has the exact rational entries of
        # J/3 + (1-1/(10m))(I-J/3). Thus U^{-1}=K/c. Matrices X,Y
        # have denominator c^(m-1), and the last edge selects A or B.
        c = 30*m - 3
        D = tuple(tuple(c*int(i == j)+1 for i in range(3)) for j in range(3))
        K = tuple(tuple((c+3)*int(i == j)-1 for i in range(3)) for j in range(3))
        X = mm(A3, power(K, m-1))
        Y = mm(B3, power(K, m-1))
        assert min(map(min, X+Y)) > 0
        U = tuple(tuple(F(x, c+3) for x in row) for row in D)
        inv = tuple(tuple(F(x, c) for x in row) for row in K)
        assert mm(U, inv) == eye(3) and mass(U) == (1, 1, 1)
        assert F(c+3, c)**(m-1) < F(10, 9)
        for C, last in ((A3, X), (B3, Y)):
            transition = tuple(tuple(F(x, c**(m-1)) for x in row) for row in last)
            assert transition == mm(C, power(inv, m-1))
            for i in range(m):
                lap = mm(power(U, i), mm(transition, power(U, m-1-i)))
                assert lap == mm(power(U, i), mm(C, power(inv, i)))
                if i == 0:
                    assert lap == C
        before = mm(power(U, m-1), BA)
        assert mass(before) == (48, 48, 58)
        assert mass(mm(mm(B3, power(inv, m-1)), before)) == (380, 380, 460)
        ring = {(i, 0, i+1) for i in range(m-1)} | {(m-1, 1, 0), (m-1, 2, 0)}
        assert verify([0], ring, (D, X, Y)) == (3*m, 3*m, (3,)*m)
    print("Positive three-dimensional ring, m = 1,...,5: both windows attain 3m.")


def survey():
    # All partial deterministic binary transition tables on two named states.
    # For each of the three nonempty start sets, test six fixed matrix pairs.
    models = (
        (((1, 2), (2, 1)), ((2, 0), (0, 2))),
        (((1, 3), (2, 6)), ((2, 4), (1, 2))),
        (((9, 1), (3, 3)), ((1, 1), (1, 1))),
        (((3, 1), (1, 3)), ((9, 1), (3, 3))),
        (((0, 0, 0), (1, 0, 0), (0, 1, 2)), ((1, 1, 1),)*3),
        (A3, B3),
    )
    empty = 0
    gaps = Counter()
    for table in product((-1, 0, 1), repeat=4):
        edges = {(j//2, j % 2, q) for j, q in enumerate(table) if q >= 0}
        for starts in ((0,), (1,), (0, 1)):
            if not trim(starts, edges)[0]:
                empty += 1
                assert verify(starts, edges, models[0]) is None
                continue
            for matrices in models:
                H, K, _ = verify(starts, edges, matrices, survey=True)
                if K < H:
                    gaps[H, K] += 1
    assert gaps == {(1, 0): 40, (2, 0): 4, (3, 2): 16, (inf, 0): 4}
    print("Two-state systems with a shorter cycle window (full, cycle):",
          dict(sorted(gaps.items())))
    print("Of these, finite full window:", sum(c for (h, _), c in gaps.items() if h < inf),
          "infinite full window:", sum(c for (h, _), c in gaps.items() if h == inf))
    print(f"243 automaton/start pairs: {243-empty} nonempty, {empty} empty.")
    print(f"Exhaustive two-state systems with six fixed matrix pairs: {totals['systems']}.")

    def check_coverage(systems, lengths, retained, cyclic, gaps):
        keys = ("systems", "window lengths", "retained edge occurrences",
                "cycle edge occurrences", "strict separation")
        assert tuple(totals[key] for key in keys) == (systems, lengths, retained, cyclic, gaps)

    assert empty == 31
    check_coverage(1272, 4832, 51744, 49808, 64)
    assert full_hist == {0: 340, 1: 288, 2: 210, 3: 112, inf: 322}
    assert cyc_hist == {0: 388, 1: 248, 2: 222, 3: 96, inf: 318}
    print("Two-state full and cycle distributions:", dict(full_hist), dict(cyc_hist))

    rng = Random(260129)
    def draw(n):
        kind = rng.randrange(4)
        if kind == 0:
            return mm(tuple((rng.randrange(1, 5),) for _ in range(n)),
                      (tuple(rng.randrange(1, 5) for _ in range(n)),))
        if kind == 1:
            return tuple(tuple(1 + int(i == j) for i in range(n)) for j in range(n))
        return tuple(tuple(rng.randrange(4) + int(i == j)
                           for i in range(n)) for j in range(n))

    for n in (2, 3):
        for _ in range(120):
            while True:
                starts = rng.choice(((0,), (0, 1), (0, 2), (0, 1, 2)))
                edges = {(i, a, j) for i, a in product(range(3), range(2))
                         if (j := rng.randrange(-1, 3)) >= 0}
                if trim(starts, edges)[0]:
                    break
            verify(starts, edges, (draw(n), draw(n)), survey=True)
    print("Seeded three-state systems: 240.")
    print("Full windows:", dict(sorted(full_hist.items())))
    print("Cycle windows:", dict(sorted(cyc_hist.items())))
    print("Totals:", dict(sorted(totals.items())))
    assert sum(full_hist.values()) == sum(cyc_hist.values()) == totals["systems"]
    check_coverage(1512, 6296, 136161, 130614, 74)
    assert full_hist == {0: 379, 1: 310, 2: 220, 3: 118, inf: 485}
    assert cyc_hist == {0: 433, 1: 271, 2: 227, 3: 102, inf: 479}
    # The cycle window never exceeds the full window.
    assert full_hist[inf] - cyc_hist[inf] == 6
    print("Finite cycle window with infinite full window:", full_hist[inf] - cyc_hist[inf])


if __name__ == '__main__':
    examples()
    sharp()
    survey()
    print("All exact checks passed.")
