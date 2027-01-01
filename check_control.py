"""Exact schedules and certificates for a constrained positive switched system.

Run python3 -B check_control.py in the directory containing the check modules.
Only the standard library is used. A transition is (source, label, destination).
Matrices must be nonnegative with positive column sums, in integer or Fraction
arithmetic. Numerical scales, including per-mode constants, matter here.
"""
from collections import Counter, deque
from dataclasses import dataclass, replace
from fractions import Fraction as F
from itertools import product
from math import inf, prod, lcm
from check_windows import (A3, B3, eye, history, kron, mass, mm, parts,
                           power, recursion, trim, windows)


if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def at_word(w, matrices):
    X = eye(len(matrices[0]))
    for a in w:
        X = mm(matrices[a], X)
    return X


def normalized(matrices):
    # Only the window computation is invariant to choice of mode units.
    return [tuple(tuple(int(z*d) for z in row) for row in A)
            for A in matrices for d in [lcm(*(v.denominator for row in A for v in row))]]


def model(starts, edges, matrices, length):
    """Construct starts, interval endpoints and cyclic edges at length L."""
    Q, E = trim(starts, edges)
    if not Q:
        raise ValueError("Empty admissible language")
    V, arcs = windows(length, Q, E)
    assert len({(q, a) for q, a, r in E}) == len(E)
    assert all(min(mass(A)) > 0 and min(map(min, A)) >= 0 for A in matrices)
    # Keep the least allowed origin for each length-L starting pair.
    init = {((), q): q for q in starts if q in Q}
    for _ in range(length):
        nxt = {}
        for (w, q), s in init.items():
            for i, a, r in E:
                if i == q:
                    key = w + (a,), r
                    nxt[key] = min(s, nxt.get(key, s))
        init = nxt
    init = dict(sorted(init.items()))
    assert init and set(init) <= V
    intervals, components = {}, tuple(parts(V, arcs))
    cyclic = set().union(*(B for _, B in components))
    assert (arcs, cyclic) == history(length, starts, edges)
    # Store the vertices in history/state order and outgoing edges in label order.
    for e in sorted(arcs):
        (w, q), a, (y, r) = e
        X = at_word(w, matrices)
        Y = mm(matrices[a], X)
        assert Y == (mm(at_word(y, matrices), matrices[w[0]]) if length else matrices[a])
        ratios = [F(u, v) for u, v in zip(mass(Y), mass(X))]
        intervals[e] = min(ratios), max(ratios)
        if e in cyclic and min(ratios) != max(ratios):
            raise ValueError("A cycle edge fails to reset")
    return init, V, intervals, components


def better(x, y, upper):
    """Compare positive roots x[0]**(1/x[1]) and y[0]**(1/y[1])."""
    u, v = x[0]**y[1], y[0]**x[1]
    return u > v if upper else u < v


def extreme(seq, upper):
    seed = None
    for x in seq:
        if seed is None or better(x, seed, upper):
            seed = x
    assert seed is not None
    return seed


def karp(V, edges, g, upper):
    """Multiplicative form of Karp's value formula on a cyclic SCC."""
    n = len(V)
    dp = [{min(V): F(1)}]
    opt = max if upper else min
    for k in range(n):
        h = {}
        for e in edges:
            i, a, j = e
            if i in dp[k]:
                b = dp[k][i]*g[e][0]
                h[j] = opt(h.get(j, b), b)
        dp.append(h)
    return extreme((extreme(((t/dp[k][v], n-k) for k in range(n) if v in dp[k]),
                            not upper) for v, t in dp[n].items()), upper)


@dataclass
class Proof:
    upper: bool
    value: F        # lambda**r
    r: int
    scales: dict    # s_i**r
    start: int
    initial: tuple  # (length-L word, terminal automaton state)
    entry: tuple    # retained edges leading to the chosen phase
    cycle: tuple    # retained edges in traversal order


def solve(data, upper):
    init, V, g, components = data
    value, r = extreme((karp(U, E, g, upper) for U, E in components), upper)
    opt = max if upper else min
    s = {v: F(1) for v in V}
    for _ in range(len(V)-1):
        h = dict(s)
        for e in g:
            i, a, j = e
            h[i] = opt(h[i], s[j]*g[e][upper]**r/value)
        s = h
    tight = {e for e in g if s[e[0]]*value == s[e[2]]*g[e][upper]**r}
    # Find a simple cycle of tight edges. A transient tight edge need not
    # have a tight continuation, so restrict to a cyclic component first.
    U, E = next(parts(V, tight))
    v = min(U)
    seen, path = {}, []
    while v not in seen:
        seen[v] = len(path)
        e = min(x for x in E if x[0] == v)
        path.append(e)
        v = e[2]
    cycle = path[seen[v]:]
    # Multi-source breadth-first search uses every retained edge.
    target = {e[0] for e in cycle}
    outgoing = {v: [] for v in V}
    for e in g:
        outgoing[e[0]].append(e)
    queue = deque(init)
    parent = {v: None for v in init}
    while queue:
        v = queue.popleft()
        if v in target:
            k = next(k for k, e in enumerate(cycle) if e[0] == v)
            entry = []
            while parent[v] is not None:
                entry.append(parent[v])
                v = parent[v][0]
            return Proof(upper, value, r, s, init[v], v, tuple(reversed(entry)),
                         tuple(cycle[k:]+cycle[:k]))
        for e in outgoing[v]:
            if e[2] not in parent:
                parent[e[2]] = e
                queue.append(e[2])
    raise AssertionError("No legal entry")


def valid(P, data, starts, edges):
    """Local checks only. No cycle optimization or scale recursion."""
    init, V, g, _ = data
    if P.r < 1 or P.value <= 0 or set(P.scales) != V or min(P.scales.values()) <= 0:
        return False
    for e, pair in g.items():
        source = P.scales[e[0]]*P.value
        target = P.scales[e[2]]*pair[P.upper]**P.r
        if (target > source if P.upper else target < source):
            return False
    if P.start not in starts or P.initial not in init or not P.cycle:
        return False
    q = P.start
    for a in P.initial[0]:
        q = next((j for i, b, j in edges if i == q and b == a), None)
        if q is None:
            return False
    if q != P.initial[1] or len(P.entry)+len(P.cycle) > len(V):
        return False
    v = P.initial
    for e in P.entry+P.cycle:
        if e not in g or e[0] != v:
            return False
        v = e[2]
    if v != P.cycle[0][0] or len({e[0] for e in P.cycle}) != len(P.cycle):
        return False
    return (all(g[e][0] == g[e][1] for e in P.cycle)
            and prod(g[e][0] for e in P.cycle)**P.r == P.value**len(P.cycle))


def enumerate_cycles(V, g):
    """Independent simple-cycle enumeration with the smallest vertex first."""
    def visit(start, path, seen, v):
        for e in outgoing[v]:
            j = e[2]
            if j == start:
                yield path+(e,)
            elif j > start and j not in seen:
                yield from visit(start, path+(e,), seen | {j}, j)
    outgoing = {v: [e for e in g if e[0] == v] for v in V}
    for v in V:
        yield from visit(v, (), {v}, v)


def check(starts, edges, matrices, L, stats, depth=4):
    data = model(starts, edges, matrices, L)
    init, V, g, _ = data
    cycles = list(enumerate_cycles(V, g))
    assert cycles
    stats["graphs"] += 1
    stats["cycle-only"] += any(a != b for a, b in g.values())
    stats["zero memory"] += L == 0
    stats["cycles"] += len(cycles)
    # Corollary 1, one representative per labeled simple cycle up to rotation.
    for cycle in cycles:
        assert all(g[e][0] == g[e][1] for e in cycle)
        gain = prod(g[e][0] for e in cycle)
        A = at_word(tuple(e[1] for e in cycle), matrices)
        d = len(cycle)
        k = (L+d-1)//d
        v = mass(power(A, k))
        assert min(v) > 0 and mm((v,), A)[0] == tuple(gain*x for x in v)
        stats["eigenvector k="+str(k)] += 1
    b = L+len(V)-1
    rows = [x for A in matrices for x in mass(A)]
    lo, hi = map(F, (min(rows), max(rows)))
    proofs = []
    for upper in [False, True]:
        P = solve(data, upper)
        assert valid(P, data, starts, edges)
        # No shorter legal entry can reach any phase of the chosen cycle.
        target = {e[0] for e in P.cycle}
        reached = set(init)
        for _ in P.entry:
            assert reached.isdisjoint(target)
            reached |= {j for i, _, j in g if i in reached}
        assert P.cycle[0][0] in reached
        stats["certificates"] += 1
        stats["entry beyond history"] += bool(P.entry)
        # A cycle is optimal precisely when all its edges are tight.
        # Two checks test whether the reduced graph admits an entry.
        tight = {e for e in g if
                 P.scales[e[0]]*P.value == P.scales[e[2]]*g[e][upper]**P.r}
        uses_strict = not set(P.entry) <= tight
        stats["non-tight entry"] += uses_strict
        # Reachability of the chosen cycle or any enumerated optimum.
        reached = set(init)
        for _ in range(len(V)-1):
            reached |= {j for i, _, j in tight if i in reached}
        missed_chosen = reached.isdisjoint(e[0] for e in P.cycle)
        missed_all = True
        for c in cycles:
            optimal = prod(g[e][0] for e in c)**P.r == P.value**len(c)
            assert optimal == (set(c) <= tight)
            if optimal and any(e[0] in reached for e in c):
                missed_all = False
        # Independently, a tight walk with |V| edges must repeat a vertex.
        ends = set(init)
        for _ in V:
            ends = {j for i, _, j in tight if i in ends}
        assert missed_all == (not ends)
        assert missed_all <= missed_chosen <= uses_strict
        stats["chosen cycle inaccessible on tight edges"] += missed_chosen
        stats["all optimal cycles inaccessible on tight edges"] += missed_all
        assert all(1 <= x <= hi**(P.r*(len(V)-1))/P.value**(len(V)-1)
                   if upper else lo**(P.r*(len(V)-1))/P.value**(len(V)-1) <= x <= 1
                   for x in P.scales.values())
        for cycle in cycles:
            gain = prod(g[e][0] for e in cycle)
            assert not better((gain, len(cycle)), (P.value, P.r), upper)
        prefix = P.initial[0]+tuple(e[1] for e in P.entry)
        period = tuple(e[1] for e in P.cycle)
        H = at_word(prefix, matrices)
        A = at_word(period, matrices)
        d = len(period)
        G = prod(g[e][0] for e in P.cycle)
        assert mass(mm(A, H)) == tuple(G*x for x in mass(H))
        # Starting directly with the cycle labels can require a warm-up.
        v = mass(power(A, (L+d-1)//d))
        assert min(v) > 0 and mm((v,), A)[0] == tuple(G*x for x in v)
        for k in range(1, 4):
            assert mass(mm(power(A, k), H)) == tuple(G**k*x for x in mass(H))
        proofs.append(P)
    # Direct prefix enumeration in the original automaton. Compare the
    # smallest and largest pure-start outputs with the powered bounds.
    Q, E = trim(starts, edges)
    paths = [(s, eye(len(matrices[0]))) for s in set(starts) & Q]
    for t in range(depth+1):
        for v, A in paths:
            stats["prefixes"] += 1
            row = mass(A)
            assert max(row) <= min(row)*(hi/lo)**b
            for P in proofs:
                limit = (hi if P.upper else lo)**(P.r*b) * P.value**(t-b)
                assert (max(row)**P.r <= limit if P.upper else min(row)**P.r >= limit)
        paths = [(j, mm(matrices[a], X)) for v, X in paths for i, a, j in E if i == v]
    return proofs


def example():
    graphs = Counter()
    S = (0,)
    E = {(0,0,1), (0,1,2), (1,2,1), (2,3,3), (3,4,2),
         (0,5,4), (5,5,5)}  # dead branch and unreachable loop
    def diagonal(a, b):
        return ((a,0), (0,b))
    A = [diagonal(F(1,8),4), diagonal(4,F(1,8)), diagonal(F(1,2),F(1,2)),
         diagonal(2,2), diagonal(F(3,2),F(3,2)), diagonal(10,10)]
    P, R = check(S,E,A,0,graphs,12)
    assert (P.value == F(1,2)**P.r and R.value**2 == 3**R.r)
    assert tuple(e[1] for e in P.entry+P.cycle) == (0,2)
    assert tuple(e[1] for e in R.entry+R.cycle) == (1,3,4)
    assert len(P.scales) == len(R.scales) == 4
    assert (P.r, R.r) == (1, 2)
    assert [P.scales[v] for v in sorted(P.scales)] == [F(1,4),1,1,1]
    assert [R.scales[v] for v in sorted(R.scales)] == [F(64,9),1,F(4,3),1]
    assert recursion(*trim(S,E),normalized(A))[0] == 1
    data = model(S,E,A,0)
    bad = [replace(P,start=1), replace(P,entry=()), replace(P,cycle=()),
           replace(P,scales={}), replace(P,value=F(3,5)), replace(P,r=0),
           replace(P,upper=True), replace(R,cycle=R.cycle[:1]),
           replace(R,cycle=R.cycle[::-1]), replace(R,entry=P.entry),
           replace(R,scales={k:F(1) for k in R.scales}),
           replace(R,scales={k:-x for k,x in R.scales.items()})]
    assert len(bad) == 12 and all(not valid(p,data,S,E) for p in bad)
    for p in (P,R):
        print("upper" if p.upper else "lower", "lambda^r =", p.value, "r =", p.r,
              "scales^r =", [p.scales[k] for k in sorted(p.scales)],
              "entry =", [e[1] for e in p.entry], "period =", [e[1] for e in p.cycle])
    print("Rejected",len(bad),"invalid certificates.")
    # The one-way exit with no finite all-edge window.
    J = ((F(3,4),F(1,4)), (F(1,4),F(3,4)))
    U = mm(J,diagonal(3,1))
    E = {(0,0,0),(1,0,1),(0,1,1)}
    P, R = check(S,E,(J,U),0,graphs,8)
    assert P.value == R.value == 1
    assert [R.scales[k] for k in sorted(R.scales)] == [3,1]
    assert recursion(*trim(S,E),normalized((J,U)))[0] == inf
    # No AA. The B history admits only a restricted set of compositions.
    C = ((F(3,8),F(3,8)),)*2
    A = (kron(U,J),kron(C,J))
    E = {(0,0,1), (0,1,0), (1,1,0)}
    for start in [S, (1,), (0,1)]:
        P, R = check(start,E,A,1,graphs,7)
        assert P.value == F(3,4)**P.r and R.value**2 == F(3,2)**R.r
        assert [P.scales[k] for k in sorted(P.scales)] == [1,1]
        assert [x**2 for k,x in sorted(R.scales.items())] == [1,F(8,3)**R.r]
    for start, edges in [((0,), E), (S, {(0,0,1)})]:
        try:
            model(start,edges,A,0)
        except ValueError as exc:
            assert str(exc) == ("Empty admissible language" if len(edges)==1
                                else "A cycle edge fails to reset")
        else:
            raise AssertionError("Invalid input accepted")
    print("Dedicated examples:",dict(graphs))


def cascade():
    # Use the matrices rather than the lag formula as input to the solver.
    from check_cascade import M, SCALE, H, LOW
    A = [tuple(tuple(F(x, SCALE) for x in row) for row in M[str(a)]) for a in (0,1)]
    stats = Counter()
    for rule, S, E, bottom, top in [
        ("unrestricted", (0,), {(0,0,0),(0,1,0)}, (LOW,1), (H,1)),
        ("no 11", (0,), {(0,0,0),(0,1,1),(1,0,0)}, (H*LOW**2,3), (H,1)),
        ("alternation", (0,1), {(0,1,1),(1,0,0)}, (H,1), (H,1))
    ]:
        Q,B = trim(S,E)
        assert recursion(Q,B,normalized(A))[0] == 2
        assert max(recursion(U,T,normalized(A))[0] for U,T in parts(Q,B)) == 2
        proofs = check(S,E,A,2,stats,5)
        for P,(target,n) in zip(proofs,(bottom,top)):
            assert target**P.r == P.value**n
            w = P.initial[0] + tuple(e[1] for e in P.entry)
            period = tuple(e[1] for e in P.cycle)
            print(rule, "maximum" if P.upper else "minimum",
                  "prefix", "".join(map(str,w)), "repeat", "".join(map(str,period)),
                  "lambda^r =", P.value, "r =", P.r)
    print("Cascade:",dict(stats))


# Numerators and mode-specific denominators in Table S3.
MODELS = (
        (((1,2),(2,1)), ((2,0),(0,2)), 3, 2),
        (((1,3),(2,6)), ((2,4),(1,2)), 6, 5),
        (((9,1),(3,3)), ((1,1),(1,1)), 4, 3),
        (((3,1),(1,3)), ((9,1),(3,3)), 5, 5),
        (((0,0,0),(1,0,0),(0,1,2)), ((1,1,1),)*3, 2, 4),
        (A3, B3, 6, 7))


def survey():
    # Exhaust all two-state, two-mode partial automata, each nonempty set
    # of allowed starts and the following six fixed pairs of mode matrices.
    def scale(A, d):
        return tuple(tuple(F(z,d) for z in row) for row in A)
    stats = Counter()
    for t in product((-1,0,1),repeat=4):
        E = {(k//2,k%2,j) for k,j in enumerate(t) if j >= 0}
        for S in ((0,), (1,), (0,1)):
            Q, edges = trim(S,E)
            if not Q:
                stats["empty languages"] += 1
                continue
            for X,Y,x,y in MODELS:
                A = scale(X,x), scale(Y,y)
                L = max(recursion(C,B,(X,Y))[0] for C,B in parts(Q,edges))
                if L == inf:
                    stats["infinite window"] += 1
                    continue
                full = recursion(Q, edges, (X,Y))[0]
                assert L <= full
                stats["finite full gap"] += L < full < inf
                stats["infinite full gap"] += full == inf
                check(S,E,A,L,stats)
    assert stats["empty languages"] == 31
    assert stats["infinite window"] + stats["graphs"] == 212*6
    assert stats["graphs"] == 954 and stats["zero memory"] == 388
    assert stats["finite full gap"] == 60 and stats["infinite full gap"] == 4
    assert stats["certificates"] == 1908 and stats["cycles"] == 5082
    assert [stats["eigenvector k="+str(k)] for k in range(4)] == [580,3924,420,158]
    assert stats["prefixes"] == 18044 and stats["cycle-only"] == 64
    assert stats["entry beyond history"] == 178 and stats["non-tight entry"] == 41
    assert stats["chosen cycle inaccessible on tight edges"] == 33
    assert stats["all optimal cycles inaccessible on tight edges"] == 22
    print("Two-state survey:",dict(stats))


if __name__ == "__main__":
    example()
    cascade()
    survey()
    print("All control checks passed.")

