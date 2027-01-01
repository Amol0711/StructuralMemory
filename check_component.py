"""Exact tests of the cyclic-count criterion inside one history component.

Use Python 3.10+ and the companion scripts. Edge multipliers are powers of two,
so log gains in base two are integers. Different automaton states with the
same history and next mode always use one common multiplier.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm
from check_windows import basis, parts, trim, windows
from check_control import enumerate_cycles
from check_timing import counts


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def kernel(rows):
    """Return an integer basis over the rationals of the common null space."""
    R = [list(map(F, row)) for row in rows]
    n = len(R[0])
    pivot = {}
    for j in range(n):
        k = len(pivot)
        h = next((i for i in range(k,len(R)) if R[i][j]), None)
        if h is None:
            continue
        R[k], R[h] = R[h], R[k]
        R[k] = [x/R[k][j] for x in R[k]]
        for i,row in enumerate(R):
            if i != k and row[j]:
                R[i] = [a-row[j]*b for a,b in zip(row,R[k])]
        pivot[j] = k
    assert len(pivot) == len(basis(tuple(rows)))
    for j in range(n):
        if j not in pivot:
            v = [-R[pivot[i]][j] if i in pivot else F(int(i==j)) for i in range(n)]
            d = lcm(*(a.denominator for a in v))
            z = tuple(int(a*d) for a in v)
            assert not any(dot(row,z) for row in rows)
            yield z


def spell(E, x, L):
    """Return cyclic label counts after reconstructing an actual Euler tour."""
    outgoing = defaultdict(list)
    for e,k in zip(E,x):
        assert k > 0
        outgoing[e[0]].extend([e]*k)
    stack = [(E[0][0],None)]
    trail = []
    while stack:
        v,e = stack[-1]
        if outgoing[v]:
            f = outgoing[v].pop()
            stack.append((f[2],f))
        else:
            stack.pop()
            if e is not None:
                trail.append(e)
    trail.reverse()
    assert len(trail) == sum(x)
    assert Counter(trail) == Counter(dict(zip(E,x)))
    w = tuple(e[1] for e in trail)
    for i,e in enumerate(trail):
        assert trail[i-1][2] == e[0]
        assert e[0][0] == tuple(w[j%len(w)] for j in range(i-L,i))
    assert Counter(e[0][0] for e in trail) == counts(w,L)
    return counts(w,L)


def run_component(V, E, L, stats):
    E = tuple(sorted(E))
    histories = {w for w,q in V}
    labels = sorted({(i[0],a) for i,a,j in E})
    D = [tuple(int(j==v)-int(i==v) for i,a,j in E) for v in V]
    P = [tuple(int(i[0]==w) for i,a,j in E) for w in histories]
    K = list(kernel(D+P))
    C = [tuple(int(e in walk) for e in E) for walk in enumerate_cycles(V,E)]
    y = tuple(map(sum,zip(*C)))
    assert min(y)>0 and not any(dot(row,y) for row in D)
    stats["components"] += 1
    stats["multiple states per history"] += len(histories)<len(V)
    # Directly reconstruct closed walks of length up to five.
    profiles = defaultdict(set)
    for v in V:
        paths = [(v,(),())]
        for _ in range(5):
            paths = [(e[2],w+(e[1],),walk+(k,)) for i,w,walk in paths
                     for k,e in enumerate(E) if i==e[0]]
            for i,w,walk in paths:
                if i==v:
                    x = tuple(walk.count(k) for k in range(len(E)))
                    profiles[tuple(sorted(counts(w,L).items()))].add(x)
    for values in product((-1,0,1),repeat=len(labels)):
        table = dict(zip(labels,values))
        g = tuple(table[i[0],a] for i,a,j in E)
        v = next((z for z in K if dot(z,g)),None)
        assert (v is None) == (len(basis(tuple(D+P+[g])))==len(E)-len(K))
        scores = [dot(g,c) for c in C]
        crosses = min(scores)<0<max(scores)
        for group in profiles.values():
            if len(group)>1:
                vals = {dot(x,g) for x in group}
                assert len(vals)==1 or v is not None
                assert not min(vals)<0<max(vals) or crosses
        stats["assignments"] += 1
        if v is None:
            stats["determined"] += 1
            continue
        k = 1+max(map(abs,v))
        x = tuple(k*a for a in y)
        z = tuple(a+b for a,b in zip(x,v))
        if dot(g,x)>dot(g,z):
            x,z = z,x
        a,b = dot(g,x),dot(g,z)
        assert a<b and spell(E,x,L)==spell(E,z,L)
        stats["unequal"] += 1
        if not crosses:
            continue
        if a>=0 or b<=0:
            c = min(scores) if a>=0 else max(scores)
            h = C[scores.index(c)]
            t = 1+abs(c)//(b-a)
            j = 1+(t*a//-c if a>=0 else -t*b//c)
            x = tuple(t*r+j*s for r,s in zip(x,h))
            z = tuple(t*r+j*s for r,s in zip(z,h))
        assert dot(x,g)<0<dot(z,g)
        assert spell(E,x,L)==spell(E,z,L)
        stats["reversal"] += 1


if __name__ == "__main__":
    stats = Counter()
    # Every two-mode partial deterministic transition table on two states,
    # with both states allowed as starts, at history length one.
    for t in product((-1,0,1), repeat=4):
        E = {(k//2,k%2,j) for k,j in enumerate(t) if j>=0}
        Q,E = trim([0,1],E)
        for V,B in parts(*windows(1,Q,E)):
            run_component(V,B,1,stats)
    assert (stats['components'], stats['assignments']) == (95, 2907)
    table_assignments = stats['assignments']
    added = []
    for E,L in [
        ({(0,0,0),(0,1,1),(1,1,2),(2,0,0)},1),
        ({(0,0,0),(0,1,1),(1,0,0)},2),
        ({(0,0,1),(1,1,0)},2),
    ]:
        old = stats.copy()
        for V,B in parts(*windows(L,*trim([0],E))):
            run_component(V,B,L,stats)
        assert stats['components'] == old['components'] + 1
        added.append(stats['assignments'] - old['assignments'])
    assert added == [81, 243, 9]
    print(f"S4 assignments: {table_assignments} from partial tables, "
          f"plus {added} from fixed runs, forbidden 11 and alternation.")
    assert stats["assignments"] == stats["determined"]+stats["unequal"]
    assert (stats["components"], stats["multiple states per history"]) == (98, 18)
    assert (stats["assignments"], stats["determined"], stats["unequal"],
            stats["reversal"]) == (3240, 1132, 2108, 976)
    print("Component tests:",dict(stats))

