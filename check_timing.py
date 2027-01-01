"""Exact periodic timing checks. Run python3 -B check_timing.py (Python 3.10+).

A length-L vertex is the history immediately before the next symbol.
Edge keys are tuples of length L+1. All tested positive tables are realizable:
on symbol a, send the mass at x to the suffix of xa, scaled by g(xa).
This is a nonnegative matrix model with positive column sums. It forgets the
starting vertex in L steps. No logarithms or numerical tolerances are used.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so the assertions execute.")


def words(m, length):
    return tuple(product(range(m), repeat=length))


def counts(w, width):
    """Count one cyclic traversal, including words shorter than width."""
    assert w and width >= 1
    v = w * (1 + (width - 2 + len(w)) // len(w))
    return Counter(v[i:i+width] for i in range(len(w)))


def gain(g, multiplicities):
    return prod(g[e]**n for e, n in multiplicities.items())


def degrees(E):
    out, inc = Counter(), Counter()
    for e, k in E.items():
        assert isinstance(k, int) and k >= 0
        out[e[:-1]] += k
        inc[e[1:]] += k
    assert out == inc
    return out


def circuits(m, L):
    """Simple cycles up to rotation, specified by the smallest vertex first."""
    def walk(first, x, seen, edges):
        for a in range(m):
            e = x + (a,)
            y = e[1:]
            if y == first:
                yield edges + (e,)
            elif y > first and y not in seen:
                yield from walk(first, y, seen | {y}, edges + (e,))
    for x in words(m, L):
        yield from walk(x, x, {x}, ())


def failing_minor(m, L, g):
    """Check all 2-by-2 products and the smaller anchored test separately."""
    assert L >= 1 and m >= 2 and set(g) == set(words(m, L+1)) and min(g.values()) > 0
    first = None
    for s in words(m, L-1):
        def rect(i, j, a, b):
            return ((i,)+s+(a,), (j,)+s+(b,), (i,)+s+(b,), (j,)+s+(a,))

        def fails(t):
            u, v, x, y = t
            return g[u]*g[v] != g[x]*g[y]

        anchored = any(fails(rect(0, i, 0, a)) for i, a in product(range(1, m), repeat=2))
        failed = [t for (i,j), (a,b) in product(combinations(range(m), 2), repeat=2)
                  if fails(t := rect(i, j, a, b))]
        assert anchored == bool(failed)
        if failed and first is None:
            first = failed[0]
    return first


def spell(E, loop):
    """Euler traversal with all copies of one self-loop placed consecutively."""
    assert loop[:-1] == loop[1:] and E[loop] > 0
    out = defaultdict(list)
    for e, k in E.items():
        if e != loop:
            out[e[:-1]].extend([e[-1]]*k)
    q = loop[1:]
    stack, labels = [q], []
    while stack:
        v = stack[-1]
        if out[v]:
            stack.append(v[1:] + (out[v].pop(),))
        else:
            y = stack.pop()
            if stack:
                labels.append(y[-1])
    assert not any(out.values())
    w = (loop[-1],)*E[loop] + tuple(reversed(labels))
    assert len(w) == sum(E.values())
    assert counts(w, len(loop)) == E
    assert counts(w, len(q)) == degrees(E)
    # Independent primitive-word test using an internal occurrence in ww.
    b = bytes(w)
    assert b not in (b+b)[1:-1]
    return w


def switch_pair(g, minor):
    u, v, x, y = minor
    A = Counter({e: 2 for e in g})
    B = A.copy()
    B.update([u, v])
    B.subtract([x, y])
    assert min(B.values()) > 0 and degrees(A) == degrees(B)
    ratio = g[u]*g[v]/(g[x]*g[y])
    assert gain(g, B) == ratio*gain(g, A) and ratio != 1
    return (A, B) if ratio > 1 else (B, A)


def crossing(g, A, B, small, large):
    """Return a common integer scaling and a common cycle correction."""
    a, b = gain(g, A), gain(g, B)
    lo, hi = gain(g, small), gain(g, large)
    assert a < b and lo < 1 < hi
    if a < 1 < b:
        return A, B, 'already strict'
    below = a >= 1
    Z, c = (small, lo) if below else (large, hi)
    k = 1
    while (b/a)**k <= (1/c if below else c):
        k += 1
    j = 1
    if below:
        while a**k*c**j >= 1:
            j += 1
        assert c <= a**k*c**j < 1 < b**k*c**j
    else:
        while b**k*c**j <= 1:
            j += 1
        assert a**k*c**j < 1 < b**k*c**j <= c
    D, G = (Counter({e: k*T[e]+j*Z[e] for e in g}) for T in (A, B))
    assert degrees(D) == degrees(G)
    assert (gain(g, D), gain(g, G)) == (a**k*c**j, b**k*c**j)
    return D, G, 'add decay' if below else 'add growth'


def check_prefix(g, w, m, L, period):
    """Direct deterministic matrix action through a prefix and a traversal."""
    rows = {}
    for x in words(m, L):
        v, start = x, F(1)
        for t in range(L):
            e = v + (w[t % len(w)],)
            start *= g[e]
            v = e[1:]
        after, y = start, v
        for t in range(L, L+len(w)):
            e = y + (w[t % len(w)],)
            after *= g[e]
            y = e[1:]
        assert after == start*period and y == v
        rows[x] = v
    assert len(set(rows.values())) == 1


def verify_construction(m, L, g, stats):
    minor = failing_minor(m, L, g)
    cycles = [Counter(z) for z in circuits(m, L)]
    assert cycles
    small, large = min(cycles, key=lambda z: gain(g,z)), max(cycles, key=lambda z: gain(g,z))
    both = gain(g, small) < 1 < gain(g, large)
    stats['tables'] += 1
    if minor is None:
        stats['rank one'] += 1
        # Recover a row and column factorization with one common normalization.
        row = {x: g[x+(0,)] for x in words(m, L)}
        col = {x: g[(0,)+x]/g[(0,)+x[:-1]+(0,)] for x in words(m, L)}
        for e in g:
            assert g[e] == row[e[:-1]]*col[e[1:]]
        for z in cycles:
            assert gain(g, z) == prod((row[x]*col[x])**n for x, n in degrees(z).items())
        return
    loop = (0,)*(L+1)
    A, B = switch_pair(g, minor)
    for E in A, B:
        w = spell(E, loop)
        check_prefix(g, w, m, L, gain(g, E))
    stats['unequal pairs'] += 1
    if not both:
        stats['one-sided'] += 1
        return
    D, G, how = crossing(g, A, B, small, large)
    stats[how] += 1
    n = sum(D.values())
    d, h, b = gain(g, D), gain(g, G), g[loop]
    assert n == sum(G.values()) and d < 1 < h
    K = 1
    while not d**K * max(1, b**(n-1)) < 1 < h**K * min(1, b**(n-1)):
        K += 1
    stats['threshold max'] = max(stats['threshold max'], K*n)
    for r in range(n):
        assert d**K * b**r < 1 < h**K * b**r
        stats['residues'] += 1
    # Spell representative periods at the boundary, both sides of a
    # block rollover, and the original unpadded pair.
    for T in sorted({n, K*n, K*n+1, (K+1)*n-1, (K+1)*n, (K+2)*n+2}):
        k, r = divmod(T, n)
        U, V = (Counter({e: k*Z[e]+(r if e == loop else 0) for e in g}) for Z in (D,G))
        u, v = spell(U, loop), spell(V, loop)
        assert counts(u,L) == counts(v,L) and len(u) == len(v) == T
        assert gain(g,U) == d**k*b**r < 1 < h**k*b**r == gain(g,V)
        if T == n:
            check_prefix(g, u, m, L, gain(g, U))
            check_prefix(g, v, m, L, gain(g, V))
        stats['primitive reversals'] += 1


def dyadic_witness(E, powers, corners, cycles, sums, stats):
    """Construct a primitive strict pair in the exact base-two exponent domain.

    Each cycle sum is a signed integer. Scale the positive integral
    circulation by the smallest k strictly widening its exponent gap past
    the size of the corrective cycle, then cross zero by one integer step.
    """
    a = 2*sum(powers)
    i, j, u, v = corners
    rectangle = powers[i]+powers[j]-powers[u]-powers[v]
    b = a + rectangle
    A = Counter({e: 2 for e in E})
    B = A.copy()
    B.update((E[i], E[j]))
    B.subtract((E[u], E[v]))
    if b < a:
        a, b, A, B = b, a, B, A
    assert a < b
    if a >= 0 or b <= 0:
        eligible = [z for z, val in enumerate(sums) if (val < 0 if a >= 0 else val > 0)]
        z = min(eligible, key=lambda idx: (abs(sums[idx]), len(cycles[idx])))
        c = sums[z]
        k = abs(c)//(b-a) + 1
        j = k*(a if a >= 0 else -b)//abs(c) + 1
        Z = Counter(E[t] for t in cycles[z])
        A, B = (Counter({e:k*W[e]+j*Z[e] for e in E}) for W in (A,B))
        a, b = k*a+j*c, k*b+j*c
    assert a < 0 < b
    left, right = spell(A,E[0]), spell(B,E[0])
    width = len(E[0])
    assert len(left) == len(right) and counts(left,width-1) == counts(right,width-1)
    # Evaluate the actual cyclic words with fractions, independently of
    # integer exponent calculations on the two multiplicity vectors.
    g = dict(zip(E, (F(2)**p for p in powers)))
    assert gain(g,counts(left,width)) == F(2)**a < 1 < F(2)**b == gain(g,counts(right,width))
    stats['strict primitive constructions'] += 1
    stats['longest constructed period'] = max(stats['longest constructed period'], len(left))


def dyadic_survey(L):
    """All binary g(e) in {1/2,1,2}. Compare to exhaustive short words."""
    E = words(2, L+1)
    index = {e:i for i, e in enumerate(E)}
    groups = defaultdict(set)
    for T in range(1, 8):
        for w in words(2, T):
            profile = tuple(sorted(counts(w, L).items()))
            z = counts(w, L+1)
            groups[profile].add(tuple(z[e] for e in E))
    groups = [list(group) for group in groups.values()]
    cycles = [tuple(index[e] for e in cyc) for cyc in circuits(2, L)]
    rectangles = [(index[(0,)+s+(0,)], index[(1,)+s+(1,)],
                   index[(0,)+s+(1,)], index[(1,)+s+(0,)]) for s in words(2, L-1)]
    stats = Counter()
    for powers in product((-1, 0, 1), repeat=len(E)):
        stats['tables'] += 1
        failed = next((t for t in rectangles
                       if powers[t[0]]+powers[t[1]] != powers[t[2]]+powers[t[3]]), None)
        bad = failed is not None
        sums = [sum(powers[i] for i in cyc) for cyc in cycles]
        both = min(sums) < 0 < max(sums)
        if not bad:
            stats['rank one'] += 1
        if bad and both:
            stats['criterion permits reversal'] += 1
            dyadic_witness(E, powers, failed, cycles, sums, stats)
        unequal = strict = False
        for group in groups:
            if len(group) == 1:
                continue
            values = [sum(a*n for a,n in zip(powers, z)) for z in group]
            unequal |= min(values) < max(values)
            strict |= min(values) < 0 < max(values)
        # Strict reversals may require larger periods. Unequal gains for
        # these small L always already occur in the enumeration.
        assert bad == unequal and (not strict or bad and both)
        stats['short strict pairs exist'] += int(strict)
    assert stats['strict primitive constructions'] == stats['criterion permits reversal']
    print('All binary dyadic tables, L =', L, dict(stats))
    return stats


def prescribed_counts():
    # For L=1 over two letters both off-diagonal edge counts must equal r.
    profiles = 0
    for T in range(1, 10):
        observed = defaultdict(set)
        E = words(2,2)
        for w in words(2,T):
            z = counts(w,2)
            observed[w.count(0)].add(tuple(z[e] for e in E))
        for a in range(T+1):
            b = T-a
            valid = {(a-r, r, r, b-r) for r in range(min(a,b)+1)
                     if r or not a or not b}
            assert valid == observed[a]
            profiles += 1
    # A disconnected choice of two loops gives spurious positive growth.
    g = dict(zip(words(2,2), (F(2), F(1,2), F(1,2), F(2))))
    assert gain(g, Counter({(0,0):1, (1,1):1})) == 4
    assert {gain(g, counts(w,2)) for w in words(2,2) if sum(w) == 1} == {F(1,4)}
    assert profiles == 54
    print('Prescribed counts and connected support:', profiles, 'profiles')


def restricted():
    """All four pairs can be present even when admissibility rules out a reversal."""
    p = ((F(3,4), F(1,4)), (F(1,4), F(3,4)))
    mass = ((F(5,2), F(1,2)), (F(1,2), F(1,2)))
    g = {(i,a): sum(x*y for x,y in zip(p[i], mass[a])) for i,a in words(2,2)}
    assert list(g.values()) == [2, F(1,2), 1, F(1,2)]
    assert failing_minor(2, 1, g) is not None
    # Every cyclic run of ones has length two. The graph generates
    # concatenations of 0 and 110 (and rotations).
    tau = {(0,0):0, (0,1):1, (1,1):2, (2,0):0}
    def closed(w, q):
        state = q
        for a in w:
            state = tau.get((state, a))
        return state == q
    used = set()
    tested = 0
    for T in range(1, 13):
        by_counts = defaultdict(set)
        for w in words(2,T):
            if not any(closed(w,q) for q in range(3)):
                continue
            z = counts(w,2)
            used.update(z)
            r = w.count(1)//2
            assert w.count(1) == 2*r
            assert z[(0,1)] == z[(1,1)] == z[(1,0)] == r
            assert z[(0,0)] == w.count(0)-r
            value = gain(g,z)
            assert value == F(2)**(w.count(0)-3*r)
            by_counts[w.count(0)].add(value)
            tested += 1
        assert all(len(values) == 1 for values in by_counts.values())
    assert used == set(g)
    assert gain(g, counts((0,), 2)) == 2 and gain(g, counts((0,1,1), 2)) == F(1,4)
    assert tested == 305
    print('Restricted periodic words, through length 12:', tested)


def run():
    dyadic = [dyadic_survey(L) for L in (1,2)]
    fields = ('tables', 'rank one', 'short strict pairs exist',
              'strict primitive constructions', 'longest constructed period')
    assert [tuple(d[f] for f in fields) for d in dyadic] == [
        (81, 19, 22, 30, 19), (6561, 361, 1752, 4660, 77)]
    assert sum(d['strict primitive constructions'] for d in dyadic) == 4690
    assert sum(d['strict primitive constructions'] - d['short strict pairs exist']
               for d in dyadic) == 2916
    prescribed_counts()
    restricted()
    s = Counter()
    # Exhaustive constructive test at L=1, including exact threshold ties.
    for v in product((F(1,2), F(1), F(2)), repeat=4):
        verify_construction(2, 1, dict(zip(words(2,2), v)), s)
    # Nonminimal window, row proportionality and asymmetric rational tables.
    for m,L in [(2,2), (2,3), (3,1), (3,2)]:
        E = words(m,L+1)
        for g in ({e:F(1+e[-1]) for e in E},
                  {e:F(e[0]+1,e[-1]+1) for e in E},
                  {e:F(5,4) if e[0] == e[-1] else F(3,4) for e in E}):
            verify_construction(m, L, g, s)
    rng = Random(476431)
    for m,L,n in [(2,2,36), (2,3,10), (3,1,12), (3,2,4)]:
        for _ in range(n):
            g = {e:F(rng.choice((1,2,4)), 2) for e in words(m,L+1)}
            verify_construction(m,L,g,s)
    assert (s['tables'], s['unequal pairs'], s['one-sided']) == (155, 126, 40)
    assert (s['already strict'], s['add decay'], s['add growth']) == (6, 35, 45)
    assert s['residues'] == 3415 and s['primitive reversals'] == 498
    print('Euler constructions and threshold tests:', dict(sorted(s.items())))
    print('All timing checks passed.')


if __name__ == '__main__':
    run()
