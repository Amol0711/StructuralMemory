"""Exact verification of the controlled Boolean cascade.

Run python3 -B check_cascade.py with Python 3.10+ and the standard library.
Words are chronological. Each 8 x 8 update matrix is scaled by 3200.
All rate comparisons use integer powers, including checks of rounded values.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

X = tuple(product((0, 1), repeat=3))       # A,C,B
SCALE = 10 * 10 * 8 * 4
H, LOW = F(51, 40), F(19, 40)
GROW, DECAY = '000000101010101', '000101001001001'


def words(n):
    return (''.join(w) for w in product('01', repeat=n))


def entry(a, x, y):
    A, C, B = x
    u, v, b = y
    p = 4 + (2*B-1) + (A+C-1)
    return ((9 if u == a else 1) * (9 if v == A else 1) *
            (p if b else 8-p) * (6 if C == a else 1))


M = {a: tuple(tuple(entry(int(a), x, y) for x in X) for y in X) for a in '01'}
I = tuple(tuple(int(x == y) for x in X) for y in X)
projection = tuple(tuple(int(x[:2] == z) for x in X)
                   for z in product((0, 1), repeat=2))


def mm(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(sum(x*y for x, y in zip(r, c)) for c in cols) for r in A)


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [x/v[i] for x in v]
                break
            v = [x-v[i]*y for x, y in zip(v, pivots[i])]
    return len(pivots)


@lru_cache(None)
def matrix(w):
    return mm(M[w[-1]], matrix(w[:-1])) if w else I


def mass(w):
    return tuple(map(sum, zip(*matrix(w))))


def ratios(w, a):
    return tuple(F(x, SCALE*y) for x, y in zip(mass(w+a), mass(w)))


def test_boolean_rules():
    """Reconstruct the weighted kernels from the rule choices in Section VII-C."""
    for u in (0, 1):
        for col, (A, C, B) in enumerate(X):
            draws = Counter()
            for i, j, k in product((0, 1), (0, 1), range(5)):
                y = (u ^ i, A ^ j, (0, 1, B, A, C)[k])
                draws[y] += (9, 1)[i] * (9, 1)[j] * (2, 2, 2, 1, 1)[k]
            assert sum(draws.values()) == 800
            weight4 = 6 if C == u else 1
            assert all(M[str(u)][row][col] == weight4 * draws[y]
                       for row, y in enumerate(X))
    print("Independent Boolean rule draws reproduce all 128 weighted entries.")


def test_matrices():
    assert all(min(map(min, m)) > 0 for m in M.values())
    assert rank([mass(w) for w in words(2)]) == 4
    for a in '01':
        assert set(ratios('', a)) == {F(3, 2), F(1, 4)}
        assert rank(projection + mm(projection, M[a])) == 4
        for b in '01':
            assert ratios(a, b) == tuple(F(11 if str(A) == b else 3, 8)
                                         for A, C, B in X)
    # Deterministic common input versus observation at one update.
    visible = tuple(zip(ratios('', '0'), ratios('', '1')))
    assert min(max(v) for v in zip(*visible)) == F(3, 2)
    assert all((x+y)/2 == F(7, 8) for x, y in visible)
    assert tuple((x+y)/2 for x, y in zip(visible[0], visible[2])) == (F(7, 8),)*2
    count = 0
    for n in range(8):
        for w in words(n):
            A = matrix(w)
            assert rank(A) == (8 if n == 0 else 4 if n == 1 else 2)
            assert rank(mm(projection, A)) == (4 if n == 0 else 2 if n == 1 else 1)
            totals = mass(w)
            for i in range(0, 8, 2):
                assert totals[i] == totals[i+1] > 0
                delta = sum(A[j][i+1]-A[j][i] for j in range(1, 8, 2))
                assert delta * 4**n == totals[i]
            count += 1
    assert count == 255 and 4*count == 1020
    print("Products through length 7:", count, "with", 4*count, "hidden comparisons.")
    values = {}
    for w in words(3):
        g, = set(ratios(w[:2], w[-1]))
        assert g == (H if w[0] == w[-1] else LOW)
        values[w] = g
    for s in '01':
        assert (values['0'+s+'0'] * values['1'+s+'1'] -
                values['0'+s+'1'] * values['1'+s+'0']) == F(7, 5)
    return values


def test_pairs():
    # A' is parent-free, C' reads A and B' reads A,C,B. Scope is {C}.
    pa = (set(), {0}, {0, 1, 2})
    active, R = set(range(3)), set(product(range(3), repeat=2))
    states = []
    for _ in range(4):
        states.append((active, R))
        S = {j for i, j in R if i == 1}
        R = R.union(product(S, S))
        if 1 in active:
            active = active.union(S)
        active = {i for i in range(3) if active & pa[i]}
        R = {(i, j) for i, j in product(range(3), repeat=2)
             if i == j or any(pair in R for pair in product(pa[i], pa[j]))}
    assert [u for u, _ in states] == [{0, 1, 2}, {1, 2}, {2}, {2}]
    assert states[2] == states[3] and states[1][1] == states[2][1]
    assert {(i, j) for i, j in states[1][1] if i != j} == {(1, 2), (2, 1)}


def repeat(w, n):
    return (w * (1 + n//len(w)))[:n]


def blocks(w, k):
    u = repeat(w, len(w)+k-1)
    return Counter(u[i:i+k] for i in range(len(w)))


def gain(w, g):
    return prod(g[x]**k for x, k in blocks(w, 3).items())


def rounded(G, n, shown):
    # Compare G^(1/n) against the open rounding interval at the last place.
    r = F(shown)
    half = F(1, 2*10**len(shown.split('.')[1]))
    assert (r-half)**n < G < (r+half)**n


def cycle_labels(edges):
    def visit(path, w):
        for edge in edges:
            if edge[:2] != path[-1]:
                continue
            v = edge[1:]
            label = w + edge[-1]
            if v == path[0]:
                yield min(label[i:]+label[:i] for i in range(len(label)))
            elif v not in path:
                yield from visit(path+[v], label)
    return {w for v in {x[:2] for x in edges} for w in visit([v], '')}


def perron(w, g):
    # After enough complete periods, the warm-up row is a positive left
    # eigenvector of one period. Also test two entry phases at all starts.
    k = (2+len(w)-1)//len(w)
    v = mass(w*k)
    G = gain(w, g)
    assert min(v) > 0
    assert mm((v,), matrix(w))[0] == tuple(x * SCALE**len(w) * G for x in v)
    for t in (2, 3):
        initial = repeat(w, t)
        final = repeat(w, t+len(w))
        assert mass(final) == tuple(x * SCALE**len(w) * G for x in mass(initial))


def certificate(edges, g, degree, target, choose):
    # Work with exp(degree * potential) so that all comparisons are rational.
    vertices = {e[:2] for e in edges}
    factor = {e: g[e]**degree / target for e in edges}
    phi = {v: F(1) for v in vertices}
    for _ in range(len(vertices)-1):
        phi = {v: choose([F(1)] + [factor[e]*phi[e[1:]]
                                   for e in edges if e[:2] == v]) for v in vertices}
    for e in edges:
        x, y = phi[e[:2]], factor[e]*phi[e[1:]]
        assert choose(x, y) == x
    assert max(phi.values()) / min(phi.values()) <= 6**(degree*(len(vertices)-1))
    for w in cycle_labels(edges):
        if gain(w, g)**(degree//len(w)) == target:
            for e in blocks(w, 3):
                assert phi[e[:2]] == factor[e]*phi[e[1:]]


def test_cycles(g):
    both = {'01', '10'}
    rules = [('unrestricted', set(words(2)), {'0011'}, {'0', '1', '01'}, {'001', '011'}),
             ('no 11', both | {'00'}, {'001'}, {'0', '01'}, set()),
             ('alternating', both, {'01'}, {'01'}, set())]
    for rule, vertices, least, greatest, other in rules:
        edges = {e for e in g if e[:2] in vertices and e[1:] in vertices}
        cycles = cycle_labels(edges)
        assert cycles == least | greatest | other
        degree = lcm(*(len(w) for w in cycles))
        scores = {w: gain(w, g)**(degree//len(w)) for w in cycles}
        for choose, expected in [(min, least), (max, greatest)]:
            target = choose(scores.values())
            assert {w for w in cycles if scores[w] == target} == expected
            certificate(edges, g, degree, target, choose)
        for w in cycles:
            assert set(blocks(w, 2)) <= vertices
            for k in range(len(w)):
                perron(w[k:]+w[:k], g)
        print(rule, "simple cycles:", sorted(cycles), "min:", sorted(least),
              "max:", sorted(greatest))
    assert gain('0011', g) == LOW**4 and gain('01', g) == H**2
    assert gain('001', g) == H*LOW**2
    rounded(gain('001', g), 3, '0.660135')


def test_counts(g):
    classes, primitive = Counter(), Counter()
    pairs = Counter({'00': 5, '01': 5, '10': 5})
    columns = ['000', '001', '010', '100', '101']
    for w in words(15):
        if '11' in w or blocks(w, 2) != pairs:
            continue
        c = blocks(w, 3)
        r = c['001']
        assert [c[e] for e in columns] == [5-r, r, 5, r, 5-r]
        assert gain(w, g) == H**(15-2*r)*LOW**(2*r)
        classes[r] += 1
        if w not in (w+w)[1:-1]:
            primitive[r] += 1
    assert classes == {1: 15, 2: 120, 3: 180, 4: 60, 5: 3}
    assert primitive == {1: 15, 2: 120, 3: 180, 4: 60}
    for w, counts, rate in [(GROW, [4, 1, 5, 1, 4], '1.117724'),
                            (DECAY, [1, 4, 5, 4, 1], '0.753023')]:
        assert w not in (w+w)[1:-1] and blocks(w, 2) == pairs
        assert [blocks(w, 3)[e] for e in columns] == counts
        rounded(gain(w, g), 15, rate)
        perron(w, g)
    assert gain(DECAY, g) < 1 < gain(GROW, g)
    print("Cyclic pair counts (5,5,5,0):", sum(classes.values()), "words,",
          sum(primitive.values()), "primitive. Triple classes:", sorted(classes.items()))


def test_box(g):
    # Each edge is separately affine in each visible entry, so corners
    # suffice for edge bounds. Products may reuse entries. Bound the
    # products using the individual bounds, without assuming simultaneous
    # attainability of extrema on different edges.
    bounds = {e: set() for e in g}
    deviations = set()
    center = (4, 36, 4, 36, 4, 36, 60, 10, 10, 60)
    for signs in product((-1, 1), repeat=10):
        p = [F(x+y, 40) for x, y in zip(center, signs)]
        A, C, weight = p[:2], p[2:6], p[6:]
        assert all(0 < x < 1 for x in A+C) and min(weight) > 0
        assert min(abs(row[i]-row[i+1]) for row in (C, weight) for i in (0, 2)) > 0
        for e in g:
            i, j, a = map(int, e)
            pi = (1-A[i])*C[2*j] + A[i]*C[2*j+1]
            deviations.add(abs(pi - F(41 if i else 9, 50)))
            val = (1-pi)*weight[2*a] + pi*weight[2*a+1]
            bounds[e].add(val)
            assert abs(C[2*j+1]-C[2*j])*abs(weight[2*a+1]-weight[2*a]) >= F(9, 10)
    assert max(deviations) == F(9, 200)
    for e, values in bounds.items():
        assert (min(values), max(values)) == (g[e]-F(13, 160), g[e]+F(13, 160))
    for A, C in product(range(2), repeat=2):
        for s, t in product((-1, 1), repeat=2):
            b0 = F(2+A+C, 8) + F(s, 16)
            b1 = F(4+A+C, 8) + F(t, 16)
            assert 0 < b0 < b1 < 1 and b1-b0 >= F(1, 8)
    lo, hi = ({e: f(vals) for e, vals in bounds.items()} for f in (min, max))
    assert gain('0011', hi) == F(89, 160)**4
    assert gain('001', lo) > F(89, 160)**3
    assert gain('011', lo) > F(89, 160)**3
    assert gain('001', hi) < F(3, 4)**3
    for w in ('0', '1', '01'):
        assert gain(w, lo) == F(191, 160)**len(w)
    assert gain(GROW, lo) > F('1.0296')**15
    assert gain(DECAY, hi) < F('0.8432')**15
    # Figure S1. Check tight outward rounding to a grid of 10^(-6)
    # for the two bounds and nearest rounding for the nominal value.
    # These enclosure bounds need not be attained at a single corner.
    shown = (
        ('0011', '0.393750', '0.556250', '0.475000', '0.4750'),
        ('001',  '0.569881', '0.748675', '0.660135', '0.6601'),
        ('01',   '1.193750', '1.356250', '1.275000', '1.2750'),
        (DECAY,  '0.660709', '0.843146', '0.753023', '0.7530'),
        (GROW,   '1.029645', '1.204289', '1.117724', '1.1177'),
    )
    step = F(1, 10**6)
    for w, lower, upper, nominal, main in shown:
        n = len(w)
        assert F(lower)**n <= gain(w, lo) < (F(lower)+step)**n
        assert (F(upper)-step)**n < gain(w, hi) <= F(upper)**n
        rounded(gain(w, g), n, nominal)
        rounded(gain(w, g), n, main)
    print("All five Figure S1 enclosures and nominal rates passed.")
    print("All 1024 visible corners and hidden contrasts passed.",
          "Maximum edge error 13/160. Uniform matched-word bounds >1.0296 and <0.8432.")


if __name__ == '__main__':
    test_boolean_rules()
    test_pairs()
    multipliers = test_matrices()
    test_cycles(multipliers)
    test_counts(multipliers)
    test_box(multipliers)
    print("All cascade checks passed.")
