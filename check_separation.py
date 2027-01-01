"""Fixed-history tests for a selected process with modes using shared tables.

Run python3 check_separation.py with Python 3.10+ and assertions enabled.
There are no third-party imports. A mode is a pair (parent_masks, scope_masks).
Coordinates are numbered from zero, with bit i encoding coordinate i.

We compare four separate constructions:
* moralization of the ancestral DAG after retaining the selection leaves,
* ancestral hyperedges and their connected components,
* the forward recursion on a marked set and a symmetric pair relation,
* exact joint masses from products of integer-scaled transition matrices.

The boundary test uses independent binary starting coordinates when evaluating
covariances, even for larger alphabets. Reset tests compare ALL pure starts.
The positive tests also include the additional symbols at initialization.
No finite sample is used to infer a claim over the entire parameter space.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so the tests execute.")


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def union_bits(rows, mask):
    value = 0
    for i in indices(mask):
        value |= rows[i]
    return value


def pair_step(marked, rows, mode):
    """Boolean recursion using arbitrary-precision bit vectors."""
    parents, scopes = mode
    for scope in scopes:
        s = union_bits(rows, scope)
        if scope & marked:
            marked |= s
        for i in indices(s):
            rows[i] |= s
    active = sum(1 << i for i, p in enumerate(parents) if p & marked)
    out = []
    for i, p in enumerate(parents):
        neighbors = union_bits(rows, p)
        out.append((1 << i) | sum(1 << j for j, q in enumerate(parents)
                                   if q & neighbors))
    return active, out


def dag(n, history):
    """State vertex at (time, i) has index time*n+i. Append all leaves."""
    pred = [()] * n
    observed = []
    for t, (parents, scopes) in enumerate(history):
        offset = t*n
        pred.extend(tuple(offset+j for j in indices(p)) for p in parents)
        observed.extend(tuple(offset+j for j in indices(f)) for f in scopes)
    return pred + observed, len(pred)


def moral_roots(pred, first_leaf, y, n):
    """Root connections to y given all observations, in the moral graph.

    Take ancestors of the target, all initial vertices and all selection
    leaves. Make parents of every retained vertex a clique, then remove
    observations. Additional initial roots outside these ancestors are
    isolated. Connectivity is evaluated separately for each terminal y.
    """
    pending = [y, *range(n), *range(first_leaf, len(pred))]
    keep = set()
    while pending:
        v = pending.pop()
        if v not in keep:
            keep.add(v)
            pending.extend(pred[v])
    neighbors = {v: set() for v in keep if v < first_leaf}
    for v in keep:
        if v < first_leaf:
            for parent in pred[v]:
                neighbors[parent].add(v)
                neighbors[v].add(parent)
        for a, b in combinations(pred[v], 2):
            neighbors[a].add(b)
            neighbors[b].add(a)
    connected, pending = set(), [y]
    while pending:
        v = pending.pop()
        if v not in connected:
            connected.add(v)
            pending.extend(neighbors[v] - connected)
    return sum(1 << i for i in range(n) if i in connected)


def components(pred, first_leaf, n):
    """Construct all ancestral hyperedges, including isolated state vertices."""
    anc = []
    for v in range(first_leaf):
        anc.append({v}.union(*(anc[p] for p in pred[v])))
    labels = list(range(first_leaf))

    def root(v):
        while labels[v] != v:
            labels[v] = labels[labels[v]]
            v = labels[v]
        return v

    for parents in pred[first_leaf:]:
        edge = set().union(*(anc[p] for p in parents))
        if edge:
            x = root(edge.pop())
            for p in edge:
                labels[root(p)] = x
    final = [set(map(root, a)) for a in anc[-n:]]
    source = [root(i) for i in range(n)]
    roots = [sum(1 << i for i, c in enumerate(source) if c in col) for col in final]
    # All marked components are identified ONLY for the projected relation.
    initial = set(source)
    relation = [sum(1 << j for j, b in enumerate(final)
                    if a & b or (a & initial and b & initial)) for a in final]
    return roots, relation, [any(i < n for i in a) for a in anc[-n:]]


def mm(A, B):
    columns = tuple(zip(*B))
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in columns)
                 for row in A)


def tables(mode, sizes, configs, refresh):
    """Boundary weights 1 or 3/2, binary law P(1)=0 or 1/2.

    If refresh>0, mix EACH local transition with a uniform refresh of
    probability 1/(refresh+1). For binary coordinates refresh=15 realizes
    P(1)=1/32 or 1/2. All contexts in each class share entries, including
    repeated calls to the same mode as an update and as the final readout.
    The returned matrix is scaled by a positive constant per occurrence.
    """
    parents, scopes = mode
    weights, columns = [], []
    for x in configs:
        ones = sum(1 << i for i, v in enumerate(x) if v == 1)
        weight = prod(2+int(ones & f == f) for f in scopes)
        weights.append(weight)
        factors = []
        for p, size in zip(parents, sizes):
            yes = int(ones & p == p)
            v = (2-yes, yes)+(0,)*(size-2)
            if refresh:
                v = tuple(refresh*size*a+2 for a in v)
            factors.append(v)
        columns.append(tuple(weight * prod(row[j] for row, j in zip(factors, y))
                             for y in configs))
    scale = prod(2*a*(refresh+1) if refresh else 2 for a in sizes)
    assert all(sum(col) == scale*w for col, w in zip(columns, weights))
    if refresh:
        assert min(map(min, columns)) > 0
    return tuple(zip(*columns)), tuple(weights)


def fixed(out, totals):
    """Test all conditional ratios against one column by exact cross products."""
    return all(v*totals[0] == out[0]*m for v, m in zip(out, totals))


def check(sizes, modes, cases, counts, refresh=0):
    n = len(sizes)
    full = (1 << n)-1
    configs = tuple(product(*(range(s) for s in sizes)))
    N = len(configs)
    initial = [i for i, x in enumerate(configs) if refresh or max(x) < 2]
    starts = [[i for i in initial if configs[i][r] == 1] for r in range(n)]
    targets = [[i for i, x in enumerate(configs) if x[j] == 1] for j in range(n)]
    matrices, weights = zip(*(tables(mode, sizes, configs, refresh) for mode in modes))
    scopes = [sum(1 << j for j in range(n) if any(f & (1 << j) for f in factors))
              for _, factors in modes]
    cache = {(): (tuple(tuple(int(i == j) for i in range(N)) for j in range(N)),
                  full, [full]*n)}

    def apply(word):
        if word not in cache:
            A, marked, rel = apply(word[:-1])
            a = word[-1]
            new, rows = pair_step(marked, rel.copy(), modes[a])
            cache[word] = mm(matrices[a], A), new, rows
        return cache[word]

    for word, successors in cases:
        A, marked, rows = apply(word)
        pred, first_leaf = dag(n, [modes[a] for a in word])
        expected = [moral_roots(pred, first_leaf, y, n)
                    for y in range(first_leaf-n, first_leaf)]
        roots, pairs, directed = components(pred, first_leaf, n)
        assert roots == expected and pairs == rows, (sizes, modes, word)
        assert marked == sum(1 << j for j in range(n) if expected[j])
        total = tuple(map(sum, zip(*A)))
        assert min(total) > 0 and all(fixed(row, total) for row in A) == (marked == 0)
        z = sum(total[i] for i in initial)
        z_root = [sum(total[i] for i in active) for active in starts]

        def covariances(out, connected, tag):
            # The integer numerator is the covariance times z squared.
            z_out = sum(out[i] for i in initial)
            for r, active in enumerate(starts):
                numerator = z*sum(out[i] for i in active) - z_root[r]*z_out
                if connected & (1 << r):
                    assert numerator > 0, (sizes, modes, word, r, tag)
                    counts['strict covariances'] += 1
                else:
                    assert numerator == 0, (sizes, modes, word, r, tag)
                    counts['zero covariances'] += 1

        for j in range(n):
            out = [sum(A[y][i] for y in targets[j]) for i in range(N)]
            covariances(out, expected[j], ('coordinate', j))
            counts['root-target pairs'] += n
            counts['terminal coordinate tests'] += 1
            counts['terminal connections requiring selection'] += bool(roots[j]) and not directed[j]
        for a in successors:
            out = mm((weights[a],), A)[0]
            assert fixed(out, total) == (marked & scopes[a] == 0)
            connected = union_bits(expected, scopes[a])
            covariances(out, connected, ('growth', a))
            counts['successor tests'] += 1
            counts['next mode already in history'] += a in word
        counts['histories'] += 1
        counts['empty histories'] += not word
        counts['repeated mode histories'] += len(set(word)) < len(word)
    counts['table settings'] += 1
    return apply


def histories(length, n_modes):
    for k in range(length+1):
        for word in product(range(n_modes), repeat=k):
            yield word, range(n_modes)


def targeted():
    counts = Counter()
    # A is refreshed and C reads A. Each joint weight on (A,C) joins the
    # previous C ancestor to the refreshed A. Acyclic transitions persistently
    # transmit dependence to C. The two possible next targets differ.
    joint = (((0, 1), (3,)), ((0, 1), (1,)), ((0, 1), (2,)))
    for refresh in (0, 15):
        h = check((2, 2), joint, [((0,)*k, (0, 1, 2)) for k in range(11)],
                  counts, refresh)
        assert all(h((0,)*k)[1] == 2 for k in range(1, 11))
    # At time 2 the first bit is a collider. Its descendant in layer 3
    # is selected. Selection on the second bit alone must NOT open it.
    gates = (((1, 0), ()), ((3, 2), ()), ((1, 2), ()),
             ((0, 2), (1,)), ((0, 2), (2,)))
    for end, expected in ((3, 2), (4, 0)):
        w = (0, 1, 2, end)
        h = check((2, 2), gates, [(w, (4,))], counts)
        assert h(w)[1] == expected
    # The pair relation is not transitive. The scope {2} has a projected
    # support meeting the mark outside that scope. No mark transfers.
    overlap = (((1, 0, 0), ()), ((1, 3, 2), ()), ((0, 0, 4), (4,)))
    h = check((2, 2, 2), overlap, [((0, 1), (2,)), ((0, 1, 2), (2,))], counts)
    assert h((0, 1))[1:] == (3, [3, 7, 6]) and h((0, 1, 2))[1] == 0
    # Length two still reveals the first initial bit at coordinate 2.
    # A successor reading only coordinate 1 is already reset. A third
    # application of the chain erases all dependence.
    chain = (((0, 1, 2), (4,)), ((0, 1, 2), (2,)))
    h = check((2, 3, 2), chain, [((0,)*k, (0, 1)) for k in range(5)], counts)
    assert [h((0,)*k)[1] for k in range(5)] == [7, 6, 4, 0, 0]
    # A constraint forbidding mode 0 twice excludes the only revealing
    # successor after the first mode 0 in the following two-bit example.
    constrained = (((1, 2), (1,)), ((0, 2), ()))
    legal = [(w, (1,) if w and w[-1] == 0 else (0, 1))
             for w, _ in histories(5, 2) if (0, 0) not in zip(w, w[1:])]
    h = check((2, 2), constrained, legal, counts, refresh=15)
    assert h((0,))[1] == 3
    for w, choices in legal:
        if w:
            for a in choices:
                next_scope = 1 if a == 0 else 0
                assert h(w)[1] & next_scope == 0
    # Repeated and overlapping weight scopes with an empty scope.
    triple = (((1, 0, 3), (3, 6, 3, 0)), ((1, 4, 0), (0, 5)))
    check((2, 2, 2), triple, histories(3, 2), counts)
    return counts


def main():
    whole = Counter()
    # All 16 parent maps and four choices of a single fitness scope in
    # each of two ordered modes. The empty scope gives a constant factor.
    binary = [(P, (F,)) for P in product(range(4), repeat=2) for F in range(4)]
    for modes in product(binary, repeat=2):
        check((2, 2), modes, histories(3, 2), whole)
    assert whole['table settings'] == 4096 and whole['histories'] == 4096*15
    assert whole['successor tests'] == 2*whole['histories']
    assert whole['root-target pairs'] == 4*whole['histories']
    assert whole['terminal connections requiring selection'] > 0
    print('Exhaustive binary two-mode family:', dict(sorted(whole.items())))
    mixed = Counter()
    rng = Random(761031)
    for sizes in ((2, 2, 2), (2, 3), (3, 2)):
        n = len(sizes)
        for _ in range(32):
            modes = tuple((tuple(rng.randrange(1 << n) for i in range(n)),
                           tuple(rng.randrange(1 << n) for f in range(rng.randrange(4))))
                          for a in range(2))
            check(sizes, modes, histories(4, 2), mixed)
            check(sizes, modes, histories(4, 2), mixed, refresh=15)
    print('96 seeded systems at boundary and positive tables:', dict(sorted(mixed.items())))
    special = targeted()
    print('Additional targeted cases:', dict(sorted(special.items())))
    combined = whole+mixed+special
    # Table S2. Settings, histories, successors and reused successors.
    fields = ('table settings', 'histories', 'successor tests', 'next mode already in history')
    for data, expected in (
        (whole, (4096, 61440, 122880, 90112)),
        (mixed, (192, 5952, 11904, 9984)),
        (special, (8, 78, 162, 92)),
        (combined, (4296, 67470, 134946, 100188)),
    ):
        assert tuple(data[key] for key in fields) == expected
    assert combined['strict covariances'] and combined['zero covariances']
    assert combined['root-target pairs'] == 279910
    assert combined['terminal coordinate tests'] == 136946
    assert combined['terminal connections requiring selection'] == 3186
    print('All settings:', dict(sorted(combined.items())))
    print('All fixed-history tests passed.')


if __name__ == '__main__':
    main()
