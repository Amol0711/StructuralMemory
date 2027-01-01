"""Verify finite ranks, infinite lassos, and the directed graph formula.

Run python3 check_certificates.py in the directory containing check_wiring.py
and check_windows.py. Requires Python 3.10+ and the standard library.
Coordinates and automaton states use zero-based indices. Each event is
(source state, input, destination state). Each mode lists parents and scopes.
"""

from collections import Counter, deque
from dataclasses import dataclass, replace
from itertools import product
from math import comb, inf
from random import Random

from check_wiring import allsubsets, ancestry, graphical, matrices, step
from check_windows import parts, recursion, trim


@dataclass
class Proof:
    length: int | float
    ranks: dict | None = None
    start: int | None = None
    prefix: tuple = ()
    cycle: tuple = ()
    end: tuple = ()
    next_mode: int | None = None


def root(q, modes):
    I = frozenset(range(len(modes[0][0])))
    return q, I, frozenset(product(I, repeat=2))


def outgoing(vertex, edges, modes):
    q, U, R = vertex
    return {a: (r, *step((U, R), modes[a])) for p, a, r in edges if p == q}


def failing(vertex, edges, modes):
    q, U, _ = vertex
    return sorted(a for p, a, r in edges if p == q
                  and any(U & scope for scope in modes[a][1]))


def certify(Q, E, modes):
    """Explore the reachable product. Peel sinks in the part leading to failure."""
    starts = {root(q, modes): (q, ()) for q in sorted(Q)}
    paths = dict(starts)
    queue = deque(starts)
    successors, previous, suffix = {}, {}, {}
    while queue:
        x = queue.popleft()
        bad = failing(x, E, modes)
        if bad:
            suffix[x] = ((), bad[0])
        successors[x] = outgoing(x, E, modes)
        for a, y in sorted(successors[x].items()):
            previous.setdefault(y, []).append((x, a))
            if y not in paths:
                q, word = paths[x]
                paths[y] = q, word+(a,)
                queue.append(y)

    queue = deque(suffix)
    while queue:
        y = queue.popleft()
        for x, a in previous.get(y, []):
            if x not in suffix:
                end, b = suffix[y]
                suffix[x] = ((a,)+end, b)
                queue.append(x)
    ranks = {x: -1 for x in paths if x not in suffix}
    witness = {}
    left = set(suffix)
    while left:
        leaves = [x for x in left if left.isdisjoint(successors[x].values())]
        if not leaves:
            # Every remaining state has a successor remaining. The first
            # repeated vertex identifies the cycle, including automaton state.
            x = next(x for x in paths if x in left)
            q, prefix = paths[x]
            seen, walk = {}, ()
            while x not in seen:
                seen[x] = len(walk)
                a, x = next((a, y) for a, y in sorted(successors[x].items()) if y in left)
                walk += (a,)
            i = seen[x]
            end, b = suffix[x]
            return Proof(inf, start=q, prefix=prefix+walk[:i],
                         cycle=walk[i:], end=end, next_mode=b)
        for x in leaves:
            choices = [suffix[x]] if failing(x, E, modes) else []
            choices.extend(((a,)+witness[y][0], witness[y][1])
                           for a, y in successors[x].items() if y in witness)
            witness[x] = max(choices, key=lambda w: (len(w[0]), w))
            ranks[x] = len(witness[x][0])
            left.remove(x)
    best = max(starts, key=ranks.get)
    if ranks[best] < 0:
        return Proof(0, ranks)
    word, a = witness[best]
    return Proof(1+ranks[best], ranks, best[0], word, next_mode=a)


def valid(proof, Q, E, modes):
    """Check the supplied proof locally without constructing the product graph."""
    def follow(x, word):
        for a in word:
            if x is None:
                return None
            x = outgoing(x, E, modes).get(a)
        return x

    def endpoint(x):
        return x is not None and proof.next_mode in failing(x, E, modes)

    if proof.length == inf:
        if proof.start not in Q or not proof.cycle:
            return False
        x = follow(root(proof.start, modes), proof.prefix)
        if x is None or follow(x, proof.cycle) != x:
            return False
        return endpoint(follow(x, proof.end))

    rank = proof.ranks
    I = root(0, modes)[1]
    starts = [root(q, modes) for q in Q]
    if not Q or not rank or any(x not in rank for x in starts):
        return False
    if not isinstance(proof.length, int) or proof.length < 0:
        return False
    for x, k in rank.items():
        q, U, R = x
        if q not in Q or not isinstance(k, int) or k < -1 or not U <= I:
            return False
        if not all((i, i) in R for i in I) or not all((i, j) in R for i, j in product(U, U)):
            return False
        if any(i not in I or j not in I or (j, i) not in R for i, j in R):
            return False
        if failing(x, E, modes) and k < 0:
            return False
        for y in outgoing(x, E, modes).values():
            if y not in rank or (rank[y] >= 0 and k <= rank[y]):
                return False
    if max(rank[x] for x in starts) != proof.length-1:
        return False
    if proof.length == 0:
        return True
    return (proof.start in Q and len(proof.prefix) == proof.length-1
            and endpoint(follow(root(proof.start, modes), proof.prefix)))


def directed(Q, E, modes):
    """Number of vertices on a longest directed path, or infinity for a cycle.

    The equality with the graphical window requires at most one parent per
    state coordinate and at most one parent per selection leaf.
    """
    J = ancestry(Q, E, modes)
    adj = {(q, i): set() for q in Q for i in J[q]}
    for q, a, r in E:
        for i in J[r]:
            for j in modes[a][0][i]:
                adj[q, j].add((r, i))
    indegree = Counter(y for targets in adj.values() for y in targets)
    longest = {x: 1 for x in adj}
    queue = deque(x for x in adj if not indegree[x])
    finished = 0
    while queue:
        x = queue.popleft()
        finished += 1
        for y in adj[x]:
            longest[y] = max(longest[y], longest[x]+1)
            indegree[y] -= 1
            if not indegree[y]:
                queue.append(y)
    return max(longest.values(), default=0) if finished == len(adj) else inf


def check(Q, E, modes, stats, matrix=False):
    proof = certify(Q, E, modes)
    assert valid(proof, Q, E, modes)
    h = proof.length
    # Independent stopping criterion via entire frontiers at consecutive depths.
    assert graphical(Q, E, modes) == h
    J = ancestry(Q, E, modes)
    cap = sum(comb(2**len(J[q]), 2) for q in Q)
    assert h == inf or h <= cap
    stats['profiles'] += 1
    stats['zero' if h == 0 else 'infinite' if h == inf else 'positive finite'] += 1
    stats['unequal start ranks'] += h != inf and len({proof.ranks[root(q, modes)] for q in Q}) > 1
    stats['smaller bound'] += cap < len(Q)*comb(2**len(modes[0][0]), 2)
    simple = all(len(S) <= 1 for pa, scopes in modes for S in pa+scopes)
    value = directed(Q, E, modes)
    assert value != inf or h == inf
    if simple:
        assert value == h
        stats['unary'] += 1
    if matrix:
        sizes = (2,)*len(modes[0][0])
        X = tuple(product(*(range(n) for n in sizes)))
        A = matrices(X, sizes, modes, 0)
        actual, O = recursion(Q, E, A)
        assert actual == h
        assert all(len(O[q]) <= 2**len(J[q]) for q in Q)
        stats['boundary matrix'] += 1
    return proof


def examples():
    rejected = 0
    blank, bit = frozenset(), frozenset([0])
    refresh = ((blank,), ())
    read = ((blank,), (bit,))
    hold = ((bit,), (bit,))
    modes = refresh, read, hold
    assert trim([0], {(0, 0, 1)}) == (set(), set())
    # Drop a dead branch and an unreachable component. The sole original
    # start has rank -1, but another retained state has rank zero.
    edges = {(0, 0, 1), (1, 1, 0), (1, 0, 0), (1, 2, 2), (3, 2, 3)}
    Q, E = trim([0], edges)
    assert Q == {0, 1} and E == {(0, 0, 1), (1, 1, 0), (1, 0, 0)}
    p = check(Q, E, modes, Counter(), True)
    assert p.length == 1 and p.ranks[root(0, modes)] == -1
    assert p.ranks[root(1, modes)] == 0 and p.start == 1 and p.next_mode == 1
    missing = dict(p.ranks)
    del missing[next(v for v in missing if not v[1])]
    for broken in [replace(p, next_mode=None), replace(p, next_mode=0),
                   replace(p, next_mode=2), replace(p, start=0),
                   replace(p, length=0), replace(p, ranks=missing),
                   replace(p, ranks={**p.ranks, root(1, modes): -1})]:
        assert not valid(broken, Q, E, modes)
        rejected += 1
    Q, E = {0}, {(0, 0, 0)}
    assert check(Q, E, (refresh,), Counter(), True).length == 0
    # A two-edge cycle. One edge returns to the same marks and pairs only.
    Q, E, modes = {0, 1}, {(0, 0, 1), (1, 0, 0)}, (hold,)
    p = check(Q, E, modes, Counter(), True)
    assert p.length == inf and p.cycle == (0, 0)
    for broken in [replace(p, cycle=()), replace(p, cycle=(0,)),
                   replace(p, next_mode=None)]:
        assert not valid(broken, Q, E, modes)
        rejected += 1

    # At a single automaton state isolate a change of the pair relation
    # alone, then a change of the marked set alone. A next failure survives.
    one = frozenset([1])
    two = frozenset([2])
    modes = (((bit, blank, blank), (bit,)),
             ((bit, one, one), ()),
             ((bit | one, bit | one, one), ()),
             ((bit, two, two), ()))
    Q, E = {0}, {(0, a, 0) for a in range(4)}
    for k, (word, cycle) in enumerate([((0,), (1,)), ((0, 2), (3,))]):
        bad = Proof(inf, start=0, prefix=word, cycle=cycle, next_mode=0)
        x = root(0, modes)
        for a in word:
            x = outgoing(x, E, modes)[a]
        y = outgoing(x, E, modes)[cycle[0]]
        assert x != y and x[k+1] == y[k+1] and 0 in failing(y, E, modes)
        assert not valid(bad, Q, E, modes)
        rejected += 1
        assert valid(replace(bad, prefix=word+cycle), Q, E, modes)
    # A true lasso can require an exit to a different state for the failure.
    Q, E = {0, 1}, {(0, 0, 0), (0, 1, 1), (1, 2, 1)}
    modes = (((bit,), ()), ((bit,), ()), read)
    p = check(Q, E, modes, Counter(), True)
    assert p.length == inf and p.end == (1,) and p.next_mode == 2
    assert not valid(replace(p, end=()), Q, E, modes)
    rejected += 1
    assert check({0}, {(0, 0, 0)}, modes, Counter(), True).length == 0

    # Both graphs are acyclic, but the active selection paths persist.
    for mode, longest in [(((blank, bit), (bit | one,)), 2),
                          (((blank, bit, bit | one), (two,)), 3)]:
        Q, E = {0}, {(0, 0, 0)}
        assert directed(Q, E, (mode,)) == longest
        assert check(Q, E, (mode,), Counter(), True).length == inf
    assert rejected == 13
    print('Trimming, multiple starts, rank zero, 13 invalid proofs and both collider cases passed.')


def survey():
    stats = Counter()
    choices = allsubsets(1)
    binary = [((pa,), (scope,)) for pa, scope in product(choices, repeat=2)]
    for transitions in product((-1, 0, 1), repeat=4):
        E = {(k//2, k % 2, r) for k, r in enumerate(transitions) if r != -1}
        for init in ((0,), (1,), (0, 1)):
            Q, kept = trim(init, E)
            if Q:
                for modes in product(binary, repeat=2):
                    check(Q, kept, modes, stats, True)
    assert stats['profiles'] == 212*16
    # Two-coordinate unary modes on unrestricted, forbidden-repeat,
    # alternating and one-way automata, including repeated separate scopes.
    unary = allsubsets(2)[:3]
    scopes = ((), (unary[1],), (unary[2],), (unary[1], unary[2]))
    choices = [(p, F) for p in product(unary, repeat=2) for F in scopes]
    for E in [{(0, 0, 0), (0, 1, 0)}, {(0, 0, 1), (0, 1, 0), (1, 1, 0)},
              {(0, 0, 1), (1, 1, 0)}, {(0, 0, 0), (0, 1, 1), (1, 0, 1)}]:
        Q, kept = trim((0,), E)
        for modes in product(choices, repeat=2):
            check(Q, kept, modes, stats, True)
    assert stats['profiles'] == stats['unary'] == 8576
    exhaustive = stats
    print('Exhaustive unary models on the specified graphs:', dict(sorted(stats.items())))

    seed = 197711
    rng = Random(seed)
    component_hist = Counter()
    stats = Counter()
    for i in range(240):
        n = 2+i % 2
        choices = allsubsets(n)
        modes = tuple((tuple(rng.choices(choices, k=n)),
                       tuple(rng.choices(choices, k=rng.randrange(4)))) for _ in range(3))
        while True:
            E = {(q, a, r) for q, a in product(range(3), repeat=2)
                 if (r := rng.randrange(-1, 3)) != -1}
            Q, kept = trim((0,), E)
            if Q:
                break
        check(Q, kept, modes, stats, True)
        restrictions = list(parts(Q, kept))
        component_hist[len(restrictions)] += 1
        for V, A in restrictions:
            check(V, A, modes, stats, True)
    assert component_hist == {1: 205, 2: 28, 3: 7}
    systems = sum(component_hist.values())
    components = sum(k*v for k, v in component_hist.items())
    assert (systems, components) == (240, 282)
    assert stats['profiles'] == systems + components
    print(f"S2 certificates, three modes, seed {seed}: {systems} systems + "
          f"{components} cyclic restrictions. Systems by component count:", dict(sorted(component_hist.items())))
    totals = exhaustive + stats
    assert stats['profiles'] == 522
    assert totals['profiles'] == totals['boundary matrix'] == 9098
    assert totals['unary'] == 8595
    assert (totals['zero'], totals['positive finite'], totals['infinite']) == (1468, 2607, 5023)
    print('Certificate totals:', dict(sorted(totals.items())))
    print('Seeded models and their cyclic components:', dict(sorted(stats.items())))


if __name__ == '__main__':
    examples()
    survey()
    print('All certificate and directed graph checks passed.')

