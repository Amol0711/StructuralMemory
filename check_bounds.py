"""Cycle bounds at arbitrary history lengths in Section IV and Section S3.

All edge ratios are rational. A cycle mean is stored as (product, length).
Comparisons and tests against one do not require numerical root extraction.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import inf, prod

from check_control import MODELS, at_word, better, enumerate_cycles, extreme
from check_windows import mass, mm, parts, recursion, trim, windows
from prefix_check import check as independent_decisions

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def systems():
    # A 2 in the transition table denotes an absent edge.
    for table in product(range(3), repeat=4):
        original = {(k//2, k%2, j) for k, j in enumerate(table) if j != 2}
        for starts in ((0,), (1,), (0, 1)):
            Q, E = trim(starts, original)
            if Q:
                for i in range(1, len(MODELS)+1):
                    yield (table, starts, i), Q, E


@lru_cache(None)
def weights(pair, w, a):
    A, B, x, y = pair
    X = at_word(w, (A, B))
    # The denominator of X cancels. The next input's divisor remains.
    rows = mass(mm((A, B)[a], X)), mass(X)
    gains = [F(z, s*(x, y)[a]) for z, s in zip(*rows)]
    assert min(gains) > 0
    return min(gains), max(gains)


@lru_cache(None)
def relative_gap(pair, L):
    A, B, x, y = pair
    entries = [F(v, d) for M, d in ((A, x), (B, y)) for row in M for v in row]
    if min(entries) == 0:
        return None
    masses = [F(v, d) for M, d in ((A, x), (B, y)) for v in mass(M)]
    return (max(masses)/min(masses)-1)*(1-min(entries)/max(entries))**L


def le(u, v):
    return not better(u, v, True)


def same(u, v):
    return le(u, v) and le(v, u)


def bounds(pair, Q, E, L):
    V, arcs = windows(L, Q, E)
    g = {e: weights(pair, e[0][0], e[1]) for e in arcs}
    delta = relative_gap(pair, L)
    if delta is not None:
        assert all(hi <= (1+delta)*lo for lo, hi in g.values())
    values = [[], []]
    for cycle in enumerate_cycles(V, arcs):
        for i in (0, 1):
            values[i].append((prod(g[e][i] for e in cycle), len(cycle)))
    result = tuple((extreme(values[0], up), extreme(values[1], up))
                   for up in (False, True))
    for lo, hi in result:
        assert le(lo, hi)
        if delta is not None:
            assert le(hi, (lo[0]*(1+delta)**lo[1], lo[1]))
    return result


def decide(lo, hi):
    if hi[0] < 1:
        return True
    if lo[0] >= 1:
        return False
    return None


def survey():
    answers = independent_decisions()
    counts, collapse, lengths = Counter(), Counter(), Counter()
    tested = set()
    positive_widths = 0
    for key, Q, E in systems():
        pair = MODELS[key[2]-1]
        H = max(recursion(C, B, pair[:2])[0] for C, B in parts(Q, E))
        lengths[H] += 1
        assert (H == inf) == (key in answers)
        previous = None
        for L in range(4):
            current = bounds(pair, Q, E, L)
            for j, (lo, hi) in enumerate(current):
                if previous:
                    a, b = previous[j]
                    assert le(a, lo) and le(hi, b)
                if L >= H:
                    assert same(lo, hi)
                if H == inf:
                    decision = decide(lo, hi)
                    assert decision is None or decision == answers[key][j]
                    counts[L, j, decision] += 1
                    if L >= 2:
                        assert decision is not None
                    if L == 2:
                        collapse[j] += same(lo, hi)
                        tested.add(key)
            if H == inf and L == 2 and all(not same(lo, hi) for lo, hi in current):
                positive_widths += 1
            previous = current
    assert tested == set(answers)
    assert lengths == {0: 388, 1: 248, 2: 222, 3: 96, inf: 318}
    print("Nested bounds through length 3. Cycle window counts:", dict(lengths))
    expected = [((200, 44, 74), (0, 150, 168)),
                ((200, 100, 18), (0, 300, 18)),
                ((200, 118, 0), (0, 318, 0))]
    for L, target in enumerate(expected):
        observed = tuple(tuple(counts[L, j, answer] for answer in (True, False, None))
                         for j in (0, 1))
        assert observed == target
        print("History", L, "stabilization and uniform decay (yes, no, open):", observed)
    assert (collapse[0], collapse[1]) == (212, 0)
    print("Singleton intervals at length 2:", collapse[0], collapse[1])
    assert positive_widths == 106 == len(tested) - collapse[0]
    print("S3 systems with two positive widths at length 2:", positive_widths)
    # After Corollary 1 the labels may switch from a to b only once.
    # Every product rescales both axes, so each history cone is the orthant.
    one_way = (((2, 0), (0, 1)), ((1, 0), (0, 2)), 2, 2)
    states, edges = trim([0], {(0, 0, 0), (0, 1, 1), (1, 1, 1)})
    for L in range(5):
        for lo, hi in bounds(one_way, states, edges, L):
            assert same(lo, (F(1, 2), 1)) and same(hi, (1, 1))
    print("After Corollary 1: both intervals equal [1/2, 1] through length 4.")
    # Remark 2. The unrestricted graph has two loops.
    diagonal = (((4, 0), (0, 1)), ((1, 0), (0, 4)), 2, 2)
    for L in range(5):
        for lo, hi in bounds(diagonal, {0}, {(0, 0, 0), (0, 1, 0)}, L):
            assert same(lo, (F(1, 2), 1)) and same(hi, (2, 1))
    print("Diagonal example: both intervals equal [1/2, 2] through length 4.")


if __name__ == "__main__":
    survey()
