"""Independent ancestral-moralization check for the displayed selection motif."""

from collections import defaultdict
from itertools import combinations


def unfold(n, length, joint):
    parents = {}
    observed = set()
    for t in range(length + 1):
        for i in range(n):
            parents[t, i] = {(t - 1, i - 1)} if t and i else set()
        if t < length:
            scopes = ((n - 2, n - 1),) if joint else ((n - 2,), (n - 1,))
            for k, scope in enumerate(scopes):
                y = (t, "Y", k)
                parents[y] = {(t, i) for i in scope}
                observed.add(y)
    return parents, observed


def ancestors(parents, vertices):
    seen = set(vertices)
    queue = list(seen)
    while queue:
        new = parents[queue.pop()] - seen
        queue.extend(new)
        seen |= new
    return seen


def separated(parents, observed, initial, targets):
    ancestral = ancestors(parents, initial | targets | observed)
    undirected = defaultdict(set)
    for child in ancestral:
        for u, v in combinations(parents[child] | {child}, 2):
            undirected[u].add(v)
            undirected[v].add(u)
    reached = set(initial)
    queue = list(reached)
    while queue:
        new = undirected[queue.pop()] - observed - reached
        queue.extend(new)
        reached |= new
    return not (targets & reached)


n = 2
t = 1
parents, observed = unfold(n, 3, True)
region = [ancestors(parents, parents[(u, "Y", 0)]) for u in (1, 2)]
assert region == [{(0, 0), (1, 1), (1, 0)}, {(1, 0), (2, 1), (2, 0)}]
assert region[0] & region[1] == {(1, 0)}
path = [(0, 0), (1, 1), (1, "Y", 0), (1, 0), (2, 1), (2, "Y", 0), (2, 0), (3, 1)]
assert len(set(path)) == len(path)
for u, v in zip(path, path[1:]):
    assert u in parents[v] or v in parents[u]
colliders = {v for u, v, w in zip(path, path[1:], path[2:]) if u in parents[v] and w in parents[v]}
assert colliders == {(1, "Y", 0), (2, "Y", 0)}
assert set(path) & observed == colliders
print("Two joint leaves: exactly one shared state ancestor; both colliders observed.")
for n in (2, 4, 6, 8, 10, 12):
    for joint in (False, True):
        for length in range(n + 3):
            parents, observed = unfold(n, length, joint)
            initial = {(0, i) for i in range(n)}
            for targets in [{(length, i) for i in range(n)}, {(length, n - 1), (length, n - 2)}]:
                assert separated(parents, observed, initial, targets) == (not joint and length >= n)
print("Direct separation checks: both outputs at 120 structure/length combinations.")
