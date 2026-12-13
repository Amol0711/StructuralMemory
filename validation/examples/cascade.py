"""Independent full-state check of the worked two-step figure at the baseline."""

from fractions import Fraction as F
from itertools import product
from collections import defaultdict, deque

states = tuple(product(range(2), repeat=3))
eta, xi = F(1, 10), F(1, 10)
alpha = (F(1, 8), F(1, 8), F(1, 4))  # A,C,B


def fitness(u, x):
    return F(3, 2) if x[1] == u else F(1, 4)


def successor(u, x, y):
    refresh = 1 - eta if y[0] == u else eta
    copy = 1 - xi if y[1] == x[0] else xi
    spin = sum(coef * (2 * bit - 1) for coef, bit in zip(alpha, x))
    hidden = (1 + (2 * y[2] - 1) * spin) / 2
    return refresh * copy * hidden


def evolve(u, p):
    return [sum(successor(u, x, y) * fitness(u, x) * f for x, f in zip(states, p)) for y in states]


def pure(x):
    return [int(x == y) for y in states]


def readout(a, p):
    return sum(fitness(a, x) * z for x, z in zip(states, p)) / sum(p)


def marginal(p, i):
    return sum(z for x, z in zip(states, p) if x[i]) / sum(p)


for a in (0, 1):
    for x in states:
        assert sum(successor(a, x, y) for y in states) == 1
for w in product((0, 1), repeat=2):
    for a in (0, 1):
        expected = F(51, 40) if a == w[0] else F(19, 40)
        for x in states:
            y = evolve(w[1], evolve(w[0], pure(x)))
            assert sum(fitness(a, state) * p for state, p in zip(states, y)) == expected * sum(y)
            assert marginal(y, 1) == (F(9, 50) if w[0] == 0 else F(41, 50))
shown_edge = readout(1, evolve(0, evolve(0, pure((0, 0, 0)))))
print("After 00, next action 1 has multiplier", shown_edge, "for all eight pure starts.")
for a0, c0 in product(range(2), repeat=2):
    outs = []
    for b0 in (0, 1):
        z = evolve(0, evolve(0, pure((a0, c0, b0))))
        outs.append(marginal(z, 2))
    assert outs[1] - outs[0] == F(1, 16)
    print("A0,C0=", a0, c0, "B2 probabilities for B0=0,1:", *outs)
print("The difference between each pair of hidden-bit probabilities is", outs[1] - outs[0])
one = [readout(1, evolve(0, pure((a, 0, 0)))) for a in (0, 1)]
assert one == [F(3, 8), F(11, 8)]
print("one-step multipliers for next action 1 and opposite A0:", *one)

# d-separation from the initial layer by ancestral moralization, allowing
# an arbitrary joint root by considering the entire initial layer as source.
X = {(0, v) for v in ("A", "C", "B")}
parents = {x: set() for x in X}
for t in range(2):
    parents[t, "Y"] = {(t, "C")}
    parents[t + 1, "A"] = set()
    parents[t + 1, "C"] = {(t, "A")}
    parents[t + 1, "B"] = {(t, k) for k in ("A", "C", "B")}


def separated(end, observed):
    anc = X | {end} | observed
    pending = list(anc)
    while pending:
        pt = pending.pop()
        for pp in parents[pt] - anc:
            anc.add(pp)
            pending.append(pp)
    graph = defaultdict(set)
    for pt in anc:
        family = parents[pt] | {pt}
        for k in family:
            graph[k].update(family - {k})
    seen = set(X)
    q = deque(X)
    while q:
        v = q.popleft()
        for w in graph[v] - seen - observed:
            seen.add(w)
            q.append(w)
    return end not in seen


for t in (1, 2):
    obs = set((i, "Y") for i in range(t))
    print(
        "At",
        t,
        "steps; C_t separated:",
        separated((t, "C"), obs),
        "B_t separated:",
        separated((t, "B"), obs),
    )
    assert separated((t, "C"), obs) == (t == 2)
    assert not separated((t, "B"), obs)
