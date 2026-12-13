"""Verify the four-coordinate delay example in Section 5.

The only inputs are the parent lists and
fitness scopes below, in the manuscript's one-based coordinate numbering.
Each binary history is tested on its own unfolded directed acyclic graph.
"""

from collections import defaultdict
from itertools import combinations, product


# For each action, row i-1 lists the transition parents of coordinate i.
PARENTS = {
    0: ((3,), (4,), (2, 4), ()),
    1: ((3,), (4,), (2,), ()),
}
# Each tuple lists the separate fitness-factor scopes of the given action.
# The selected model includes constant factors (empty scopes).
SCOPES = {
    "without selection": {0: (), 1: ()},
    "with selection": {0: ((), ()), 1: ((1,), ())},
}
COORDINATES = (1, 2, 3, 4)


def state(time, coordinate):
    return ("X", time, coordinate)


def selection_graph(history, scopes):
    """Return the DAG parent map and all observed past fitness leaves."""
    parents = {state(0, i): set() for i in COORDINATES}
    observed = set()
    for t, action in enumerate(history):
        for i, incoming in enumerate(PARENTS[action], start=1):
            parents[state(t + 1, i)] = {state(t, j) for j in incoming}
        for k, scope in enumerate(scopes[action], start=1):
            leaf = ("Y", t, k)
            observed.add(leaf)
            parents[leaf] = {state(t, i) for i in scope}
    return parents, observed


def reachable(starts, neighbors):
    """Return the nodes reachable from starts under a neighbor map."""
    seen = set(starts)
    pending = list(seen)
    while pending:
        node = pending.pop()
        for nxt in neighbors.get(node, ()):
            if nxt not in seen:
                seen.add(nxt)
                pending.append(nxt)
    return seen


def nonseparated(history, scopes):
    """Return the terminal coordinates d-connected to the initial layer."""
    parents, observed = selection_graph(history, scopes)
    roots = {state(0, i) for i in COORDINATES}
    connected = set()
    for coordinate in COORDINATES:
        terminal = state(len(history), coordinate)
        # The ancestral moral graph tests d-separation. Restrict to ancestors
        # of both endpoints and the observations, make each child and its
        # parents a clique, then remove the observed nodes. A parent's link
        # to a co-parent survives even if their common child was observed.
        ancestors = reachable(roots | observed | {terminal}, parents)
        neighbors = defaultdict(set)
        for child in ancestors:
            family = parents[child] | {child}
            for left, right in combinations(family - observed, 2):
                neighbors[left].add(right)
                neighbors[right].add(left)
        if terminal in reachable(roots, neighbors):
            connected.add(coordinate)
    return connected


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evaluate(name, scopes):
    targets = {i for factors in scopes.values() for scope in factors for i in scope}
    counts = []
    length_five_failures = {}
    for length in range(7):
        full_failures = growth_failures = 0
        for history in product(sorted(PARENTS), repeat=length):
            active = nonseparated(history, scopes)
            if length == 5 and active:
                length_five_failures[history] = active
            full_failures += bool(active)
            growth_failures += bool(active & targets)
        counts.append((full_failures, growth_failures))

    # A graphical horizon is the first length at which every history
    # separates the relevant endpoints. Separation persists at longer lengths.
    full_horizon = next(L for L, (full, growth) in enumerate(counts) if full == 0)
    growth_horizon = next(L for L, (full, growth) in enumerate(counts) if growth == 0)
    if name == "with selection":
        expected_words = {(0, 0, 0, 1, 1): {1}, (1, 0, 0, 1, 1): {1}}
        require(length_five_failures == expected_words, "Unexpected five-action witnesses")
        next_target = {i for scope in scopes[1] for i in scope}
        require(next_target == {1}, "Unexpected growth target for next action 1")
        require(counts[6] == (0, 0), "A six-action word retains a connection")
        expected = (6, 6)
    else:
        require(nonseparated((0, 0, 0), scopes) == {1}, "Unselected witness failed")
        require(counts[3] == (8, 0) and counts[4] == (0, 0), "Unselected depth check failed")
        expected = (4, 0)
    require((full_horizon, growth_horizon) == expected, "Unexpected graphical horizons")

    print(name.capitalize())
    print("  Word lengths                    ", *range(7))
    print("  Composition failures per length ", *(c for c, g in counts))
    print("  Growth failures per length      ", *(g for c, g in counts))
    print(f"  Graphical horizons (composition, growth) = ({full_horizon}, {growth_horizon})")
    if name == "with selection":
        print("  Only 00011 and 10011 retain coordinate 1, read by next action 1.")
        print("  All 64 six-action words separate the entire terminal layer.")
    else:
        print("  000 retains coordinate 1. All 16 four-action words separate the terminal layer.")


if __name__ == "__main__":
    for setting_name, fitness_scopes in SCOPES.items():
        evaluate(setting_name, fitness_scopes)
