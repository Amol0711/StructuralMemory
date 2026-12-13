"""Generate the 29 benchmark structures, including all nine seeded graphs."""

from graphlib import CycleError, TopologicalSorter
from hashlib import sha256
import json
import random


def fingerprint(structure):
    """Use the serialization of the inputs supplied to the benchmark."""
    text = json.dumps(structure, indent=2, sort_keys=True, allow_nan=False) + "\n"
    return sha256(text.encode()).hexdigest()


def instances():
    items = []

    def add(name, family, parents, factors):
        data = dict(n=len(parents[0]), U=len(parents), pa=parents, fac=factors)
        items.append(dict(name=name, family=family, structure=data))

    for n in (2, 4, 6, 8, 10, 12):
        parents = [[[]] + [[i - 1] for i in range(1, n)] for _ in range(2)]
        add(f"chain_{n:02}_separate", "matched_chain", parents, [[[n - 2], [n - 1]]] * 2)
        add(f"chain_{n:02}_joint", "matched_chain", parents, [[[n - 2, n - 1]]] * 2)

    parents = [[[2], [3], [1, 3], []], [[2], [3], [1], []]]
    add("delay_04_selected", "selection_delay", parents, [[[], []], [[0], []]])
    add("delay_04_selection_free", "selection_delay", parents, [[], []])

    rng = random.Random(4622026)
    for n in (4, 6, 8):
        for count, arity in ((2, 1), (3, 2), (3, 3)):
            parents, factors = [], []
            for _ in range(count):
                rows = []
                for i in range(n):
                    selected = [j for j in range(i) if rng.random() < 0.35]
                    if len(selected) > 2:
                        selected = sorted(rng.sample(selected, 2))
                    rows.append(selected)
                rows[2] = [0, 1]  # Guarantee a branch without screening outcomes.
                parents.append(rows)
                first = sorted([n - 1, *rng.sample(range(n - 1), arity - 1)])
                second = sorted(rng.sample(range(n), arity))
                factors.append([first, second])
            add(f"dag_{n:02}_u{count}_a{arity}", "branching_dag", parents, factors)

    for n in (2, 4, 8, 12):
        parents = [[[] if i == a else [i] for i in range(n)] for a in range(n)]
        factors = [[[i] for i in range(n)] for _ in range(n)]
        add(f"refresh_{n:02}", "refresh", parents, factors)
    add("zero_coordinates", "zero", [[], []], [[[]], []])
    add("cycle_outside_ancestry", "partial_precheck", [[[], [0], [2]]] * 2, [[[1]]] * 2)
    return items


def preliminary(structure):
    """Check for directed cycles in the union graph and in fitness ancestry."""
    parents = {i: set().union(*(row[i] for row in structure["pa"])) for i in range(structure["n"])}
    targets = {i for scopes in structure["fac"] for scope in scopes for i in scope}
    ancestors = set(targets)
    pending = list(targets)
    while pending:
        new = parents[pending.pop()] - ancestors
        ancestors.update(new)
        pending.extend(new)

    def decide(nodes):
        if not nodes:
            return "0"
        try:
            TopologicalSorter({i: parents[i] for i in nodes}).prepare()
        except CycleError:
            return "infinite"
        return ""  # Acyclicity leaves the query open.

    return {"full": decide(parents), "growth": decide(ancestors)}
