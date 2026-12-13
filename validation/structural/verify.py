"""Check the graphical horizons against the results recorded for each method.

Exact products are recalculated for the Compound cases it completed. Only
recorded times enter the timing comparison. Resource stops stay unresolved.
"""

from collections import Counter
from itertools import chain
import json
from math import gcd

from benchmark import read_benchmark, require
from compact_memory.certificate_checker import check_certificate
from compact_memory.solver import solve
from models import instances, preliminary
from reference import auto_step, canonical_int, compound2


def support_search(model):
    """Track all supports at each length until a level repeats."""
    level = {(frozenset(range(model["n"])), frozenset())}
    targets = {x for scopes in model["fac"] for scope in scopes for x in scope}
    seen, transitions = set(), {}
    horizons = {"full": "infinite", "growth": "infinite"}
    depth = 0
    while frozenset(level) not in seen:
        seen.add(frozenset(level))
        if horizons["full"] == "infinite" and all(not s[0] for s in level):
            horizons["full"] = str(depth)
        if horizons["growth"] == "infinite" and all(not s[0] & targets for s in level):
            horizons["growth"] = str(depth)
        successors = set()
        for state in level:
            if state not in transitions:
                transitions[state] = {auto_step(model, state, u) for u in range(model["U"])}
            successors.update(transitions[state])
        level = successors
        depth += 1
    return horizons, len(transitions)


class Basis:
    """Sparse fraction-free elimination for exact row spaces."""

    def __init__(self, rows):
        self.pivots = {}
        for row in rows:
            self.add(row)

    def add(self, row):
        while row:
            pivot = min(row)
            old = self.pivots.get(pivot)
            if old is None:
                self.pivots[pivot] = row
                return
            a, b = old[pivot], row[pivot]
            row = {
                k: z
                for k in row.keys() | old.keys()
                if (z := a * row.get(k, 0) - b * old.get(k, 0))
            }
            if row:
                factor = gcd(*row.values())
                if factor > 1:
                    row = {k: z // factor for k, z in row.items()}

    def __len__(self):
        return len(self.pivots)

    def images(self, matrices):
        for row in tuple(self.pivots.values()):
            for matrix in matrices:
                new = {}
                for j, x in row.items():
                    for k, y in matrix[j].items():
                        new[k] = new.get(k, 0) + x * y
                yield {k: z for k, z in new.items() if z}


def descent(space, matrices, depth):
    while space:
        next_space = Basis(space.images(matrices))
        require(len(next_space) <= len(space), "descending row spaces")
        if len(next_space) == len(space):
            return "infinite"
        space = next_space
        depth += 1
    return str(depth)


def compound_check(model, pre):
    """Construct dense second compounds and store nonzero entries for elimination."""
    answers = dict(pre)
    if all(pre.values()):
        return answers
    matrices, mass = canonical_int(model)
    compounds = []
    for matrix in matrices:
        dense, pairs = compound2(matrix)
        compounds.append([{j: x for j, x in enumerate(row) if x} for row in dense])
        del dense
    if not pre["full"]:
        space = Basis(chain.from_iterable(compounds))
        answers["full"] = descent(space, compounds, 1)
    if not pre["growth"]:
        space = Basis(
            {k: m[i] - m[j] for k, (i, j) in enumerate(pairs) if m[i] != m[j]} for m in mass
        )
        while True:
            before = len(space)
            for row in space.images(compounds):
                space.add(row)
            if len(space) == before:
                break
        answers["growth"] = descent(space, compounds, 0)
    return answers


def pair_check(model):
    result = solve(model)
    require(result["exploration"]["complete"], "pair exploration")
    answers = {}
    for q in ("full", "growth"):
        component = result[q]
        cert = component["certificate"]
        require(cert["structure"] == result["structure"] and cert["query"] == q, q)
        require(check_certificate(cert), "pair certificate")
        require(all(cert[k] == component[k] for k in ("status", "horizon")), q)
        answers[q] = str(component["horizon"]) if component["status"] == "finite" else "infinite"
    return answers, result["exploration"]["states_discovered"]


def main():
    cells, _ = read_benchmark()
    answers, refresh = {}, {}
    counts = Counter()
    for item in instances():
        name, model = item["name"], item["structure"]
        info = cells[name]
        pre = preliminary(model)
        pair, npair = pair_check(model)
        support, nsupport = support_search(model)
        require(pair == support, (name, "Pair and Support"))
        for q in ("full", "growth"):
            require(pair[q] == info["pair"][q], (name, q))
            if pre[q]:
                require(pair[q] == pre[q], (name, q, "preliminary result"))
        if "" in pre.values():
            require(str(npair) == info["pair"]["reachable_states"], name)
            require(str(nsupport) == info["antichain"]["reachable_states"], name)
        if info["exterior"]["status"] == "completed":
            require(compound_check(model, pre) == pair, (name, "Compound"))
            counts["compound"] += 1
        if item["family"] == "refresh":
            require(npair == nsupport == 2 ** model["n"], name)
            refresh[name] = npair
        if item["family"] == "matched_chain":
            separate = name.endswith("separate")
            expected = str(model["n"]) if separate else "infinite"
            require(pair["full"] == pair["growth"] == expected, name)
            require(npair == model["n"] + int(separate), name)
            counts["chains"] += 1
        if item["family"] == "branching_dag":
            require(pair["full"] == pair["growth"], name)
            counts[pair["growth"]] += 1
        answers[name] = pair

    require(counts == {"chains": 12, "2": 1, "infinite": 8, "compound": 19}, counts)
    require(len(answers) == 29 and len(refresh) == 4, "structure counts")
    for name, expected in {
        "delay_04_selection_free": ("4", "0"),
        "delay_04_selected": ("6", "6"),
        "cycle_outside_ancestry": ("infinite", "2"),
        "zero_coordinates": ("0", "0"),
    }.items():
        require((answers[name]["full"], answers[name]["growth"]) == expected, name)

    print(
        json.dumps(
            dict(
                status="passed",
                pair_certificates=2 * len(answers),
                pair_and_support=len(answers),
                compound=counts["compound"],
                refresh_states=refresh,
                horizons=answers,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
