"""Reproduce the root-model profiles, delayed PLT readout and finite-word ranks.

The check reads the eight endogenous Boolean rules
from the adjacent, checksum-verified truth tables. The current action supplies
AUXINS during each update. Noise and reproductive weights are specified model
inputs. A relative singular-value threshold is used only for the full ranks.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import lcm
from pathlib import Path

import numpy as np


GENES = ("IAA", "ARF", "PLT", "SHR", "JKD", "MGP", "SCR", "WOX")
PROFILE_ORDER = ("PLT", "AUXINS", "ARF", "IAA", "SHR", "SCR", "JKD", "MGP", "WOX")
HIGH_PROFILES = {
    "QC": "111011101",
    "Vascular": "111010000",
    "CEI": "111011110",
    "CepI": "111000000",
}
BIT_ERROR = Fraction(13, 100)
FITNESS = ((Fraction(7, 10), Fraction(19, 10)), (Fraction(23, 10), Fraction(2, 5)))
RANK_THRESHOLD = 1e-10
MODEL_HASH = "89ddaf2bc5e10cc21a7d713e5e383749fd8f11a53dc45cbc6f98d18bbda58301"


def read_rules():
    """Expand each true row into one conjunction of input literals."""
    data = (
        Path(__file__).with_name("switched_root.json").read_text(encoding="utf-8").encode("utf-8")
    )
    if sha256(data).hexdigest() != MODEL_HASH:
        raise ValueError("Unexpected root truth tables")
    model = json.loads(data)
    tables = model["tables"]
    if (
        tuple(model["state_order"]) != GENES
        or set(tables) != set(GENES)
        or model["external_input"] != "AUXINS"
    ):
        raise ValueError("Unexpected state order, endogenous variables or external input")
    rules = {}
    for name, entry in tables.items():
        parents, outputs = entry["parents"], entry["outputs"]
        if (
            len(set(parents)) != len(parents)
            or set(parents) - set(GENES) - {"AUXINS"}
            or len(outputs) != 2 ** len(parents)
            or set(outputs) - {"0", "1"}
        ):
            raise ValueError(f"Invalid truth table for {name}")
        rules[name] = [
            tuple(parent if bit else "!" + parent for parent, bit in zip(parents, bits))
            for bits, value in zip(product((0, 1), repeat=len(parents)), outputs)
            if value == "1"
        ]
    return rules


def target(state, action, rules):
    values = dict(zip(GENES, state))
    values["AUXINS"] = action
    return tuple(
        int(
            any(
                all(values[t.lstrip("!")] != t.startswith("!") for t in term)
                for term in rules[gene]
            )
        )
        for gene in GENES
    )


def check_deterministic(states, actions):
    ids = {state: i for i, state in enumerate(states)}
    high = {}
    for i, state in enumerate(states):
        if actions[1][i] == state:
            bits = dict(zip(GENES, state))
            bits["AUXINS"] = 1
            high["".join(str(bits[k]) for k in PROFILE_ORDER)] = bits
    assert set(high) == set(HIGH_PROFILES.values())
    for word in product((0, 1), repeat=3):
        for state in states:
            end = state
            for a in word:
                end = actions[a][ids[end]]
            assert end[2] == word[0]
    return {
        name: {k: high[pattern][k] for k in ("PLT", "WOX", "MGP")}
        for name, pattern in HIGH_PROFILES.items()
    }


def integer_scale(dimension):
    denominators = (v.denominator for row in FITNESS for v in row)
    return lcm(*denominators) * BIT_ERROR.denominator**dimension


def weights(targets, states, action, exact):
    array = np.asarray(states)
    columns = []
    for state, destination in zip(states, targets):
        distances = np.count_nonzero(array != destination, axis=1)
        fitness = FITNESS[action][state[2]]
        if exact:
            dimension = len(state)
            factor = integer_scale(dimension)
            mass_by_distance = [
                factor * fitness * BIT_ERROR**d * (1 - BIT_ERROR) ** (dimension - d)
                for d in range(dimension + 1)
            ]
            assert all(v.denominator == 1 for v in mass_by_distance)
            columns.append([mass_by_distance[d].numerator for d in distances])
        else:
            nu = float(BIT_ERROR)
            columns.append(float(fitness) * nu**distances * (1 - nu) ** (len(state) - distances))
    return np.asarray(columns, dtype=object if exact else float).T


def matrix_words(actions, depth):
    frontier = {(): np.eye(actions[0].shape[0], dtype=actions[0].dtype)}
    for _ in range(depth):
        frontier = {
            word + (a,): matrix @ previous
            for word, previous in frontier.items()
            for a, matrix in enumerate(actions)
        }
        yield from frontier.items()


def check_noisy(states, actions):
    reduced = list(product((0, 1), repeat=3))
    full_matrices, reduced_matrices = [], []
    for a, full_targets in enumerate(actions):
        projected = {s[:3]: t[:3] for s, t in zip(states, full_targets)}
        assert all(projected[s[:3]] == t[:3] for s, t in zip(states, full_targets))
        reduced_matrices.append(weights([projected[x] for x in reduced], reduced, a, exact=True))
        full_matrices.append(weights(full_targets, states, a, exact=False))
    scale = integer_scale(3)
    for full, small in zip(full_matrices, reduced_matrices):
        marginal = full.reshape(8, 32, 256).sum(axis=1)
        repeated = np.repeat(small.astype(float) / scale, 32, axis=1)
        assert np.allclose(marginal, repeated, atol=3e-14, rtol=0)
    retention = 1 - 2 * BIT_ERROR
    quotient_counts = [0] * 4
    for word, matrix in matrix_words(reduced_matrices, 4):
        n = len(word)
        mass = matrix.sum(axis=0)
        plt_mass = matrix[[i for i, x in enumerate(reduced) if x[2]]].sum(axis=0)
        rank_one = np.all(matrix * mass[0] == matrix[:, [0]] * mass)
        assert rank_one == (n >= 3)
        quotient_counts[n - 1] += int(rank_one)
        if n == 2:
            assert Fraction(plt_mass[0], mass[0]) - Fraction(plt_mass[4], mass[4]) == retention**2
        if n >= 3:
            probability = Fraction(1, 2) + (word[-3] - Fraction(1, 2)) * retention**3
            assert all(Fraction(w, total) == probability for w, total in zip(plt_mass, mass))
    ranks = {n: set() for n in range(1, 5)}
    shr = np.asarray(states)[:, 3]
    for word, matrix in matrix_words(full_matrices, 4):
        n = len(word)
        sv = np.linalg.svd(matrix, compute_uv=False)
        ranks[n].add(int(np.sum(sv > sv[0] * RANK_THRESHOLD)))
        shr_prob = matrix[shr == 1].sum(axis=0) / matrix.sum(axis=0)
        gaps = [shr_prob[i + 16] - shr_prob[i] for i, bit in enumerate(shr) if not bit]
        assert np.allclose(gaps, float(retention**n), atol=4e-13, rtol=0)
    assert ranks[3] == {7} and ranks[4] == {6}
    return {
        "exact_rank_one_quotient_products_by_length": quotient_counts,
        "full_numerical_ranks_by_length": {k: sorted(v) for k, v in ranks.items()},
        "relative_singular_value_threshold": RANK_THRESHOLD,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rules = read_rules()
    states = list(product((0, 1), repeat=len(GENES)))
    actions = [[target(x, a, rules) for x in states] for a in (0, 1)]
    from root_pathway import rules as independent_rules

    # Compare the tabulated rules and independent equations on all 4,096 bits.
    assert all(
        tuple(actions[u][i]) == independent_rules(x, u)
        for u in (0, 1)
        for i, x in enumerate(states)
    )
    assert sha256(bytes(b for a in actions for y in a for b in y)).hexdigest() == (
        "b3d04dc3c401d792f077cef97604ff367c457d95d8491ec379b3105033338aa6"
    )
    profiles = check_deterministic(states, actions)
    output = {
        "rule_sha256": MODEL_HASH,
        "bit_error": str(BIT_ERROR),
        "fitness_by_action_and_PLT": [[str(v) for v in row] for row in FITNESS],
        "current_input_states": len(states),
        "high_auxin_profiles": profiles,
        "words_by_length_1_to_4": [2, 4, 8, 16],
        **check_noisy(states, actions),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
