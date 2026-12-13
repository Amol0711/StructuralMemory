"""Compute finite-horizon optima for specified and unknown initial compositions."""

from fractions import Fraction as F
from itertools import product
import json
from math import lcm, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
BITS = (0, 1)
LOW, HIGH = F(19, 40), F(51, 40)


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def legal(word, rule):
    if rule == "alternating":
        return all(x != y for x, y in zip(word, word[1:]))
    return rule == "unrestricted" or "11" not in word


def prefix(cycle, t):
    return (cycle * (1 + t // len(cycle)))[:t]


def mass_rows(matrices, horizon):
    """Prepend u to w by multiplying the mass row of w on the right by M_u."""
    modes = [[[F(x) for x in row] for row in matrix] for matrix in matrices]
    denom = lcm(*(x.denominator for m in modes for row in m for x in row))
    cols = [[tuple(int(x * denom) for x in col) for col in zip(*m)] for m in modes]
    layer = {"": (1,) * len(modes[0])}
    rows = {"": tuple(map(F, layer[""]))}
    for t in range(1, horizon + 1):
        scale = denom**t
        next_layer = {}
        for suffix, row in layer.items():
            for u, columns in enumerate(cols):
                word = str(u) + suffix
                nums = tuple(sum(x * y for x, y in zip(row, c)) for c in columns)
                next_layer[word] = nums
                rows[word] = tuple(F(x, scale) for x in nums)
        layer = next_layer
    return rows


def history_mass(word, a, c):
    """The visible pair determines the first two factors and the lag determines the rest."""

    def fitness(u, bit):
        return F(3, 2) if int(u) == bit else F(1, 4)

    if not word:
        return F(1)
    first = fitness(word[0], c)
    if len(word) == 1:
        return first
    second = (9 * fitness(word[1], a) + fitness(word[1], 1 - a)) / 10
    return first * second * prod(HIGH if u == w else LOW for u, w in zip(word[2:], word))


def verify_masses(model):
    horizon = model["max_horizon"]
    check(horizon == 12, "length range")
    rows = mass_rows(model["full_matrices"], horizon)
    visible = mass_rows(model["visible_matrices"], horizon)
    for w, row in rows.items():
        predicted = tuple(history_mass(w, a, c) for a, c in product(BITS, repeat=2))
        check(
            visible[w] == predicted and row == tuple(x for x in predicted for _ in BITS),
            f"full, projected and history masses for {w}",
        )
    laws = {
        name: tuple(F(x) / 2 for x in law for _ in BITS)
        for name, law in model["initial_visible_laws"].items()
    }
    masses = {
        p: {w: sum(x * y for x, y in zip(law, row)) for w, row in rows.items()}
        for p, law in laws.items()
    }
    check(len(rows) == 8191 and len(laws) == 3, "word and population counts")
    return rows, masses


def objectives(model, rows, masses):
    plot, robust, known = {}, {}, {}
    checked = no11 = 0
    # The analytic uniform log bound 8 log(4) uses three histories and memory two.
    exp_c_star = 4**8
    for rule, cycle in model["fixed_periodic_phases"].items():
        phases = [cycle[i:] + cycle[:i] for i in range(len(cycle))]
        check(all(legal(s * 2, rule) for s in phases), f"periodic continuations for {rule}")
        for t in range(model["max_horizon"] + 1):
            words = [w for w in rows if len(w) == t and legal(w, rule)]
            prefixes = [prefix(s, t) for s in phases]
            worst = {w: max(rows[w]) for w in words}
            robust[rule, t] = min(worst.values())
            check(robust[rule, t] == min(worst[w] for w in prefixes), "worst-case optimum")
            if rule == "no11":
                no11 += len(words)
                for w in words:
                    check(
                        (min(rows[w]) * exp_c_star) ** 3 >= (LOW**2 * HIGH) ** t
                        and max(rows[w]) <= exp_c_star * HIGH**t,
                        "uniform envelope",
                    )
            for p, values in masses.items():
                checked += len(words)
                minimum = min(values[w] for w in words)
                best = min(values[w] for w in prefixes)
                known[rule, t, p] = minimum
                check(best == minimum, "specified-composition optimum")
                plot[t, f"{rule}_{p}_optimal"] = minimum
                plot[t, f"{rule}_{p}_fixed_ratio"] = values[prefixes[0]] / minimum
                plot[t, f"{rule}_{p}_phase_ratio"] = best / minimum
    check((checked, no11, len(robust), len(known)) == (27603, 985, 39, 117), "coverage")
    return plot, robust, known, checked, no11


def check_plot(plot):
    lines = (HERE / "transients.dat").read_text(encoding="utf-8").splitlines()
    labels = lines[0].split()
    check(labels[0] == "T" and len(lines) == 14 and len(labels) == 28, "table shape")
    check(set(labels[1:]) == {label for t, label in plot}, "table series")
    for t, line in enumerate(lines[1:]):
        fields = line.split()
        check(len(fields) == len(labels) and int(fields[0]) == t, "horizon")
        for label, value in zip(labels[1:], fields[1:]):
            check(value == format(float(plot[t, label]), ".17g"), f"table value {t} {label}")


def main():
    model = json.loads((HERE.parent / "control/input.json").read_text(encoding="utf-8"))
    rows, masses = verify_masses(model)
    plot, robust, known, checked, no11 = objectives(model, rows, masses)
    check_plot(plot)

    correlated = masses["correlated"]
    pairs = ("00", "01", "10")
    check(all(max(rows[w]) == F(33, 16) for w in pairs), "two-step worst case")
    check([correlated[w] for w in pairs] == [F(69, 64), F(29, 64), F(29, 64)], "two-step masses")
    check(
        (correlated["0010"], correlated["1001"]) == (F(66861, 102400), F(10469, 102400)),
        "four-step masses",
    )
    peaks = [4, 7, 10]
    for t in peaks:
        check(correlated[prefix("100", t)] == known["no11", t, "correlated"], "optimal phase")
    for p, printed in (("uniform", "2.68"), ("correlated", "6.39"), ("anticorrelated", "1.13")):
        ratios = [plot[t, f"no11_{p}_fixed_ratio"] for t in range(13)]
        check([t for t, x in enumerate(ratios) if x == max(ratios)] == peaks, "peak horizons")
        check(f"{float(max(ratios)):.2f}" == printed, "peak value")
        if p == "correlated":
            check(max(ratios) == F(3519, 551), "correlated peak")
        else:
            check(
                all(x == 1 for t, x in enumerate(ratios) if t not in peaks), "optimal fixed phase"
            )
    first = next(
        t
        for t in range(13)
        if known["unrestricted", t, "correlated"] < known["no11", t, "correlated"]
    )
    check(first == 5, "first gain under unrestricted switching")

    # Averaging over modes gives the upper bound. The uniform initial law gives the lower bound.
    deterministic = min(max(rows[w]) for w in ("0", "1"))
    fair = [(a + b) / 2 for a, b in zip(rows["0"], rows["1"])]
    lower = min(masses["uniform"][w] for w in ("0", "1"))
    check(
        deterministic == F(3, 2) and set(fair) == {lower} and lower == F(7, 8), "one-step minimax"
    )
    print(
        json.dumps(
            dict(
                status="passed",
                binary_words=len(rows),
                full_mass_column_entries=len(rows) * 8,
                known_minima=len(known),
                robust_minima=len(robust),
                legal_word_masses=checked,
                one_step_deterministic_worst_mass=str(deterministic),
                one_step_minimum_worst_expected_mass=str(lower),
                no11_prefixes_in_uniform_envelope=no11,
                largest_correlated_fixed_phase_ratio=str(plot[4, "no11_correlated_fixed_ratio"]),
                peak_horizons=peaks,
                first_correlated_unrestricted_improvement=first,
                plot_comparisons=len(plot),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
