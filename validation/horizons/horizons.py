"""Numerical memory horizons for the 125 rational draws of Section 5.3.

Each row in draws.csv records one independent integer seed, the numerators
of its local entries over 97 and the two reported horizons. Entries follow
mode, table type (transition, then weight), local index and lexicographic
binary context. Tied draws use one value per type and all-ones indicator.
The empty context has indicator one. For the five growth queries that
reached 120 s, the four observed times list the two exact solvers in
standard Python and again under Python -O. Only an exact calculation
determines a horizon. The last field identifies the primitive orbit rows.

The three commands check the table draws and graphical pairs, solve both
horizons directly from words, and verify them independently by exact
products and modular witnesses. Omitting the command runs all three.
"""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, gcd, prod
from pathlib import Path
from random import Random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "structural"))
from models import instances
from compact_memory.solver import solve as graphical_solve

INF = "infinity"
EXCEPTION = ("chain_04_joint", "tied", 1)
PARTS = ("composition", "growth")


def require(test, context):
    if not test:
        raise ValueError(f"Failed horizon check for {context}")


def tables(s, row):
    rng = Random(int(row["seed"]))
    groups, grid = {}, {}
    for a in range(s["U"]):
        for kind, scopes, cap in [("theta", s["pa"][a], 96), ("psi", s["fac"][a], 388)]:
            for i, scope in enumerate(scopes):
                for context in product((0, 1), repeat=len(scope)):
                    cell = kind, a, i, context
                    label = (kind, all(context)) if row["tables"] == "tied" else cell
                    if label not in groups:
                        groups[label] = rng.randint(1, cap)
                    grid[cell] = groups[label]
    require(list(grid.values()) == list(map(int, row["numerators"].split())), row["seed"])
    return grid, groups


def operators(s, grid, rational=False):
    """Construct by columns. A common positive scale per action preserves all ranks."""
    states = list(product((0, 1), repeat=s["n"]))
    out = []
    unit = 1 if rational else 97
    for a in range(s["U"]):
        cols = []
        for x in states:

            def values(kind, scopes):
                for i, scope in enumerate(scopes):
                    num = grid[kind, a, i, tuple(x[j] for j in scope)]
                    yield Fraction(num, 97) if rational else num

            mass = prod(values("psi", s["fac"][a]))
            theta = tuple(values("theta", s["pa"][a]))
            col = [mass * prod(t if bit else unit - t for bit, t in zip(y, theta)) for y in states]
            require(min(col) > 0 and sum(col) == mass * unit ** s["n"], "column mass")
            if rational:
                scale = 97 ** (s["n"] + len(s["fac"][a]))
                col = [v * scale for v in col]
            cols.append(col)
        out.append(list(zip(*cols)))
    return out


def identity(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def times(row, cols):
    return tuple(sum(x * y for x, y in zip(row, c)) for c in cols)


def multiply(left, right, modulus=None):
    cols = list(zip(*right))
    result = [times(row, cols) for row in left]
    if modulus:
        return [tuple(v % modulus for v in row) for row in result]
    return result


def power(matrix, exponent, modulus):
    result = identity(len(matrix))
    while exponent:
        if exponent % 2:
            result = multiply(result, matrix, modulus)
        exponent //= 2
        if exponent:
            matrix = multiply(matrix, matrix, modulus)
    return result


def fails(rows, modulus=None):
    """A nonzero minor proves rank at least two over Q."""
    ref = next((r for r in rows if any(r)), None)
    if ref is None:
        return False
    pivot = next(i for i, x in enumerate(ref) if x)
    for row in rows:
        for x, y in zip(row, ref):
            minor = x * ref[pivot] - y * row[pivot]
            if minor % modulus if modulus else minor:
                return True
    return False


def word_horizons(mats):
    """Find a constant-mode infinity witness or the first depth passing every word."""
    n = len(mats[0])
    d = comb(n, 2)
    masses = [tuple(map(sum, zip(*a))) for a in mats]
    result = [None, None]

    def failure(m, k, p=None):
        if k == 0:
            return fails(m, p)
        total = tuple(map(sum, zip(*m)))
        if p:
            total = tuple(v % p for v in total)
        return any(fails((total, row), p) for row in multiply(masses, m, p))

    # The kernels of powers of a fixed second compound stabilize by d.
    # A nonzero residue certifies nonvanishing. A zero residue is inconclusive.
    p = 1_000_003
    for a in mats:
        if d == 0 or result == [INF, INF]:
            break
        powered = power(a, d, p)
        for k in range(2):
            if failure(powered, k, p):
                result[k] = INF
    words = [identity(n)]
    # Six is the largest finite depth under test. No conclusion is drawn
    # from exhausting this search if either component remains undecided.
    for depth in range(7):
        for k in range(2):
            if result[k] is None and not any(failure(w, k) for w in words):
                result[k] = depth
        if None not in result:
            return tuple(result)
        if depth < 6:
            words = [multiply(a, w) for w in words for a in mats]
    raise ValueError("No decision for at least one horizon")


def primitive(v):
    common = gcd(*v)
    if not common:
        return list(v)
    if next(x for x in v if x) < 0:
        common = -common
    return [x // common for x in v]


def extend(basis, row):
    """Insert a fraction-free echelon row if it increases the rank."""
    for pivot, b in sorted(basis.items()):
        if row[pivot]:
            row = primitive([b[pivot] * x - row[pivot] * y for x, y in zip(row, b)])
    if any(row):
        basis[next(i for i, v in enumerate(row) if v)] = primitive(row)
        return True
    return False


def descent(mats):
    """Exact image-space descent on small exterior spaces and the exceptional draw."""
    n = len(mats[0])
    pairs = list(combinations(range(n), 2))
    compounds = [
        [[a[i][k] * a[j][l] - a[i][l] * a[j][k] for i, j in pairs] for k, l in pairs] for a in mats
    ]

    def images(basis):
        return [times(row, cols) for row in basis.values() for cols in compounds]

    def descend(basis):
        depth = 0
        while basis:
            nxt = {}
            for row in images(basis):
                extend(nxt, row)
            if len(nxt) == len(basis):
                return INF
            require(len(nxt) < len(basis), "exterior-space inclusion")
            basis = nxt
            depth += 1
        return depth

    full = dict(enumerate(identity(len(pairs))))
    growth = {}
    for a in mats:
        mass = list(map(sum, zip(*a)))
        extend(growth, [mass[i] - mass[j] for i, j in pairs])
    # Close the growth readouts under all second compounds before descending.
    while True:
        rank = len(growth)
        for row in images(growth):
            extend(growth, row)
        if len(growth) == rank:
            break
    return descend(full), descend(growth)


def orbit(matrix, digest):
    """Recompute the first dependent growth row at constant mode zero."""
    columns = list(zip(*matrix))
    u, v = list(map(sum, columns)), [1] * len(matrix)
    basis, history = {}, []
    for k in range(21):
        row = primitive([u[i] * v[j] - u[j] * v[i] for i, j in combinations(range(len(u)), 2)])
        history.append(row)
        require(any(row) and extend(basis, row) == (k < 20), ("orbit rank", k))
        u, v = times(u, columns), times(v, columns)
    # Nonzero first dependence rules out a nilpotent cyclic restriction.
    text = json.dumps(history, separators=(",", ":"))
    require(sha256(text.encode()).hexdigest() == digest, "growth orbit")
    return len(basis)


def products(mats, h, delay):
    """Independent products for finite claims and pullbacks for infinite ones."""
    n = len(mats[0])
    masses = [tuple(map(sum, zip(*a))) for a in mats]
    if INF in h:
        # Pull back two rows over D steps. A surviving growth minor also
        # certifies nonzero full rank in the second exterior power.
        require(h[0] == INF, h)
        p = 2**31 - 1
        rows = masses if h[1] == INF else identity(n)

        def survives(a):
            cols = [[v % p for v in c] for c in zip(*a)]

            def pull(row):
                for _ in range(comb(n, 2)):
                    row = [x % p for x in times(row, cols)]
                return row

            total = pull([1] * n)
            for row in rows:
                value = pull(row)
                if any((x * total[0] - y * value[0]) % p for x, y in zip(value, total)):
                    return True
            return False

        require(any(survives(a) for a in mats), "modular witness")

    finite = [k for k in range(2) if h[k] != INF]
    if not finite:
        return
    last = max(h[k] for k in finite)
    require(0 <= last <= 6, h)
    frontier = {"": identity(n)}
    for depth in range(last + 1):
        for k in finite:
            if depth not in (h[k] - 1, h[k]):
                continue
            failed = []
            for word, matrix in frontier.items():
                cols = list(zip(*matrix))
                total = tuple(map(sum, cols))
                rows = matrix if k == 0 else (times(m, cols) for m in masses)
                if any(any(x * total[0] != y * row[0] for x, y in zip(row, total)) for row in rows):
                    failed.append(word)
            require(bool(failed) == (depth < h[k]), (PARTS[k], h[k], depth))
            if delay:
                require(h == (6, 6) and len(frontier) == 2**depth, "delay horizons")
                require(failed == (["00011", "10011"] if depth == 5 else []), "delay words")
        if depth < last:
            frontier = {
                word + str(a): multiply(m, w)
                for word, w in frontier.items()
                for a, m in enumerate(mats)
            }


def compare_exception(mats, groups):
    require(
        groups
        == {("theta", False): 94, ("theta", True): 94, ("psi", False): 235, ("psi", True): 368},
        "tied levels",
    )
    normalized = set()
    for a in mats:
        cols = list(zip(*a))
        require(len(set(map(sum, cols))) == 2, "distinct weight levels")
        for c in cols:
            normalized.add(tuple(Fraction(x, sum(c)) for x in c))
    require(len(normalized) == 1, "common transition law")


def check(mode):
    models = {x["name"]: x["structure"] for x in instances() if x["structure"]["n"] <= 4}
    roster = {
        (name, kind, draw)
        for name, s in models.items()
        for kind in ("free", "tied")
        if kind == "free" or s["n"] > 0
        for draw in range(1, 6)
    }
    require(len(models) == 13 and len(roster) == 125, "sampling plan")
    graphical = {}
    for name, s in models.items():
        g = graphical_solve(s)
        require(g["exploration"]["complete"], name)
        graphical[name] = tuple(
            INF if g[k]["status"] == "infinite" else g[k]["horizon"] for k in ("full", "growth")
        )

    counts, families = Counter(), Counter()
    mismatches, ranks = [], []
    entries = delays = descended = 0
    with (HERE / "draws.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            name = row["structure"]
            key = name, row["tables"], int(row["draw"])
            require(key in roster, key)
            roster.remove(key)
            s = models[name]
            grid, groups = tables(s, row)
            entries += len(grid)
            families[key[1]] += 1
            h = tuple(INF if row[k] == INF else int(row[k]) for k in PARTS)
            counts.update(INF if v == INF else "zero" if v == 0 else "positive_finite" for v in h)
            mats = operators(s, grid)
            if mode in ("sample", "all"):
                require(mats == operators(s, grid, rational=True), ("integer scaling", key))
                if s["n"] <= 3 or key == EXCEPTION:
                    require(descent(mats) == h, ("descent", key))
                    descended += 1
            if mode in ("words", "all"):
                require(word_horizons(mats) == h, ("words", key))
            delay = name == "delay_04_selected"
            if delay:
                delays += 1
                require(h == (6, 6), key)
            if mode in ("validation", "all"):
                products(mats, h, delay)
            if h != graphical[name]:
                mismatches.append(key)
                require(key == EXCEPTION and h == (1, 1) and graphical[name] == (INF, INF), key)
                compare_exception(mats, groups)
            if key[:2] == ("refresh_04", "free"):
                times_s = list(map(float, row["capped_growth_seconds"].split()))
                require(len(times_s) == 4 and min(times_s) >= 120 and h[1] == INF, key)
                ranks.append(orbit(mats[0], row["orbit_sha256"]))
            else:
                require(not row["capped_growth_seconds"] and not row["orbit_sha256"], key)
    require(not roster and entries == 3445 and families == {"free": 65, "tied": 60}, "coverage")
    require(counts == {"zero": 20, "positive_finite": 102, INF: 128}, counts)
    require(delays == 10 and ranks == [20] * 5 and mismatches == [EXCEPTION], "case totals")
    result = dict(
        status="passed",
        calculation=mode,
        draws=dict(families),
        entries=entries,
        numerical_horizons=sum(counts.values()),
        counts=dict(counts),
        graphical_agreements=sum(families.values()) - len(mismatches),
        exception=EXCEPTION,
        selection_delay_draws=delays,
        growth_orbit_ranks=ranks,
    )
    if mode in ("sample", "all"):
        # Three one-bit controls are outside the 125 draws.
        for m, expected in [
            ([(3, 1), (1, 3)], (INF, 0)),
            ([(4, 8), (3, 6)], (1, 1)),
            ([(3, 2), (1, 6)], (INF, INF)),
        ]:
            require(descent([m]) == word_horizons([m]) == expected, "one-bit control")
        require(descended == 46, "exterior-space sample size")
        result.update(exterior_comparisons=descended, separate_controls=3)
    if mode in ("validation", "all"):
        result.update(
            delay_failures_at_five=["00011", "10011"],
            delay_passes_at_six=64,
            witness_modulus=2**31 - 1,
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "calculation", choices=["sample", "words", "validation", "all"], nargs="?", default="all"
    )
    print(json.dumps(check(parser.parse_args().calculation), indent=2))
