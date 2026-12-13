"""Exact cyclic word counts and scalar growth certificates for Section 7.5.

No floating-point calculations or input files
are used. A separate calculation verifies the full population mass rows.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import groupby, product
import json
from math import comb, prod

PAIR = ("000101001001001", "000000101010101")
SIX = ("000011100011110011", "000011100110001111")
SCALE = 10**6


def check(ok, why):
    if not ok:
        raise ValueError(why)


def decimal(value):
    return f"{value // SCALE}.{value % SCALE:06d}"


def floor_root(gain, n):
    """Integer floor of 10^6 times the positive nth root of gain."""
    low, high = 0, SCALE
    target = gain.numerator * SCALE**n
    while high**n * gain.denominator <= target:
        high *= 2
    while high - low > 1:
        mid = (high + low) // 2
        if mid**n * gain.denominator <= target:
            low = mid
        else:
            high = mid
    check(F(low, SCALE) ** n <= gain < F(low + 1, SCALE) ** n, "invalid root bracket")
    return low


def nearest(gain, n):
    k = floor_root(gain, n)
    k += int(gain >= F(2 * k + 1, 2 * SCALE) ** n)
    check(F(2 * k - 1, 2 * SCALE) ** n <= gain < F(2 * k + 1, 2 * SCALE) ** n, "rounding error")
    return decimal(k)


def rates(n, m, nominal, minimum, maximum):
    """Use independent per-edge bounds, without assuming simultaneous attainment."""

    def gain(pair):
        h, ell = pair
        return h**m * ell ** (n - m)

    lo, g, hi = (gain(pair) for pair in (minimum, nominal, maximum))
    check(0 < lo <= g <= hi, "invalid block bounds")
    ceil = floor_root(hi, n)
    ceil += int(F(ceil, SCALE) ** n < hi)
    return {
        "baseline": nearest(g, n),
        "baseline_gain_exact": str(g),
        "box_outward": [decimal(floor_root(lo, n)), decimal(ceil)],
        "lag_matches": m,
    }


def count(w, k):
    s = w + w[: k - 1]
    return Counter(s[i : i + k] for i in range(len(w)))


def matches(w, lag):
    return sum(a == w[i - lag] for i, a in enumerate(w))


def rotations(w):
    return {w[i:] + w[:i] for i in range(len(w))}


def representative(w):
    return min(rotations(w))


def enumerate_words(pair, lag):
    """Filter binary masks, then check every retained word and its full orbit."""
    a, b = pair
    n = len(a)
    check(n == len(b) and a[:lag] == b[:lag], "inconsistent prefixes")
    targets = [count(a, d) for d in range(1, lag + 1)]
    target = targets[-1]
    # Every length-L word records its first bit, so this filter is lossless.
    ones = sum(v for block, v in target.items() if block[0] == "1")
    orbits = defaultdict(set)
    for mask in range(2**n):
        if mask.bit_count() != ones:
            continue
        w = format(mask, f"0{n}b")
        if count(w, lag) != target:
            continue
        check([count(w, d) for d in range(1, lag + 1)] == targets, "lower counts")
        orbits[representative(w)].add(w)
    for v, members in orbits.items():
        p = len(members)
        check(members == rotations(v), "incomplete orbit")
        check(p == min(k for k in range(1, n + 1) if v == v[k:] + v[:k]), "period")
        check(all(count(w, lag + 1) == count(v, lag + 1) for w in members), "edge counts")
    for w in pair:
        check(w in orbits.get(representative(w), ()) and len(rotations(w)) == n, "witness")
    check(count(a, lag + 1) != count(b, lag + 1), "identical edge counts")
    return orbits


def cascade_edges():
    """Check all 1024 vertices of the ten-dimensional visible and weight box.

    Each scalar edge multiplier is affine separately in every table entry,
    so both extrema occur at vertices. Hidden table entries do not enter g.
    """
    bits = (0, 1)
    triples = list(product(bits, repeat=3))
    delta = F(1, 40)

    def edge_map(shifts):
        a0, a1, c00, c01, c10, c11, f00, f01, f10, f11 = shifts
        A = (F(1, 10) + a0, F(9, 10) + a1)
        C = ((F(1, 10) + c00, F(9, 10) + c01), (F(1, 10) + c10, F(9, 10) + c11))
        fitness = ((F(3, 2) + f00, F(1, 4) + f01), (F(1, 4) + f10, F(3, 2) + f11))
        result = {}
        for i, j, k in triples:
            p = (1 - A[i]) * C[j][0] + A[i] * C[j][1]
            result[f"{i}{j}{k}"] = (1 - p) * fitness[k][0] + p * fitness[k][1]
        return result

    base = edge_map((0,) * 10)
    check(all(g == F(51 if t[0] == t[2] else 19, 40) for t, g in base.items()), "baseline")
    error = max(
        abs(g - base[t])
        for shifts in product((-delta, delta), repeat=10)
        for t, g in edge_map(shifts).items()
    )
    check(error == F(13, 160), "cascade edge error")
    shifted = edge_map((0,) * 6 + (delta,) * 4)
    check(all(shifted[t] == g + delta for t, g in base.items()), "weight shift")
    return base, shifted, error


def cascade():
    orbits = enumerate_words(PAIR, 2)
    margins = count(PAIR[0], 2)
    check(margins == Counter({"00": 5, "01": 5, "10": 5}), "pair margins")
    base, shifted, d = cascade_edges()
    h, ell = base["000"], base["001"]
    # The cross ratio bounds the change in block gain from r to r+1.
    upper_ratio = (base["001"] + d) * (base["100"] + d) / ((base["000"] - d) * (base["101"] - d))
    check(upper_ratio == F(89, 191) ** 2 < 1, "ordering across the whole box")
    by_r = defaultdict(list)
    for v, group in orbits.items():
        edges = count(v, 3)
        r = edges["001"]
        check(1 <= r <= 5 and len(group) == (3 if r == 5 else 15), "period or r")
        check(
            edges == Counter({"000": 5 - r, "001": r, "100": r, "101": 5 - r, "010": 5}),
            "triple table",
        )
        check(matches(v, 2) == 15 - 2 * r, "lag-two count")
        check(
            prod(base[t] ** k for t, k in edges.items()) == h ** (15 - 2 * r) * ell ** (2 * r),
            "baseline product",
        )
        by_r[r].append(v)

    rows = []
    for r in range(1, 6):
        words = sum(len(orbits[v]) for v in by_r[r])
        # Mark one of the five ones, choose its position, then allocate five
        # extra zeros to the r long gaps among five nonempty zero gaps.
        check(words == 3 * comb(5, r) * comb(4, r - 1), "marked-gap count")
        row = rates(15, 15 - 2 * r, (h, ell), (h - d, ell - d), (h + d, ell + d))
        row.update(
            r=r,
            words=words,
            rotation_classes=len(by_r[r]),
            representatives=sorted(by_r[r]),
            period=len(orbits[by_r[r][0]]),
        )
        rows.append(row)
    check([x["words"] for x in rows] == [15, 120, 180, 60, 3], "word counts")
    check([x["rotation_classes"] for x in rows] == [1, 8, 12, 4, 1], "rotation counts")
    check(
        [x["baseline"] for x in rows]
        == ["1.117724", "0.979849", "0.858981", "0.753023", "0.660135"],
        "baseline factors",
    )
    check(all(representative(w) in by_r[r] for w, r in zip(PAIR, (4, 1))), "witness rows")
    check(by_r[5] == ["001" * 5], "shorter period")
    check((h - d) ** 13 * (ell - d) ** 2 > F(1029, 1000) ** 15, "r=1 growth")
    check((h + d) ** 7 * (ell + d) ** 8 < F(844, 1000) ** 15, "r=4 decay")
    check((h + d) ** 9 * (ell + d) ** 6 < F(950, 1000) ** 15, "r>=3 decay by ordering")
    moved = prod(shifted[t] ** k for t, k in count(by_r[2][0], 3).items())
    check(h**11 * ell**4 < 1 < moved == F(52, 40) ** 11 * F(20, 40) ** 4, "r=2 crossing")
    check(nearest(moved, 15) == "1.007590", "shifted factor")
    return {
        "pair_counts": {t: margins[t] for t in ("00", "01", "10", "11")},
        "words": sum(len(x) for x in orbits.values()),
        "primitive_words": sum(len(x) for x in orbits.values() if len(x) == 15),
        "witnesses": PAIR,
        "classes": rows,
        "edge_error": str(d),
        "max_successive_gain_ratio_bound": str(upper_ratio),
        "r2_weights_plus_1_40": nearest(moved, 15),
    }


def run_lengths(v):
    k = next(i for i, a in enumerate(v) if a != v[i - 1])
    runs = defaultdict(list)
    for bit, group in groupby(v[k:] + v[:k]):
        runs[bit].append(len(list(group)))
    return {bit: sorted(data) for bit, data in runs.items()}


def chains():
    orbits = enumerate_words(SIX, 6)
    hist = count(SIX[0], 6)
    check(len(orbits) == 4 and all(len(x) == 18 for x in orbits.values()), "chain orbits")
    contexts = sorted(count(SIX[0], 5))
    flexible = [x for x in contexts if all(hist[a + x] and hist[x + a] for a in "01")]
    check(flexible == ["11000", "11100"], "flexible middle words")
    for x in flexible:
        check(all(hist[a + x] == hist[x + a] == 1 for a in "01"), "unit margins")

    def transmission(nu):
        return (1 + (1 - 2 * nu) ** 6) / 2

    s = transmission(F(1, 40))
    sm, sp = transmission(F(27, 1000)), transmission(F(23, 1000))
    # Moving both weights together to their lower (upper) endpoint bounds
    # each multiplier by monotonicity in the two weights. The difference of
    # those two endpoint weights is one. Bound the two parity probabilities
    # independently, reversing their endpoints for a mismatch.
    nominal = (F(1, 2) + s**2, F(1, 2) + (1 - s) ** 2)
    minimum = (F(49, 100) + sm**2, F(49, 100) + (1 - sp) ** 2)
    maximum = (F(51, 100) + sp**2, F(51, 100) + (1 - sm) ** 2)
    check(minimum[0] > maximum[1] > 0, "positive match premium")
    check(minimum[0] ** 14 * minimum[1] ** 4 > F(1007, 1000) ** 18, "14-match growth")
    check(maximum[0] ** 10 * maximum[1] ** 8 < F(865, 1000) ** 18, "10-match decay")
    check(maximum[0] ** 12 * maximum[1] ** 6 < F(954, 1000) ** 18, "12-match decay")

    rows = []
    fixed_tables = {}
    choices = set()
    for v in sorted(orbits):
        check(run_lengths(v) == {"0": [2, 3, 4], "1": [2, 3, 4]}, "dwell counts")
        check([matches(v, j) for j in range(1, 6)] == [12, 6, 4, 6, 10], "lower lags")
        edges = count(v, 7)
        tables = {}
        fixed_matches = 0
        for x in contexts:
            T = [[edges[a + x + b] for b in "01"] for a in "01"]
            for i, a in enumerate("01"):
                check(sum(T[i]) == hist[a + x] and T[0][i] + T[1][i] == hist[x + a], "margins")
            if x in flexible:
                check(T in ([[1, 0], [0, 1]], [[0, 1], [1, 0]]), "invalid table")
                tables[x] = T
            else:
                check(T == fixed_tables.setdefault(x, T), "inconsistent forced counts")
                fixed_matches += T[0][0] + T[1][1]
        signature = tuple(tables[x][0][0] for x in flexible)
        choices.add(signature)
        m = matches(v, 6)
        check(fixed_matches == 10 and m == 10 + 2 * sum(signature), "lag-six count")
        row = rates(18, m, nominal, minimum, maximum)
        row.update(representative=v, period=len(orbits[v]), variable_tables=tables)
        rows.append(row)
    check(choices == set(product((0, 1), repeat=2)), "missing table combinations")
    check([matches(w, 6) for w in SIX] == [14, 10], "witness order")
    check(
        sorted(row["baseline"] for row in rows) == ["0.845693", "0.932966", "0.932966", "1.029245"],
        "chain factors",
    )
    # Use the error level permitted by Proposition 27 for the schedules in Figure 7.
    # The larger box need not preserve the signs in Proposition 30.
    wide = transmission(F(1, 20))
    wide_max = (F(1, 2) + wide**2) ** 14 * (F(1, 2) + (1 - wide) ** 2) ** 4
    check(wide_max < 1 and nearest(wide_max, 18) == "0.935677", "larger-box example")
    check([count(w, 7)["0110001"] for w in SIX] == [0, 1] and hist["011000"] == 1, "successors")
    return {
        "larger_box_example": {
            "error": "1/20",
            "weights": ["1/2", "3/2"],
            "max_factor": nearest(wide_max, 18),
        },
        "words": sum(len(x) for x in orbits.values()),
        "classes": rows,
        "witnesses": SIX,
        "nonzero_six_counts": hist,
        "runs_per_symbol": run_lengths(SIX[0]),
        "forced_matches": 10,
        "variable_contexts": flexible,
        "error_interval": ["0.023", "0.027"],
        "weight_tolerance": "0.01",
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {"pair_counts": cascade(), "six_blocks": chains(), "status": "passed"},
            indent=2,
            sort_keys=True,
        )
    )
