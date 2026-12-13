"""Independent exact check of shortest equal-pair-count reversals for the cascade.

The scan covers all
4,094 binary words through length 11. The fixed-frequency calculation
also considers lengths 12 and 15. The induction inequalities are checked
exactly and the word family is tested for lengths 9 through 22. See the
proof in the accompanying notes for the result for arbitrary lengths.
All comparisons use exact arithmetic. Floating point is used only for
reporting growth factors, with displayed rounding checked separately.

For a fixed word, the positive period product is nondecreasing in the four
fitness entries. Minimize by setting all four to their lower endpoints.
Each positive factor is affine separately in each of the six transition
parameters. Its logarithm is therefore separately concave, as is the sum of
the logs. Moving one coordinate at a time to a minimizing endpoint proves
that the minimum is attained at one of the 64 corners. No hidden parameter
affects this product. Upper bounds for decay need only the edge intervals.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
from math import prod

BITS = (0, 1)
TRIPLES = tuple(product(BITS, repeat=3))
H, L = Q(51, 40), Q(19, 40)
SIGNS = tuple(product((-1, 1), repeat=6))
PLUS = (1,) * 6
SPECIAL = (1, -1, -1, -1, 1, 1)
DEN = 6400


def check(test):
    if not test:
        raise ValueError("certificate check failed")


def cyclic_counts(word, length):
    """Return lexicographically ordered counts, including wrap-around."""
    values = [0] * (2**length)
    for i in range(len(word)):
        index = 0
        for j in range(length):
            index = 2 * index + int(word[(i + j) % len(word)])
        values[index] += 1
    return tuple(values)


def matches(counts):
    return sum(n for n, (i, j, b) in zip(counts, TRIPLES) if i == b)


def baseline(counts):
    k = matches(counts)
    return H**k * L ** (sum(counts) - k)


def upper(counts):
    k = matches(counts)
    return Q(217, 160) ** k * Q(89, 160) ** (sum(counts) - k)


def edge_numerators(signs):
    # Transition order A0, A1, C00, C01, C10, C11, in units of 1/40.
    x = tuple(b + d for b, d in zip((4, 36, 4, 36, 4, 36), signs))
    values = []
    for i, j, b in TRIPLES:
        a = x[i]
        c = (40 - a) * x[2 + 2 * j] + a * x[3 + 2 * j]  # pi_ij in units of 1/1600
        p = c if b else 1600 - c
        values.append(9 * 160 + 5 * p)  # (9/40 + (5/4)*p/1600) * DEN
    return tuple(values)


CORNERS = {s: edge_numerators(s) for s in SIGNS}


def numerator(counts, values):
    return prod(v**n for n, v in zip(counts, values) if n)


def at_corner(counts, signs):
    return Q(numerator(counts, CORNERS[signs]), DEN ** sum(counts))


@lru_cache(None)
def minimum(counts):
    low = min(numerator(counts, vals) for vals in CORNERS.values())
    return Q(low, DEN ** sum(counts))


def scan():
    result = {}
    cases10 = set()
    for T in range(1, 12):
        # Include all binary words, even powers and rotated copies.
        groups = defaultdict(set)
        for letters in product("01", repeat=T):
            word = "".join(letters)
            pairs = cyclic_counts(word, 2)
            triples = cyclic_counts(word, 3)
            base = baseline(triples)
            worst = minimum(triples)
            check(worst <= base)
            d = T - matches(triples)
            switches = [a != b for a, b in zip(word, word[1:] + word[:1])]
            check(d == sum(a != b for a, b in zip(switches, switches[1:] + switches[:1])))
            check(d % 2 == 0)
            if d == 0:
                check((pairs[1] == pairs[2] == 0) or (pairs[0] == pairs[3] == 0))
            elif T <= 9:
                # At this single admissible point there is no reversal.
                check(Q(5, 4) ** (T - d) * Q(9, 20) ** d < 1)
            elif T == 10:
                if d == 2:
                    cases10.add(canonical(word))
                else:
                    check(base < 1)
            if base < 1:
                groups[pairs].add("baseline decay")
            if base > 1:
                groups[pairs].add("baseline growth")
            if worst > 1:
                groups[pairs].add("uniform growth")
        n_base = sum({"baseline decay", "baseline growth"} <= row for row in groups.values())
        n_possible = sum({"baseline decay", "uniform growth"} <= row for row in groups.values())
        check(bool(n_base) == (T >= 9))
        # Uniform decay implies baseline decay. Absence of these classes
        # proves impossibility for T <= 10 without maximizing the gain.
        check(bool(n_possible) == (T == 11))
        result[T] = dict(
            words=2**T,
            pair_count_classes=len(groups),
            baseline_reversals_classes=n_base,
            uniform_growth_with_baseline_decay_classes=n_possible,
        )
    check(cases10 == {canonical("0" * (10 - 2 * j) + "10" * j) for j in range(1, 5)})
    check(len(cases10) == 4)
    return result


def check_periods():
    result = {}
    w9, d9 = "000010101", "000101001"
    # A second example with only two ones. The three-one family pair
    # in the notes is verified separately by check_family().
    w11, d11 = "00000000101", "00000001001"
    for g, d in ((w9, d9), (w11, d11)):
        check(all(w not in (w + w)[1:-1] for w in (g, d)))
        check(cyclic_counts(g, 2) == cyclic_counts(d, 2))
        check(baseline(cyclic_counts(g, 3)) > 1 > baseline(cyclic_counts(d, 3)))
        for w in (g, d):
            t = cyclic_counts(w, 3)
            result[w] = dict(
                pairs=cyclic_counts(w, 2),
                triples=t,
                matches=matches(t),
                baseline_factor=float(baseline(t)) ** (1 / len(w)),
                min_gain=str(minimum(t)),
                upper_gain_bound=str(upper(t)),
            )
    # T <= 9: if there are any mismatches then there are at least two.
    # This box point reduces all fitness values by 1/40 and leaves the
    # transitions alone. The T=9 grower attains the displayed bound.
    low9 = (H - Q(1, 40)) ** 7 * (L - Q(1, 40)) ** 2
    check(low9 == Q(253125, 262144) < 1)
    check(low9 == Q(numerator(cyclic_counts(w9, 3), edge_numerators((0,) * 6)), DEN**9))
    # T=10: four or more lag-two mismatches preclude baseline growth.
    # Exactly two mismatches mean the adjacent XORs have one contiguous
    # run of 2k ones, giving these four cases up to rotation/complement.
    check(H**6 * L**4 < 1)
    ten = {}
    for k in (1, 2, 3, 4):
        w = "0" * (10 - 2 * k) + "10" * k
        t = cyclic_counts(w, 3)
        signs = PLUS if k <= 3 else SPECIAL
        gain = at_corner(t, signs)
        check(matches(t) == 8 and gain < 1)
        expected = 191 ** (9 - k) * 81 * 63 * 209 ** (k - 1) if k < 4 else 201 * 71 * 191**7 * 81
        check(gain * 160**10 == expected)
        check(t == (9 - 2 * k, 1, k, 0, 1, k - 1, 0, 0))
        ten[w] = dict(signs=signs, gain=str(gain))
    # T=11: verify a closed-form sharp lower bound for the grower.
    # For minimized fitness the two outgoing weights sum to 17/10, and
    # matching weights range in [191/160,209/160]. Both f_k minima are
    # attained at endpoints by log-concavity.
    lo, hi = Q(191, 160), Q(209, 160)

    def fmin(k):
        return min(x**k * (Q(17, 10) - x) for x in (lo, hi))

    low11 = lo**2 * fmin(6) * fmin(1)
    t = cyclic_counts(w11, 3)
    check(t == (6, 1, 2, 0, 1, 1, 0, 0))
    check(low11 == lo**8 * Q(81, 160) * Q(63, 160) * hi)
    check(1 < low11 == at_corner(t, PLUS) == minimum(t))
    high11 = upper(cyclic_counts(d11, 3))
    check(high11 == Q(217, 160) ** 7 * Q(89, 160) ** 4 < 1)
    return dict(
        T11_example="Additional two-one witness, distinct from the family pair",
        examples=result,
        fitness_shift_gain_T9=str(low9),
        T10_adverse_corners=ten,
        T11_growth_factor_lower=float(low11) ** (1 / 11),
        T11_decay_factor_upper=float(high11) ** (1 / 11),
    )


def check_family():
    """Construction for all T >= 9, with a box-wide reversal from T = 11.

    Write T = 3k+r with k >= 3 and 0 <= r <= 2. Put a one after each
    zero run. Use run lengths (k+r+1, 1, ..., 1) and (3+r, 1, 2, ..., 2).
    Both have k isolated ones and k+r pairs 00. One uniquely longest
    zero run forces primitivity. Each run of length at least two gives
    one 001 and one 100, the only mismatches in these words. The second
    word's mismatch fraction 2(k-1)/(3k+r) is at least 4/11 since
    k >= 3 and r <= 2. The baseline grower has two mismatches at every T.
    At lower fitness the grower's gain equals
       g010**k * f_(k+r-1)(g000) * f_(k-1)(g101).
    At fixed parameters incrementing T multiplies this by g000 (r<2) or
    g010*g101/g000 (r=2). In the latter case one 000 is replaced by
    one 010 and one 101. Each ratio is at least lo**2/hi > 1. This
    pointwise inequality on the entire transition box also bounds the
    ratio of successive minima. Check the base T=11 and the induction
    inequalities, then check all 64 transition corners for T=9 to 22.
    """
    lo, hi = Q(191, 160), Q(209, 160)
    ratio_floor = lo**2 / hi
    check(1 < ratio_floor < lo)
    check(H**7 * L**2 > 1)
    check(Q(217, 160) ** 7 * Q(89, 160) ** 4 < 1)
    f4 = min(x**4 * (Q(17, 10) - x) for x in (lo, hi))
    f2 = min(x**2 * (Q(17, 10) - x) for x in (lo, hi))
    bound = lo**3 * f4 * f2
    check(bound == Q(191**7 * 81 * 209**2 * 63, 160**11) > 1)
    records = {}
    prev = None
    for T in range(9, 23):
        k, r = divmod(T, 3)
        g = "0" * (k + r + 1) + "1" + "01" * (k - 1)
        d = "0" * (3 + r) + "1" + "01" + "001" * (k - 2)
        for w in (g, d):
            check(len(w) == T and w not in (w + w)[1:-1])
            check(cyclic_counts(w, 2) == (k + r, k, k, 0))
        tg, td = cyclic_counts(g, 3), cyclic_counts(d, 3)
        check(tg == (k + r - 1, 1, k, 0, 1, k - 1, 0, 0))
        check(matches(td) == T - 2 * (k - 1))
        check(Q(2 * (k - 1), T) >= Q(4, 11))
        check((cyclic_counts(g, 2)[:3] == (k,) * 3) == (r == 0))
        check(baseline(tg) == H ** (T - 2) * L**2 > 1 > upper(td))
        check((minimum(tg) > 1) == (T >= 11))
        if prev is not None:
            for signs, values in CORNERS.items():
                g000, g010, g101 = (Q(values[i], DEN) for i in (0, 2, 5))
                # The previous remainder was 2 exactly when r == 0 now.
                ratio = g010 * g101 / g000 if r == 0 else g000
                check(ratio >= ratio_floor)
                check(at_corner(tg, signs) == at_corner(prev, signs) * ratio)
            check(minimum(tg) >= minimum(prev) * ratio_floor)
        if T == 11:
            check(minimum(tg) == bound == at_corner(tg, PLUS))
        if T == 15:
            # The endpoint signs and powers are those printed on p. 7.
            # All four weights are minimized, as for the other corners.
            signs15 = (1, -1, 1, -1, 1, 1)
            edges15 = [Q(CORNERS[signs15][i], DEN) for i in (0, 1, 2, 4, 5)]
            check(edges15 == [Q(769, 640), Q(319, 640), Q(191, 160), Q(319, 640), Q(769, 640)])
            gain15 = Q(769, 640) ** 8 * Q(319, 640) ** 2 * Q(191, 160) ** 5
            check(at_corner(tg, signs15) == minimum(tg) == gain15)
            check(Q(1066229, 10**6) ** 15 < gain15 < Q(1066230, 10**6) ** 15)
        if T >= 11:
            check(minimum(tg) >= bound * ratio_floor ** (T - 11))
        prev = tg
        if T in (9, 10, 11, 12, 15):
            records[T] = dict(
                grower=g,
                decayer=d,
                pairs=cyclic_counts(g, 2),
                min_gain=str(minimum(tg)),
                min_growth_factor=float(minimum(tg)) ** (1 / T),
                upper_decay_gain_bound=str(upper(td)),
                upper_decay_factor_bound=float(upper(td)) ** (1 / T),
            )
    records[15]["minimizing_transition_signs"] = signs15
    records[15]["multipliers_000_001_010_100_101"] = list(map(str, edges15))
    return dict(
        minimum_gain_T11=str(bound),
        induction_ratio_lower=str(ratio_floor),
        corner_checks_periods=[9, 22],
        examples=records,
    )


def check_edges():
    """Use the affine probability law to check the scaled integer formula.

    Each entry is separately affine in the ten visible and weight parameters.
    Bound individual multipliers by testing their corner values. Only the
    minimum of a product uses the separate log-concavity argument.
    """
    low = [None] * 8
    high = [None] * 8
    for signs, expected in CORNERS.items():
        theta = [Q(b + s, 40) for b, s in zip((4, 36, 4, 36, 4, 36), signs)]
        for shifts in product((-1, 1), repeat=4):
            weights = [Q(b + s, 40) for b, s in zip((60, 10, 10, 60), shifts)]
            for index, (i, j, a) in enumerate(TRIPLES):
                p = (1 - theta[i]) * theta[2 + 2 * j] + theta[i] * theta[3 + 2 * j]
                g = (1 - p) * weights[2 * a] + p * weights[2 * a + 1]
                check(g >= Q(expected[index], DEN) > 0)
                if shifts == (-1,) * 4:
                    check(g == Q(expected[index], DEN))
                if low[index] is None or g < low[index]:
                    low[index] = g
                if high[index] is None or g > high[index]:
                    high[index] = g
    for index, (i, j, a) in enumerate(TRIPLES):
        center = H if i == a else L
        check(low[index] == center - Q(13, 160))
        check(high[index] == center + Q(13, 160))
    for signs, values in CORNERS.items():
        check(all(Q(v + w, DEN) == Q(17, 10) for v, w in zip(values[::2], values[1::2])))
        # Complementing the inputs and both visible bits permutes the corners.
        dual = tuple(-signs[j] for j in (1, 0, 5, 4, 3, 2))
        check(CORNERS[dual] == values[::-1])
    return dict(
        visible_weight_corners=2**10,
        transition_corners=2**6,
        min_multiplier=[str(x) for x in low],
        max_multiplier=[str(x) for x in high],
    )


def complement(word):
    return word.translate(str.maketrans("01", "10"))


def canonical(word):
    return min(v[i:] + v[:i] for v in (word, complement(word)) for i in range(len(v)))


def check_adaptive():
    """Quantifier order matters. At T=10 one can choose the pair after
    learning the parameters. Check the joint product for complementary
    growers with a single parameter vector shared by both schedules.
    """
    g, d = "0000010101", "0000101001"
    tg, td = cyclic_counts(g, 3), cyclic_counts(d, 3)
    check(tg == cyclic_counts("0000101010", 3))
    check(td == cyclic_counts("0000100101", 3))
    pairs = []
    for a, b in ((g, d), (complement(g), complement(d))):
        for w in (a, b):
            check(len(w) == 10 and w not in (w + w)[1:-1])
        check(cyclic_counts(a, 2) == cyclic_counts(b, 2))
        check(minimum(cyclic_counts(a, 3)) < 1)
        check(upper(cyclic_counts(b, 3)) == Q(217, 160) ** 6 * Q(89, 160) ** 4 < 1)
        pairs.append(dict(grower_candidate=a, decayer=b, counts=cyclic_counts(a, 2)))
    tc = cyclic_counts(complement(g), 3)
    check(tc == tg[::-1])
    values = {s: at_corner(tg, s) * at_corner(tc, s) for s in SIGNS}
    joint = tuple(x + y for x, y in zip(tg, tc))
    lo, hi = Q(191, 160), Q(209, 160)

    def F(j, v):
        return v**j * (Q(17, 10) - v)

    check(all(F(j, lo) < F(j, hi) for j in (3, 5)))
    analytic = (F(3, lo) * F(5, lo)) ** 2
    check(analytic == (lo**8 * Q(81, 160) ** 2) ** 2 > 1)
    for corner, edges in CORNERS.items():
        x, y, z, u = (Q(edges[i], DEN) for i in (0, 5, 2, 7))
        check(values[corner] == F(3, x) * F(3, u) * F(5, y) * F(5, z) >= analytic)
    sign = (1, -1, 1, -1, 1, -1)
    bound = (Q(769, 640) ** 8 * Q(319, 640) ** 2) ** 2
    check(1 < bound == values[sign] == min(values.values()) == minimum(joint))
    return dict(
        period=10,
        pairs=pairs,
        analytic_product_floor=str(analytic),
        minimum_product=str(bound),
        attaining_corner=sign,
        corners=len(values),
        upper_decay_gain_bound=str(upper(td)),
    )


def check_frequencies():
    """Check the distinct T=12 and T=15 claims for frequencies (1,1,1,0)/3.

    Only multiples of three are eligible. For growing words minimize the
    full product over the common parameters. For the sufficient separate
    test alone multiply the separate lower bounds for the edges. In both
    cases certify decay using only the separate upper bounds.
    """
    results = {}
    for T in range(3, 16, 3):
        target = (T // 3, T // 3, T // 3, 0)
        count = primitive = 0
        up = separate = down = 0
        classes = [0] * (T // 3)
        for letters in product("01", repeat=T):
            w = "".join(letters)
            if cyclic_counts(w, 2) != target:
                continue
            t = cyclic_counts(w, 3)
            count += 1
            classes[t[1] - 1] += 1
            if w in (w + w)[1:-1]:
                continue
            primitive += 1
            m = matches(t)
            check(T - m == 2 * t[1] >= 2)
            floor = Q(191, 160) ** m * Q(63, 160) ** (T - m)
            check(floor <= minimum(t))
            up += minimum(t) > 1
            separate += floor > 1
            down += upper(t) < 1
        check(bool(up and down) == (T >= 12))
        check(bool(separate and down) == (T == 15))
        if T == 15:
            check(classes == [15, 120, 180, 60, 3])
            check(primitive == 375 and count == 378)
        results[T] = dict(
            words=count,
            primitive_words=primitive,
            words_by_001_count_from_one=classes,
            primitive_uniform_growers=up,
            primitive_separate_growth_certificates=separate,
            primitive_separate_decay_certificates=down,
        )
    return results


def check_table(examples):
    """Certify displayed rounding without computing irrational roots."""
    rounded = {}
    for T, low, high in [
        (9, 976607, 912660),
        (10, 998416, 949537),
        (11, 1014767, 980816),
        (12, 1035410, 868571),
        (15, 1066229, 843146),
    ]:
        a = cyclic_counts(examples[T]["grower"], 3)
        b = cyclic_counts(examples[T]["decayer"], 3)
        check(Q(low, 10**6) ** T <= minimum(a) < Q(low + 1, 10**6) ** T)
        check(Q(high - 1, 10**6) ** T < upper(b) <= Q(high, 10**6) ** T)
        rate = {9: (1023806, 822101), 15: (1117724, 753023)}.get(T)
        if rate is not None:
            for t, n in zip((a, b), rate):
                check(Q(2 * n - 1, 2 * 10**6) ** T < baseline(t) < Q(2 * n + 1, 2 * 10**6) ** T)
        rounded[T] = dict(
            minimum_rounded_down=f"{low//10**6}.{low%10**6:06d}",
            upper_bound_rounded_up=f"{high//10**6}.{high%10**6:06d}",
        )
    return rounded


def main():
    edges = check_edges()
    scanned = scan()
    check(sum(row["words"] for row in scanned.values()) == 4094)
    family = check_family()
    evidence = dict(
        scan=scanned,
        checks=check_periods(),
        family=family,
        multiplier_bounds=edges,
        parameter_dependent_pair=check_adaptive(),
        prescribed_frequencies=check_frequencies(),
        outward_rounding=check_table(family["examples"]),
    )
    print(json.dumps(evidence, indent=2))


if __name__ == "__main__":
    main()
