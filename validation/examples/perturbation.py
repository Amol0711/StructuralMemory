"""Independent eight-state cascade check. Python 3.10+ and standard library.

The three conditional bit probabilities are perturbed separately. Reproduction
still takes place before the independent updates. Words are read left to right.
All inequalities use fractions. The column bounds imply uniform growth or decay
by grouping successive periods into identical blocks.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
import json

X = tuple(product((0, 1), repeat=3))  # state order (A,C,B)
D = F(1, 1000)


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def column(u, x):
    a, c, b = x
    weight = F(3, 2) if c == u else F(1, 4)
    # The baseline hidden bit has P(B'=1) = 1/4 + B/4 + (A+C)/8.
    baseline = (F(1 + 8 * u, 10), F(1 + 8 * a, 10), F(2 + 2 * b + a + c, 8))
    p = tuple((1 - D) * v + D * z for v, z in zip(baseline, x))
    col = tuple(weight * prod(v if bit else 1 - v for v, bit in zip(p, y)) for y in X)
    require(sum(col) == weight and min(col) > 0, "positive mode and mass row")
    return col


def determinant(cols):
    # Gaussian elimination on the transpose, with exact rational pivots.
    m = [list(col) for col in cols]
    answer = F(1)
    for k in range(len(m)):
        pivot = next((i for i in range(k, len(m)) if m[i][k]), None)
        require(pivot is not None, "singular mode")
        if k != pivot:
            m[k], m[pivot] = m[pivot], m[k]
            answer = -answer
        answer *= m[k][k]
        for i in range(k + 1, len(m)):
            ratio = m[i][k] / m[k][k]
            for j in range(k, len(m)):
                m[i][j] -= ratio * m[k][j]
    return answer


def sum_row(cols, word):
    # Start from the row of ones and multiply backwards through the word.
    r = (F(1),) * len(X)
    for u in reversed(word):
        r = tuple(sum(a * b for a, b in zip(r, col)) for col in cols[u])
    return r


def experiment():
    cols = {str(u): tuple(column(u, x) for x in X) for u in (0, 1)}
    det = {k: determinant(v) for k, v in cols.items()}
    require(all(v == F(3009, 32_000_000_000) ** 4 > 0 for v in det.values()), "determinants")
    output = dict(perturbation=str(D), determinants={k: str(v) for k, v in det.items()})
    for label, word in [("growth", "000000101010101"), ("decay", "000101001001001")]:
        require(len({word[i:] + word[:i] for i in range(15)}) == len(word) == 15, "least period")
        pairs = Counter((word + word)[i : i + 2] for i in range(15))
        require(pairs == {"00": 5, "01": 5, "10": 5}, "cyclic counts")
        one, two = sum_row(cols, word), sum_row(cols, word * 2)
        if label == "growth":
            require(min(one) < 1 < max(one), "one period is inconclusive")
            require(min(two) > F(427, 100), "two-period lower bound")
        else:
            require(max(one) < F(49, 1000), "one-period upper bound")
            require(max(two) < F(71, 100000), "two-period upper bound")
        output[label] = dict(word=word, cyclic_pairs=dict(pairs))
        for k, row in enumerate((one, two), start=1):
            output[label][str(15 * k) + "_steps"] = dict(
                min_column_sum=str(min(row)),
                max_column_sum=str(max(row)),
                min_approx=float(min(row)),
                max_approx=float(max(row)),
            )
    return output


if __name__ == "__main__":
    print(json.dumps(dict(**experiment(), status="passed"), indent=2))
