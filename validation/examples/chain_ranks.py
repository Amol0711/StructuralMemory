"""Independent composition checks for the two six-stage chains at the baseline parameters."""

from functools import reduce
from itertools import product
from math import gcd
import json
import numpy as np

B = (0, 1)
X = tuple(product(range(4), repeat=6))
SHAPE = (4,) * 6
STAGES = 6
PURE_TEST = (0, 1, 1365, 4095)
PERM = ((1, 0, 3, 2), (2, 3, 0, 1))
K = np.array([[39 ** (2 - (i ^ j).bit_count()) for j in range(4)] for i in range(4)], dtype=object)
assert np.all(K.sum(axis=0) == 1600)


def primitive(v):
    g = reduce(gcd, v.flat)
    assert g > 0
    return v // g


def advance_dense(v, a):
    """Direct forward multiplication of a 4096-vector by 2*40^12 M_a, up to scale."""
    fit = np.array([3 if i == 3 * a else 1 for i in range(4)], dtype=object)
    y = (v * fit).sum(axis=5)
    for k in range(5):
        for flip in PERM:
            y = 39 * y + np.take(y, flip, axis=k)
    return primitive(K[:, 3 * a].reshape(4, 1, 1, 1, 1, 1) * y)


def initial_factors():
    # At a pure start all six stage pairs are independent. Each matrix's
    # four columns correspond to the four possible starting pair states.
    return [np.eye(4, dtype=object) for _ in range(6)]


def advance_factors(factors, a):
    # Fitness reweights only the discarded terminal pair. Normalized laws of
    # the other pairs survive. The new stage-1 distribution has equal columns.
    constant = np.repeat(K[:, 3 * a, None], 4, axis=1)
    return [constant] + [K @ f for f in factors[:5]]


def advance_independent(w):
    prefix = initial_factors()
    for a in w:
        prefix = advance_factors(prefix, a)
    return prefix


def joint_law(factors, w):
    # Validate exact equality across the four local input columns in each
    # surviving pair. Every one of 4^6 full input columns is assembled from
    # these independently chosen factor columns, with a positive mass.
    for f in factors:
        assert np.all(f == f[:, 0, None]), w
        assert min(f.flat) > 0
    vec = factors[0][:, 0]
    for f in factors[1:]:
        vec = np.multiply.outer(vec, f[:, 0])
    return primitive(vec)


def traverse(w, vectors, counts):
    if len(w) == 6:
        vec = joint_law(advance_independent(w), w)
        for v in vectors:
            assert np.array_equal(v, vec), (w, "incorrect full composition")
        counts["words"] += 1
        counts["direct_full_columns"] += len(vectors)
        return
    for a in B:
        traverse(w + (a,), [advance_dense(v, a) for v in vectors], counts)


def five_step_witness():
    first = 0
    second = 2 * 4**5  # two alternatives in first pair at stage one
    vecs = []
    for x in (first, second):
        v = np.zeros(4096, dtype=object)
        v[x] = 1
        v = v.reshape(SHAPE)
        for a in (0,) * 5:
            v = advance_dense(v, a)
        vecs.append(v)
    # Next-action zero matches if and only if both terminal bits are zero.
    from fractions import Fraction

    g = [Fraction(1, 2) + Fraction(sum(v[..., 0].flat), sum(v.flat)) for v in vecs]
    assert g[0] - g[1] == Fraction(14054583057801, 20480000000000)
    return str(g[0] - g[1])


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable all checks.")
    V = []
    for x in PURE_TEST:
        v = np.zeros(4096, dtype=object)
        v[x] = 1
        V.append(v.reshape(SHAPE))
    counts = {"words": 0, "direct_full_columns": 0}
    traverse((), V, counts)
    assert counts["words"] == 64 and counts["direct_full_columns"] == 256
    counts["composed_full_columns"] = len(X) * counts["words"]
    counts["output_coordinates_per_column"] = 4096
    counts["five_step_growth_difference"] = five_step_witness()
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
