"""Independent support-state and exact canonical-matrix reference algorithms.

Infinity is returned only after a certified invariant-space or repeated-level
criterion. Bounded search exhaustion is reported as unresolved.
"""

import itertools
import math


def bits(s, n):
    return [(s >> (n - 1 - i)) & 1 for i in range(n)]


def Fsupp(S, a):
    return set(j for F in S["fac"][a] for j in F)


# ---------------- d-separation on the unrolled graph with separate leaves (Lauritzen) ----------------
def unrolled(S, w):
    n, L = S["n"], len(w)
    par = {}
    for t in range(L + 1):
        for i in range(n):
            par[("x", t, i)] = set()
    for t, u in enumerate(w):
        for i in range(n):
            for j in S["pa"][u][i]:
                par[("x", t + 1, i)].add(("x", t, j))
        for k, F in enumerate(S["fac"][u]):
            par[("S", t, k)] = {("x", t, j) for j in F}
    return par


def dsep(par, X, Y, Z):
    if X & Y:
        return False
    anc, st = set(), list(X | Y | Z)
    while st:
        v = st.pop()
        if v in anc:
            continue
        anc.add(v)
        st.extend(par[v])
    adj = {v: set() for v in anc}
    for v in anc:
        ps = [p for p in par[v] if p in anc]
        for p in ps:
            adj[p].add(v)
            adj[v].add(p)
        for a, b in itertools.combinations(ps, 2):
            adj[a].add(b)
            adj[b].add(a)
    seen = {x for x in X if x not in Z}
    st = list(seen)
    while st:
        v = st.pop()
        for q in adj[v]:
            if q in Z or q in seen:
                continue
            seen.add(q)
            st.append(q)
    return not (seen & Y)


def gsep_full(S, w):
    par = unrolled(S, w)
    L = len(w)
    n = S["n"]
    Z = {v for v in par if v[0] == "S"}
    return dsep(par, {("x", 0, i) for i in range(n)}, {("x", L, i) for i in range(n)}, Z)


def gsep_growth(S, w, a):
    par = unrolled(S, w)
    L = len(w)
    n = S["n"]
    Z = {v for v in par if v[0] == "S"}
    Y = {("x", L, j) for j in Fsupp(S, a)}
    if not Y:
        return True
    return dsep(par, {("x", 0, i) for i in range(n)}, Y, Z)


# ---------------- graph automaton (root-union / non-root antichain) ----------------
def auto_step(S, state, u):
    UR, NR = state
    n = S["n"]
    labels = [("R", UR)] + [("N", s) for s in NR]
    parent = list(range(len(labels)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for F in S["fac"][u]:
        hit = [idx for idx, (_, s) in enumerate(labels) if s & set(F)]
        for a, b in zip(hit, hit[1:]):
            parent[find(a)] = find(b)
    rootc = find(0)
    URn = set(UR)
    NRc = {}
    for idx, (_, s) in enumerate(labels):
        c = find(idx)
        if c == rootc:
            URn |= s
        else:
            NRc.setdefault(c, set()).update(s)
    succ = lambda s: frozenset(i for i in range(n) if set(S["pa"][u][i]) & s)
    UR2 = succ(URn)
    cand = {succ(frozenset(s)) for s in NRc.values()} | {frozenset([i]) for i in range(n)}
    cand = {s for s in cand if s and not s <= UR2}
    anti = frozenset(s for s in cand if not any(s < t for t in cand))
    return (UR2, anti)


class ResourceLimitError(RuntimeError):
    """UNKNOWN outcome: the requested search depth has been exhausted.

    partial_horizons retains any already proved finite result. A None entry
    is unresolved. The exception must never be interpreted as infinity.
    """

    def __init__(self, Lcap, depth, partial_horizons):
        self.Lcap = Lcap
        self.depth = depth
        self.partial_horizons = partial_horizons
        super().__init__(
            f"UNKNOWN after depth {depth} (cap {Lcap}); partial horizons {partial_horizons}"
        )


def auto_horizons(S, Lcap=10**6):
    """Least horizons, with repeated-level infinity or explicit resource failure.

    Lcap is the largest inspected depth. A proof found at that depth is
    accepted; otherwise no expansion beyond the cap is performed.
    """
    if type(Lcap) is not int or Lcap < 0:
        raise ValueError("Lcap must be a nonnegative integer")
    n = S["n"]
    init = (frozenset(range(n)), frozenset())
    FS = [Fsupp(S, a) for a in range(S["U"])]
    level = {init}
    seen_levels = {}
    Hf = Hg = None
    L = 0
    while True:
        if Hf is None and all(not st[0] for st in level):
            Hf = L
        if Hg is None and all(not (st[0] & FS[a]) for st in level for a in range(S["U"])):
            Hg = L
        if Hf is not None and Hg is not None:
            return Hf, Hg, L
        key = frozenset(level)
        if key in seen_levels:
            return (Hf if Hf is not None else math.inf), (Hg if Hg is not None else math.inf), L
        if L >= Lcap:
            raise ResourceLimitError(Lcap, L, (Hf, Hg))
        seen_levels[key] = L
        level = {auto_step(S, st, u) for st in level for u in range(S["U"])}
        L += 1


# ---------------- matrices ----------------
def canonical_int(S):
    """Canonical boundary family scaled to integers. K'(1|x) = 1/2 prod x_Pa (x2), psi' = 1 + 1/2 prod x_F (x2)"""
    n = S["n"]
    N = 2**n
    Ms, ms = [], []
    for u in range(S["U"]):
        m = []
        for s in range(N):
            x = bits(s, n)
            v = 1
            for F in S["fac"][u]:
                v *= 2 + (1 if all(x[j] for j in F) else 0)
            m.append(v)
        M = [[0] * N for _ in range(N)]
        for s in range(N):
            x = bits(s, n)
            on = [all(x[j] for j in S["pa"][u][i]) for i in range(n)]
            for t in range(N):
                y = bits(t, n)
                v = 1
                for i in range(n):
                    v *= 1 if on[i] else (0 if y[i] else 2)
                M[t][s] = v * m[s]
        Ms.append(M)
        ms.append(m)
    return Ms, ms


def compound2(M):
    N = len(M)
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    return [[M[i][k] * M[j][l] - M[i][l] * M[j][k] for (k, l) in pairs] for (i, j) in pairs], pairs
