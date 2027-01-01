"""Independent check of the 318 infinite-cycle-window cases in Table S4.

Run python3 -B prefix_check.py with Python 3.10+. No dependencies.
The two-state cycle argument certifies the infinite-horizon decisions.
The length-14 calculation is a separate finite consistency check.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Row-major 2 x 2 numerators followed by the common denominator.
pairs = {3: ((9, 1, 3, 3, 4), (1, 1, 1, 1, 3)),
         4: ((3, 1, 1, 3, 5), (9, 1, 3, 3, 5))}


def extend(A, P):
    a,b,c,d,s = A
    p,q,r,t,k = P
    return (a*p+b*r, a*q+b*t, c*p+d*r, c*q+d*t, s*k)


def induced_norms(modes, length):
    # Lexicographic list, index equal to the binary word interpreted as an integer.
    matrices = [(1,0,0,1,1)]
    for _ in range(length):
        matrices = [extend(A,P) for P in matrices for A in modes]
    return [Fraction(max(a+c, b+d), k) for a,b,c,d,k in matrices]


def windows(table, starts, length):
    # 2 means absent. Determine simple cycles without a history graph.
    exits = {v: [(a,table[2*v+a]) for a in (0,1) if table[2*v+a] != 2]
             for v in (0,1)}
    cycles = {v: {(a,) for a,w in exits[v] if w==v} |
                 {(a,b) for a,w in exits[v] if w!=v for b,z in exits[w] if z==v}
              for v in (0,1)}
    # On two states every reachable cycle is reached in zero or one step.
    reachable = set(starts) | {w for v in starts for _,w in exits[v]}
    visible = set().union(*(cycles[v] for v in reachable))
    live = {v for v in reachable if cycles[v] or any(cycles[w] for _,w in exits[v])}
    paths = {(v,0) for v in starts if v in live}
    for _ in range(length):
        paths = {(w,2*x+a) for v,x in paths for a,w in exits[v] if w in live}
    return visible, {x for _,x in paths}


def check():
    length = 14
    norms = {i:induced_norms(m,length) for i,m in pairs.items()}
    # Verify the invariant segment on its two endpoints, (1,0) and
    # (1/2,1/2), and check the stated mass bounds directly from the tables.
    for i,modes in pairs.items():
        a,b,c,d,k = modes[i-3]
        assert a*d>b*c and a+c>b+d
        m = (a+b+c+d,2*k)
        assert m[0]*(1 if i==3 else 5)==m[1]*(2 if i==3 else 8)
        e,f,g,h,j = modes[4-i]
        assert e+g==f+h<j and m[0]*(e+g)>m[1]*j
        assert ((e*h==f*g) if i==3 else (e*h>f*g))
        for x,y,z,v,_ in modes:
            assert x>=z and x+y>=z+v
    counts = Counter()
    answers = {}
    for table in product(range(3),repeat=4):
        for starts in ((0,), (1,), (0,1)):
            cycles,words = windows(table, starts, length)
            assert bool(cycles)==bool(words)
            for i in pairs:
                # Pair 3: every occurrence of 1 resets composition. Arbitrarily
                # long runs of invertible 0 before 0 occur on an all-0 cycle.
                # Pair 4: both modes are invertible. Only 1 has nonconstant
                # mass, so any cycle containing 1 obstructs finite cycle reset.
                expanding = i-3
                infinite = (any(set(c)=={0} for c in cycles) if i==3 else
                            any(1 in c for c in cycles))
                if not infinite:
                    continue
                # From the uniform start, first-coordinate share >= 1/2 is
                # invariant. The expanding multiplier is then >= 2 or 8/5, and
                # the other multiplier is 2/3 or 4/5, respectively. Each expanding
                # step therefore more than offsets a contracting one. A simple cycle
                # containing an expanding step has length <= 2, ruling out uniform
                # decay. An all-contracting cycle stabilizes after legal entry.
                # Otherwise two consecutive contracting steps would create a cycle
                # on two states, so at most one contracting step is unpaired.
                stable = any(expanding not in c for c in cycles)
                uniform = all(expanding not in c for c in cycles)
                assert not uniform
                answers[table,starts,i] = stable,uniform
                # Finite check only. Compare extreme induced 1-norms to one
                # exactly, retaining both denominators and all legal entries.
                values = [norms[i][w] for w in words]
                least, greatest = min(values), max(values)
                assert least != 1 and greatest > 1
                assert (least < 1, greatest < 1) == (stable, uniform)
                counts[i,stable] += 1
                counts['prefixes'] += len(words)
    assert len(answers)==318 and sum(a for a,_ in answers.values())==200
    assert (counts[3,True],counts[3,False],counts[4,True],counts[4,False]) == (94,56,106,62)
    assert counts['prefixes'] == 2338342
    print('Pair, can stabilize:', {k:v for k,v in counts.items() if k!='prefixes'})
    print('Systems:', len(answers), 'distinct words summed by system:', counts['prefixes'])
    print('All analytic decisions agree with the length',length,'prefix comparisons.')
    return answers


if __name__=='__main__':
    check()
