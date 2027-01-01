# Finite Growth Memory and Optimal Scheduling of Constrained Positive Switched Systems

Jiahao Wu, Zicong Xia, Amol Yerudkar, and Carmen Del Vecchio

[Computational Supplement (PDF, 6 pages)](Computational_Supplement.pdf)

The tests use exact products, ranks and comparisons to check when recent modes determine growth, which schedules attain the extremal rates, and when changing mode order reverses growth at fixed block counts.

## Reproduce the calculations

Use Python 3.10 or later. The calculations require only the standard library. From the repository root or the directory containing the extracted `growth-memory` folder, run

~~~sh
python3 -B growth-memory/run_checks.py
~~~

From inside `growth-memory`, the equivalent command is `python3 -B run_checks.py`.

Each of the twelve checks runs in a separate process with assertions enabled. A failed check stops the run with a nonzero exit status. A successful run ends with **All twelve checks passed.** To keep a record, redirect standard output to a file of your choice. All input matrices, finite enumerations and seeded examples are generated locally. No external datasets, installations or network connection are needed beyond Python.

We reproduced the counts with CPython 3.12.16 and 3.13.5. For a direct comparison of seeded runs, use one of these versions. The Python files comprise the runner, twelve checks and a helper imported by the bounds check. The checks share functions, so keep the folder intact. All files for this study are in this folder.

## Match the calculations to the paper

The four problems in Section II concern growth windows (Section III and S1), schedules (Section IV and S3), network structure (Sections V–VI and S2) and input timing (Section VII and S4). Section S5 checks the cascade in Section VII-C.

| Article | Supplement | Program in growth-memory | Comparison |
|---|---|---|---|
| III, IV-A, IV-B | S1, Table S1(a) | check_windows.py | Direct history tests and exterior squares on 1,512 systems at 6,296 system–length combinations |
| III-B, V-C, VII-C | S1, S5 | check_cutoff.py | Two initial spaces on 1,272 systems and 1,470 cyclic components, plus the cascade |
| III-B | S1, Table S1(b) | sharpness.py | Prescribed dimensions, 18 profiles and 10,033 adjacent edge pairs |
| IV, VII-C | S3 and S5, Tables S3 and S6 | check_control.py | 1,908 rate certificates, 5,082 cycle eigenvector identities and 18,044 paths in the two-state survey |
| IV-A, IV-C | S3, Tables S3 and S4 | check_bounds.py and prefix_check.py | Nested intervals, unit-threshold decisions, positive and diagonal modes, and an independent two-state test |
| V-A, V-B, VI-A | S2, Table S2 | check_separation.py | Graphical and matrix tests for 67,470 histories and 134,946 successor choices |
| V-B to V-E, VI-C | S2 | check_parameters.py | Covariances, tied entries, finite alphabets and ancestry |
| V-E, VI-A, VI-C | S2 | check_wiring.py | 16,384 quotient identities in 8,192 settings, then 240 constrained automata and 270 component restrictions |
| VI-B, VI-C | S2 | check_certificates.py | Rank and closed-walk certificates in 8,576 exhaustive cases, 240 sampled systems and 282 cyclic restrictions |
| VII-A, VII-B | S4, Table S5 | check_timing.py | 6,642 binary multiplier assignments, prescribed counts and least-period constructions |
| VII-B | S4 | check_component.py | Integer circulations for 3,240 assignments across 98 cyclic components |
| VII-C | S5, Table S6 and Fig. S1 | check_cascade.py | 255 products, 378 count-matched words, 1,024 joint corners and all five plotted intervals |

Read each printed `lambda^r` with the exponent `r` on the same line. For instance, `lambda^r = 3 r = 2` gives a rate of √3. Cross-powers compare roots exactly. Scaling a mode can preserve the reset test while changing growth. In Section IV-B, B gives 3/4 and A after B gives 2, hence BA gives 3/2 over two steps.

## Reconstruct the samples

Each row uses one `random.Random` generator. Keep it running across the sizes in that row. All draws below use zero-based indices.

| Section | Seed | Sample |
|---|---:|---|
| S1 | 260129 | Three states and two modes, 120 systems of matrix order two followed by 120 of order three |
| S2, Table S2 | 761031 | 32 two-mode networks for each alphabet list (2,2,2), (2,3), (3,2). Test every network at the embedded boundary and with uniform kernel mixture of weight 1/16 |
| S2, Corollary 8 | 17041 | 144, 48, 48 two-mode automata for (2,2), (2,3), (3), respectively. Test the 240 automata and 270 cyclic restrictions at the boundary and with mixture weight 1/21 |
| S2, certificates | 197711 | 240 three-mode systems alternating between two and three binary coordinates, plus their 282 cyclic restrictions |
| S4, least periods | 476431 | 36, 10, 12, 4 multiplier tables at (number of modes, history length) equal to (2,2), (2,3), (3,1), (3,2), respectively. Sample each multiplier uniformly from 1/2, 1, 2 |

For the sampled automata, draw the destination of every (state, mode) pair in lexicographic order using `randrange(-1, 3)`, with −1 denoting an undefined transition. Trim to states reachable from a start and admitting an infinite continuation. See S1 and S2 below for the order of the other draws.

## S1. Full and cycle windows

Of 81 partial two-state transition tables with three possible nonempty start sets each, 212 combinations admit an infinite schedule. The six matrix pairs in Table S3 give 1,272 systems. Of the 212 combinations, 179 have one cyclic component and 33 have two. Recomputing the spaces within each component gives 6 × (179 + 2 × 33) = 1,470 restrictions.

For each sampled three-state system choose the start set from (0), (0,1), (0,2), (0,1,2) before drawing the transitions. Redraw both after an empty trim (nine rejected draws). Then generate two matrices independently. Draw `kind = randrange(4)` for each. For 0 use the outer product of two vectors with independent entries in {1,2,3,4}. For 1 add the identity to the all-ones matrix. Otherwise add the identity to a matrix with independent entries in {0,1,2,3}. Draw the entries uniformly in row order.

Table S1(a) covers 1,272 + 240 = 1,512 systems and 6,296 system–length tests. The direct test covers 136,161 retained edge occurrences, including 130,614 on cycles. Of the 74 systems with a shorter cycle window, six have an infinite full window. In the two-state subset, the corresponding counts are 64 and four.

The two starting spaces in Theorem 1 give the same window. Of the 610 two-state systems with a positive finite full window, 244 have a smaller cutoff when using only rows generated by allowed continuations. That cutoff is attained in 288 cases, compared with 178 for the dimension bound.

### Reconstruct Table S1(b)

At a state of dimension d, write z = d(d−1)/2. Concatenate the lists of z positions in the displayed state order. Their total length gives the window. The ring, readout loops and chain give incoming and outgoing degrees d + z, with two adjustments if the chain has at least one position. Subtract one from the incoming degree at the first occupied state and one from the outgoing degree at the last. Both adjustments apply even when these states coincide.

Count ordered adjacent pairs by summing incoming degree times outgoing degree over states, counting each labeled loop in both degrees. For a single state with d = N from 1 to 10, the counts are 1, 4, 25, 81, 196, 400, 729, 1,225, 1,936 and 2,916. These give 7,513 pairs. The eight rows below add 2,520, giving **10,033** in total.

| Matrix order | Dimensions | Window | Legal adjacent edge pairs |
|---:|---|---:|---:|
| 1 | (1,1,1) | 0 | 3 |
| 4 | (1,1) | 0 | 2 |
| 2 | (1,2,1,1) | 1 | 7 |
| 3 | (3,2,1,3) | 7 | 70 |
| 5 | (3,4,5) | 19 | 340 |
| 5 | (2,5,3,4) | 20 | 357 |
| 6 | (6,6,6) | 45 | 1,281 |
| 8 | (1,6,2,3) | 19 | 460 |

## S2. Structural and numerical memory

For Table S2, encode coordinate subsets by increasing bit masks from 0 to 2ⁿ−1 for n coordinates. For each sampled mode, draw n parent masks, then the number of scopes with `randrange(4)` and then the scope masks. Use `randrange(1 << n)` for each mask. Across all three rows of Table S2, 4,296 settings give 67,470 histories and 134,946 successor tests, including 100,188 with a reused mode. The 3,186 connections that require selection count terminal coordinates among 136,946 tests. Comparing each terminal coordinate to each initial coordinate gives 279,910 pair tests.

The unrestricted test of Proposition 5 constructs the quotient directly, including the one-state case of an empty ancestor set. For each of 4,096 ordered two-bit wirings it checks both modes at the boundary (19) and with uniform kernel mixture of weight 1/16. At each setting the 4,096 horizons split into 256 zero, 105 one, 42 two and 3,693 infinite. These projection tests are separate from the history and successor counts in Table S2.

### Two distinct samples of 240 systems

For each system start at state 0 of three states. Draw all modes before the transitions. In each mode draw n parent sets with `choices(subsets, k=n)`, where `subsets` follows the same bit-mask order. Draw the number of scopes with `randrange(4)` for the certificates or `randrange(3)` for Corollary 8, then the scopes with `choices` using that count. These draws allow repeats. If trimming gives the empty graph, redraw the transition table alone. This happened five times for the certificates and 20 times for Corollary 8.

Count one restriction per cyclic strongly connected component, even if that component is the whole retained graph. The middle three columns count systems grouped by their number of cyclic components.

| Test | One | Two | Three | Restrictions |
|---|---:|---:|---:|---:|
| Three modes, seed 197711 | 205 | 28 | 7 | 205 + 2 × 28 + 3 × 7 = **282** |
| Two modes, seed 17041 | 211 | 28 | 1 | 211 + 2 × 28 + 3 × 1 = **270** |

**Section VI certificates.** The exhaustive part comprises 212 × 16 = 3,392 one-bit systems and 4 × 36² = 5,184 two-coordinate systems. The three-mode sample adds 240 systems and 141 + 141 restrictions for two and three bits, respectively. Among 8,576 + 240 + 282 = **9,098** cases, 1,468 windows are zero, 2,607 are positive finite and 5,023 are infinite. The directed-path check covers 8,576 + 19 = 8,595 cases with at most one parent per coordinate and at most one coordinate per scope. The verifier rejects all 13 altered certificates.

**Corollary 8.** The lists (2,2), (2,3), (3) give 162, 56 and 52 restrictions, respectively. We compare the full, marginal and graphical windows for all 240 + 270 = **510** cases at both settings, yielding 1,020 comparisons. This separate experiment contributes no cases to the 9,098 above.

## S3. Deterministic cycle and entry choices

1. Order vertices lexicographically by history and then state. For each starting pair keep the least legal origin state.
2. For the chosen extremum initialize every scale to one. Perform one fewer simultaneous updates than there are vertices, allowing the current value at each update. Retain equality edges of (15) for the cycle search.
3. Start at the least vertex among the cyclic strongly connected components of this equality graph. Within its component follow the least available label until a vertex repeats. Keep the cycle between the two visits.
4. Search from all ordered starting pairs by breadth-first search on **all** retained edges in increasing label order. Stop at the first vertex of the chosen cycle removed from the queue. Rotate the cycle to begin there.

The survey covers both extrema on each of the 954 two-state systems with finite cycle memory. Among the 1,908 certificates, 178 require entry beyond the initial history. Of these, 41 use a strict edge. The output calls equality edges *tight*. At the computed scales the 41 cases split as follows.

| Cases | Reachability using equality edges alone |
|---:|---|
| 8 | Another path reaches the selected cycle. |
| 11 | A different optimal cycle is reachable, but the selected one is inaccessible. |
| 22 | No optimal cycle is reachable. |

Thus the selected cycle is inaccessible in 11 + 22 = **33** cases. The **22** cases are independent of the cycle choice at these scales. A walk of equality edges as long as the number of vertices exists from an initial vertex exactly when an equality cycle is reachable. The code checks this criterion separately.

The 5,082 labeled simple cycles in Corollary 1 count rotations once. Exponents 0, 1, 2 and 3 account for 580, 3,924, 420 and 158 cycles, respectively. The 18,044 finite paths count distinct automaton starts separately.

### Table S4 and Section VIII

For the 318 two-state systems with infinite cycle memory, history lengths 0, 1 and 2 settle common stabilization in 244, 300 and 318 systems and uniform exponential decay in 150, 300 and 318. At length two, 200 admit a common stabilizing schedule and none has uniform decay. The lower-rate interval collapses in 212 systems and the upper-rate interval in none. Both widths remain positive in **106** systems, yet both decisions are settled in each.

An independent test on the original automata gives 94 of 150 systems for pair 3 and 106 of 168 for pair 4 admitting common stabilization. The prefix check compares induced 1-norms over 2,338,342 length-14 words counted once per system. The cycle argument proves the infinite-horizon result. For the diagonal examples after Corollary 1 and in Remark 2, both intervals are [1/2,1] and [1/2,2], respectively, at every length tested from zero to four.

## S4. Timing and constrained components

Table S5 covers 81 + 6,561 binary assignments. Enumeration through length seven includes proper powers and detects reversals in 1,774 assignments. Theorem 7 constructs primitive pairs in 4,690 assignments, including 2,916 missed by the length limit.

The separate 155 least-period tests use all 81 binary assignments at history length one, 12 prescribed tables and the 62 sampled tables above. At each of the four sampled sizes, let i and j be the first and last symbols of a block, numbered from zero. The three prescribed multipliers are 1+j, (1+i)/(1+j), and 5/4 for i=j or 3/4 otherwise. For each successful pair of common length n and threshold factor K, check every remainder from 0 to n−1. Construct words at the distinct lengths in {n, Kn, Kn+1, (K+1)n−1, (K+1)n, (K+2)n+2}.

Of 126 assignments with unequal gains, 86 allow reversal. Six pairs already straddle one, 35 require a common cycle of gain below one and 45 require a common cycle of gain above one. The check tests all 3,415 remainders and constructs 498 representative primitive pairs. The two words at each period have equal cyclic counts. The common counts can change with the period.

### Corollary 9

The 81 two-state partial tables with both starts and history length one give 95 cyclic components and 2,907 assignments. Each additional table below starts at state zero and adds one cyclic component. Rows are states in increasing order. Each pair gives destinations for modes 0 and 1, with a dash for an undefined transition.

| Constraint | Transition rows | History length | Assignments |
|---|---|---:|---:|
| Runs of ones have length exactly two | (0,1), (–,2), (0,–) | 1 | 81 |
| Forbid 11 | (0,1), (0,–) | 2 | 243 |
| Alternate, first mode 0 | (1,–), (–,0) | 2 | 9 |

Within a component, states with the same history and next mode share the multiplier. Across 98 components, counts determine growth in 1,132 of 3,240 assignments. The remaining 2,108 admit unequal gains at equal counts, including 976 with a strict reversal.

## S5. The delayed Boolean cascade

For each common input and each current state in (A, C, B) order, the check enumerates 20 joint rule choices. The first two bits copy the input and the current A, respectively, with probability 9/10 each and complement them otherwise. The third bit chooses among 0, 1, B, A and C with probabilities (2, 2, 2, 1, 1)/8. The three choices are independent. Summing outcomes and multiplying by the current reproductive weight recovers all 128 entries of the two update matrices scaled by 3,200.

For each input pair ij, the second multiplier at a pure start is 11/8 when the initial A equals j and 3/8 otherwise. Every infinite admissible schedule contains a recurrent pair. Since the entering composition is unrestricted in the window test, the unit gap rules out a one-step cycle window. The eight triples give the two-step upper bound in (32), so both growth windows equal two for every automaton admitting an infinite schedule.

The 255 products through length seven give 1,020 hidden-bit comparisons. Either fixed first mode has worst multiplier 3/2. Choosing the less frequent value of C after observing the composition reduces the worst first multiplier to 7/8. The extremal asymptotic rates in Table S6 are unchanged by feedback.

The minimum rates per update are 0.475 without restrictions, approximately 0.660135 with 11 forbidden and 1.275 under forced alternation. Both initial phases are allowed for the S5 alternation test. Read the printed prefix once and repeat the period indefinitely. For example, `prefix 00 repeat 1100` generates 00110011… as in Table S6. Cyclic rotations preserve the asymptotic rate, although the first-period gain can depend on entry.

Of 32,768 binary words of length 15, 378 have the specified pair counts. The classes indexed by the cyclic count of 001 have sizes 15, 120, 180, 60 and 3. The three words in the last class are proper powers. The other 375 words are primitive.

For Fig. S1 the visible box has two A probabilities, four C probabilities and four weights. Each of the eight mode triples is tested at all 1,024 corners. The exact ranges are [191,217]/160 for a match and [63,89]/160 for a mismatch between first and last modes. The maximum change in the probability of C = 1 is 9/200 and in a multiplier is 13/160. The hidden-bit contrast remains at least 1/8 per update.

Each bar uses the product of the individual edge bounds. Shared parameters can prevent simultaneous attainment. For example, the multipliers for 000 and 001 depend on the same probability of C = 1 with opposite slopes. The code verifies all five bars by exact power comparisons on a grid of spacing 0.000001. Lower endpoints round down, upper endpoints round up and nominal markers round to the nearest grid point.
