# Input timing and population growth reversals in probabilistic Boolean networks

Jiahao Wu, Zicong Xia and Amol Yerudkar

The calculations test how the order of a common input changes population growth. They reproduce the memory horizons, constrained schedules, growth reversals and numerical comparisons in the article and its *Computational notes* (Supplementary material S1).

## Run the calculations

Use Python 3.11 or later with NumPy. From the repository root, run

```sh
python -m pip install numpy
python validate.py
```

Once NumPy is installed, the calculations run offline. A successful run ends with **Passed 18 studies and 8 additional checks.** The program first verifies the seven data files. It then runs each calculation in a separate process and stops with a nonzero exit code if a check fails. The graphical searches and exact mass products take the most time.

To retain the computed values, run the following command in place of the second command above. Choose a new filename.

```sh
python validate.py --report results.json
```

The JSON keys match the calculation names printed during the run. The report gives the horizon counts, exact ratios, numerical bounds and timing summaries. The default command leaves the repository unchanged.

## Find a result

The study and check numbers below follow the order printed by the program. Figures and tables in the Computational notes carry the prefix S.

| Calculation | Article | Computational notes | Studies | Additional checks |
| --- | --- | --- | --- | --- |
| Root profiles, pathway memory and numerical ranks | Sections 2 and 4, Figure 2 | p. 1 | 1, 16 | 2 |
| Cascade, hidden coordinate and selection | Sections 2–5, Figures 3–5 | p. 1 | 2–5, 11 | 1 |
| Graphical horizons and timing comparison | Section 5 | pp. 1, 5, 8, Table S5 | 4, 5 | 8 |
| Rational draws, exceptional reset and numerical horizons | Section 5.3 | pp. 1, 5 | 6, 7 | 6 |
| Finite-history growth bounds | Section 6 | p. 2 | 8, 16–18 | 1 |
| Cycle extrema, perturbations and finite words | Sections 7.1–7.3, Figure 6 | pp. 2–3, Figure S1 and Table S1 | 9, 10, 16 | 1 |
| Timing at fixed mode frequency | Section 7.4, Figure 7 | p. 2 | 12, 13, 18 | — |
| Growth at fixed cyclic counts and shortest reversal periods | Section 7.5, Figure 1 | pp. 4, 6–7, Figure S2 and Tables S2 and S4 | 14, 15, 18 | 1, 7 |
| Common random input | Section 7.5, Example 32 | p. 5, Table S3 | — | 5 |
| Self-copy and finite-window errors | Section 8 | pp. 1–2 | — | 3, 4 |

## Data and interpretation

- [Rational draws](validation/horizons/draws.csv) give seeds, local table numerators and expected horizons. The calculations regenerate 3,445 entries across 125 draws and check all 250 horizon decisions. Five growth queries reached a time limit. Their infinite horizons follow from constant-mode certificates.
- [Benchmark observations](validation/structural/runs.csv) contain 380 process records in seconds. The identifiers `pair`, `antichain` and `exterior` correspond to Pair, Support and Compound. Each method–instance combination has one warm-up and three measured runs. The timing table uses medians over the 19 shared cases. Nine storage exclusions and one timeout leave Compound unresolved. The 32 extra runs without preliminary tests are excluded from the table. Validation recomputes the summaries from the recorded observations without measuring new runtimes.
- [Cascade matrices and initial populations](validation/control/input.json) determine finite-word masses. The [phase costs](validation/optima/transients.dat), [fixed-count curves](validation/examples/trajectories.dat) and [two-chain curves](validation/examples/matched_schedules.dat) are checked against the model calculations. For the period-15 schedules, the growth factors are 1.117724 and 0.753023 per update. These are asymptotic factors. The first period can depend on the initial composition.
- [Root truth tables](validation/examples/switched_root.json) encode the eight synchronous updates. The [source and adaptation record](validation/examples/PROVENANCE.md) explains the external auxin input, illustrative weights, cell profiles and attribution. The full-state ranks use the relative singular-value threshold specified in the notes. The quotient rank checks use exact arithmetic.
