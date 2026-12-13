# Root network sources and adaptation

## Published rules and cell profiles

The endogenous rules and the four expected cell profiles are adapted from Gustavo Arellano, Julián Argil, Eugenio Azpeitia, Mariana Benítez, Miguel Carrillo, Pedro Góngora, David A. Rosenblueth and Elena R. Alvarez-Buylla, [“Antelope”: a hybrid-logic model checker for branching-time Boolean GRN analysis](https://doi.org/10.1186/1471-2105-12-490), *BMC Bioinformatics* **12**, 490 (2011). See the logical equations on [pp. 6–7](https://pmc.ncbi.nlm.nih.gov/articles/PMC3316443/pdf/) and Table 2 on p. 7. The biological network builds on [Azpeitia et al. (2010)](https://doi.org/10.1186/1752-0509-4-134).

© 2011 Arellano et al. The publisher is BioMed Central Ltd. The cited article is available under [Creative Commons Attribution 2.0 Generic](https://creativecommons.org/licenses/by/2.0/). This attribution applies to the source material used in the model, profiles and the diagram in article Figure 2. It does not assign a license to the entire computational package.

## Implementation and changes

We evaluated the endogenous update equations to construct [eight local truth tables](switched_root.json). The published equations copy the previous auxin value. Here the current broadcast input sets auxin at every update, outside the eight-bit state. The updates are synchronous. The labels `AUXINS`, `IAA` and `WOX` denote auxin, Aux/IAA and WOX5. The independent bit errors and PLT-dependent reproductive weights in the noisy calculation are illustrative assumptions.

The [calculation](root_network.py) compares the four high-auxin fixed points with the expected profiles in Table 2 of Arellano et al. The stored profiles use binary strings in the order PLT, auxin, ARF, Aux/IAA, SHR, SCR, JKD, MGP, WOX5. Figure 2 of the article traces the delay to PLT and reports the PLT, WOX5 and MGP coordinates for QC and CEI. Its layout and graphics were drawn for this study.

## Comparison with an external encoding

For comparison we checked the [PyBoolNet model](https://github.com/hklarner/pyboolnet/blob/3394310d07e3e25810a828d8da4f6d7241115113/pyboolnet/repository/arellano_rootstem/arellano_rootstem.bnet) from the PyBoolNet collection. See [Klarner, Streck and Siebert (2017)](https://doi.org/10.1093/bioinformatics/btw682). That encoding fixes auxin at one. Supplying the same external auxin value to both implementations, we found identical parent sets and identical endogenous updates for both inputs at all 256 states. All 4,096 output bits also agreed with the independent equations in [the root-path checker](root_pathway.py).

The external encoding is cited for comparison. The calculation uses only the local tables and independent equations. For each input in order 0, 1, it evaluates all states in ascending binary order and compares all eight coordinates. The SHA-256 digest of the 4,096 successor bits, each stored as a single byte, is `b3d04dc3c401d792f077cef97604ff367c457d95d8491ec379b3105033338aa6`.
