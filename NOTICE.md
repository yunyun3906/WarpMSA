# WarpMSA attribution and license

WarpMSA 0.3.0-dev is distributed under the **GNU General Public License, version 3 only** (SPDX `GPL-3.0-only`), without warranty. See [LICENSE](LICENSE). The developers consulted the upstream implementations described below. No upstream endorsement is implied.

## Exact

The compatibility target is the default protein single-linkage workflow in [FAMSA 2.8.22](https://github.com/refresh-bio/FAMSA/tree/5101541c951892ab5dac63c26a91ae89c2d67119). WarpMSA follows its LCS distance, single-linkage rules, gap and substitution scores, tie priorities, refinement conventions and output order.

The [upstream scoring header](https://github.com/refresh-bio/FAMSA/blob/5101541c951892ab5dac63c26a91ae89c2d67119/src/core/scoring_matrix.h) states that FAMSA is distributed under GNU GPL version 3 and credits the following authors.

> Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys

The original WarpMSA 0.1.0 header was converted from the 24 × 24 table called PFASUM43 in that source. This version regenerates [the compatibility table](src/pfasum.hpp) from an archived quarter-bit PFASUM40 decimal table plus a stop-symbol convention. All 576 cells agree with the original WarpMSA header and with the 40-labelled slice of [DECIPHER, 2017](https://github.com/bioc/DECIPHER/blob/64bb3997792504e28b165bb0bb67f1ec04a88341/data/PFASUM.RData). See [score generation](docs/SCORES.md) and the [archive repository license](third_party/benchmarking_xGPR.LICENSE). DECIPHER declares GPL-3. The original data archives are not bundled. No change of third-party licensing is asserted.

The CUDA Prim backend continues this project's earlier GPL-3.0-only guide-tree implementation, famsa-exact v7.1. WarpMSA 0.1.0 retained that header and added device detection. The standalone engine implements CPU and CUDA trees, Cartesian tree conversion, vectorized profile DP, checkpoint traceback, delayed row projection, sparse refinement, task scheduling and compressed I/O.

## Accurate and experimental Blocks

These modes use the five-state amino acid HMM family and numeric parameters of [MUSCLE 5.3](https://github.com/rcedgar/muscle/tree/2cf9d33078c9a85697e38a6f3ad827e6862420df), Robert C. Edgar, GNU GPL version 3. The [emission generator](tools/emissions.py) expands the triangular data in [defaulthmmparams.cpp](https://github.com/rcedgar/muscle/blob/2cf9d33078c9a85697e38a6f3ad827e6862420df/src/defaulthmmparams.cpp) into [a symmetric joint table](src/emissions.hpp). The transition parameters appear in [posterior.hpp](src/posterior.hpp). The [upstream license](third_party/MUSCLE-5.3.LICENSE) is included.

Changes in the preview dated 2026-12-30 include likelihood-ratio HMM sweeps, diagonal normalization, sparse chain alignment, CPU and CUDA consistency updates, concurrent refinement, subtree projection, revised Exact score bounds and stricter gzip processing. Guide ordering, duplicate handling, nonstandard symbols, refinement proposals and floating-point details can differ from MUSCLE. See [source provenance](docs/PROVENANCE.md).

## Methods and related work

- [FAMSA (2016)](https://doi.org/10.1038/srep33964) and [FAMSA2 (2026)](https://doi.org/10.1038/s41587-026-03095-3) describe the protein alignment methods behind Exact. WarpMSA does not implement medoid clustering.
- [PFASUM (2017)](https://doi.org/10.1186/s12859-017-1703-z) describes the substitution matrices.
- [ProbCons (2005)](https://doi.org/10.1101/gr.2821705), [MUSCLE 5 (2022)](https://doi.org/10.1038/s41467-022-34630-w) and [QuickProbs 2 (2017)](https://doi.org/10.1038/srep41553) provide context for probabilistic alignment and parallel consistency.
- Related techniques include [MUSCLE e-strings](https://pmc.ncbi.nlm.nih.gov/articles/PMC517706/), [Parasail SIMD alignment](https://doi.org/10.1186/s12859-016-0930-z), [reduced-space traceback](https://pmc.ncbi.nlm.nih.gov/articles/PMC2668612/) and [TWILIGHT](https://github.com/TurakhiaLab/TWILIGHT).
