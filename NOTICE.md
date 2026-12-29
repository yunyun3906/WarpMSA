# WarpMSA attribution and license

WarpMSA 0.1.0 is a standalone research implementation of the default protein single-linkage workflow in [FAMSA 2.8.22](https://github.com/refresh-bio/FAMSA/tree/5101541c951892ab5dac63c26a91ae89c2d67119). The developers consulted the upstream source. WarpMSA uses the LCS distance, single-linkage rules, gap and substitution scores, tie priorities, refinement conventions and FASTA ordering of that workflow. It builds without any FAMSA headers, executables or libraries. No upstream endorsement is implied.

## Upstream material and changes

The upstream [scoring matrix header](https://github.com/refresh-bio/FAMSA/blob/5101541c951892ab5dac63c26a91ae89c2d67119/src/core/scoring_matrix.h) identifies the following authors and states that FAMSA is distributed under the GNU GPL version 3.

> Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys

[PFASUM43 in WarpMSA](src/pfasum.hpp) derives from the 24 × 24 table in that header. Each value was multiplied by 1,000 and rounded to the nearest integer with C++ round semantics. The 576 values were checked against the pinned source. The original PFASUM work is cited below.

Changes in this distribution, dated 2026-12-30, include a standalone command line, CPU and CUDA guide trees, Cartesian tree conversion, vectorized profile alignment, checkpointed traceback, delayed row projection, iterative refinement, task scheduling, gzip I/O and tests. The CUDA Prim code in `src/prim_device.cu` and `src/prim_device.h` continues this project's earlier guide-tree work. E3 adds size-based routing isolated from identifiers, sparse coordinates, bit-set gap exchange and blocked interval scoring. The release adds build targets, CLI validation and generated smoke tests.

WarpMSA is distributed under the **GNU General Public License, version 3 only** (SPDX `GPL-3.0-only`), without warranty. See [LICENSE](LICENSE). The compiler, OpenMP runtime, system zlib, optional NVIDIA CUDA toolkit and optional external comparator are provided separately by the user.

## References

- [FAMSA, Scientific Reports (2016)](https://doi.org/10.1038/srep33964) describes the progressive protein alignment method.
- [FAMSA2, Nature Biotechnology (2026)](https://doi.org/10.1038/s41587-026-03095-3) describes the later method and its scaling strategies. WarpMSA does not implement medoid clustering.
- [PFASUM, BMC Bioinformatics (2017)](https://doi.org/10.1186/s12859-017-1703-z) describes the substitution matrices.

Related techniques include [MUSCLE e-strings](https://pmc.ncbi.nlm.nih.gov/articles/PMC517706/), [Parasail SIMD alignment](https://doi.org/10.1186/s12859-016-0930-z), [reduced-space traceback](https://pmc.ncbi.nlm.nih.gov/articles/PMC2668612/) and [TWILIGHT](https://github.com/TurakhiaLab/TWILIGHT). WarpMSA makes no claim of priority for these general techniques.
