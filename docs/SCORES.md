# Rebuilding the compatibility scores

Exact targets the default single-linkage output of FAMSA 2.8.22. WarpMSA 0.1.0 converted the table named PFASUM43 in that upstream release. In 0.3.0-dev, a separate PFASUM archive supplies the same 576 integer scores. The two archives label the matching values differently. The comparison below documents the numbers and their sources.

## Sources and transformations

1. Keul, Hess, Goesele and Hamacher describe [PFASUM](https://doi.org/10.1186/s12859-017-1703-z). The paper's Figure S3 contains an integer PFASUM43 table. It cannot supply the precision required here. The original decimal download was unavailable during the audit.
2. The generated header uses [the archived PFASUM40 decimal file](https://github.com/Wang-lab-UCSD/benchmarking_xGPR/blob/6ec251a65da302e13c221d12bb1fbb9058358f05/data_preprocessing_scripts/protein_tools/pssm_encoder/pfasum_matrices/PFASUM40.mat) at commit 6ec251a65da302e13c221d12bb1fbb9058358f05. It is a third-party archive, with a [repository license](../third_party/benchmarking_xGPR.LICENSE). The file specifies quarter-bit units and four decimal places. Select the 23 symbols ARNDCQEGHILKMFPSTWYVBZX, retaining X and removing J. Multiply by 3/4 to convert quarter-bit units to third-bit units.
3. The archive does not contain the stop symbol. The explicit compatibility convention is −11 third-bit units for stop against a residue and +13 for stop against stop. These constants are verified in a separate 2017 data object.
4. Multiply the third-bit scores by 1,000. Use decimal rounding with ties away from zero. For example, A/A becomes 4.8039 × 0.75 × 1000, which rounds to 3603. T/Y and Y/T both require −1508. At the half-way boundary a binary floating-point approximation can round to −1507.
5. The second reconstruction uses [DECIPHER's 2017 PFASUM array](https://github.com/bioc/DECIPHER/blob/64bb3997792504e28b165bb0bb67f1ec04a88341/data/PFASUM.RData). It stores third-bit units, also includes J, and supplies the stop row and column. Select the slice labelled 40 and recover six decimal places before scaling. Its 576 integer values agree with the first reconstruction and the original WarpMSA 0.1.0 header. Selecting the slice labelled 43 agrees on just 46 stop-related entries, with zero matches among the other 529 cells. This is a numerical comparison of pinned data releases.

## Reproduction

Normal builds use the committed header. No download, R installation, FAMSA source, external score file or Python interpreter is required to build the executable. To reproduce the header, use Python 3.10+ and one of the two verified input files. The tool rejects unknown input hashes, refuses to overwrite an output, and checks the comparison target only after constructing the proposed matrix.

```bash
python3 tools/rebuild.py --source /path/to/PFASUM40.mat --out local.hpp --compare src/pfasum.hpp
cmp local.hpp src/pfasum.hpp
python3 tools/rebuild.py --source /path/to/PFASUM.RData --out cross.hpp --compare src/pfasum.hpp
python3 tests/score_contract.py
```

The alternative header has a different provenance comment. The numeric matrix is identical. The pinned downloads and SHA-256 digests are specified in [tools/rebuild.py](../tools/rebuild.py). This audit does not establish that the data have been relicensed. The project retains GPL-3.0-only and identifies the previous source relationship in [NOTICE.md](../NOTICE.md).
