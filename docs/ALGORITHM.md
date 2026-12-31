# How Exact works

Exact takes the members of a protein family as input. Every family uses the same scoring and routing code. The compatibility target is the default single-linkage workflow in FAMSA 2.8.22. See [Accurate](ACCURATE.md) for the probabilistic mode, [provenance and references](../NOTICE.md) and [benchmark scope](../RESULTS.md).

## Input and output

- Supply one or more ungapped, nonempty FASTA records. A header starts with `>` and has a nonempty label. Sequence lines accept `ARNDCQEGHILKMFPSTWYVBZX*U` in either case. Use no spaces, dots or gap characters within a sequence. Empty lines are skipped. Input compression is detected from the file contents.
- The parser allows up to 10,000,000 input rows and 1,000,000 symbols per row. These are parser guards, far beyond the sizes established by the [benchmarks](../RESULTS.md). Algorithmic work, integer representations, memory and output size can be limiting much earlier.
- The program treats U as X for scoring and rejects duplicate groups containing a U/X collision. Exact conservatively rejects a block of 64 identical standard amino acids starting at zero-based offset 64, 128, … if another residue follows the block. This avoids a known ambiguity in the reference multiword LCS carry behavior.
- Use unique labels. During refinement, distinct representative rows must have distinct full headers. Tree export additionally requires unique sequences and restricts labels to ASCII letters, digits, dots, underscores and hyphens.
- Alignment output preserves row order and wraps at 60 characters. Case-only duplicates can share the first representative's letter case. Check `duplicate_case_changes` if you use lowercase masking. Gzip output consists of ordered, independent members.
- Supply a filesystem path as input. The output can be a new filename or `-` for stdout. Named files use exclusive creation. Shell redirection can overwrite an existing file. Diagnostics go to stderr. An I/O error may leave a partial file, so check the exit status.
- The default `-t 0` uses the Linux CPU affinity count, with hardware concurrency as a fallback and a limit of 256. Specify a positive thread count for comparisons. Version 0.1.0 defaulted to one thread.

## 1. Group rows and choose a guide-tree backend

[Input handling](../src/main.cpp) sorts encoded rows by decreasing length, then by the protein alphabet. Stable grouping retains the first representative. Only unique rows enter tree construction.

[Automatic routing](../src/dispatch.hpp) receives the number of distinct rows, maximum length, sum of lengths, sum of 64-bit word counts, and a compile-time CPU capability flag. It cannot see the filename, headers, family name or residue strings. CUDA availability is checked separately.

| Setting | Behavior |
|---|---|
| `--auto` | CPU by default. In a CUDA build, consider GPU for 4,096–4,194,303 unique sequences of at most 2,304 residues each. |
| `--cpu` | Run the CPU tree in either build. |
| `--gpu` | Require the CUDA tree with at least two distinct sequences. The same upper bounds apply. |

When the eight-way CPU panel fits the length and storage limits, automatic routing also requires a work estimate of at least 10 billion before selecting a GPU. The estimate is half the product of total length and total word count. This threshold is empirical and reflects tests with six threads and one RTX 3090. GPU key space, index capacity and available memory impose further limits. A GPU failure after selection stops the run. Check `backend` in stderr to see the actual choice.

## 2. Build the single-linkage tree

For lengths *m* and *n* and longest common subsequence length *L* above zero, the distance is `(m + n - 2L)^0.75 / L`. Only the 20 standard amino acids match in LCS. For zero matches the implementation uses the largest representable double below `DBL_MAX`. When distances tie, Prim's algorithm prefers the lexicographically largest ordered pair of endpoint IDs, with the smaller ID first.

[CPU tree construction](../src/tree.cpp) uses bit-parallel LCS and can batch eight target sequences on AVX-512. The [CUDA backend](../src/prim_device.cu) keeps the active Prim state on the device, ranking equal double distances together and encoding tie priorities in the comparison keys. A CPU recurrence rechecks every selected edge distance. This check alone cannot certify every unselected edge.

A monotone stack converts Prim's ordered edges to a Cartesian tree in linear time and space. The pairwise search can still require quadratic work in the number of sequences. The optional [Newick exporter](../src/newick.hpp) writes unit branch lengths to convey merge order. These are guide-tree branches, with no evolutionary distance interpretation.

## 3. Align profiles and project the rows

Each ready pair of children becomes a merge task. A worker can continue with a parent once both child profiles are complete. [Profile merging](../src/profile.cpp) updates column counts, gap classes and scores without inserting gaps into every sequence at each step. The engine stores merge paths and projects positions down the completed tree once.

[Three-state dynamic programming](../src/dp.cpp) distinguishes residue matches and two gap directions. The [AVX-512 implementation](../src/simd.hpp) subtracts cumulative gap extension penalties to express horizontal dependencies as a prefix maximum. Tie handling must preserve the same traceback as the scalar implementation. The `--scalar` option disables this vectorized profile path only.

Full traceback uses approximately one byte per cell plus possible padding. The default `--trace-limit` is 16,777,216 bytes. Above the threshold the scalar solver can store checkpoint rows and recompute stripes on demand. The threshold guides individual DP decisions. It does not cap total process memory. Parallel workers, row buffers, profile storage, checkpoints and refinement need additional memory.

## 4. Refine small alignments

For 2–1,000 distinct rows, [refinement](../src/refine.cpp) orders representatives by label, proposes two-way partitions and accepts a changed alignment if its score is at least as high. The implementation caches [sparse residue positions](../src/partition.hpp) until a change is accepted and uses [column bit sets](../src/gapopt.cpp) to evaluate exchanges of adjacent blocks. It can skip expansion when neither side changes.

[Scoring](../src/score.cpp) tracks the start of every active gap interval with a Fenwick tree. At the end of a gap spanning columns *l* through *r*, any row whose active gap began at or before *l* covers the entire interval. If there are *C* such rows, this gap contributes *N − C* openings across *N* rows. All gaps ending at a given column are queried before any are removed. The score sweep uses **O(N + W)** auxiliary space for width *W*, excluding the alignment and profiles.

The thread count can affect refinement. A split of width at least 256 with two or more requested threads uses full DP where the serial branch may use guided realignment. Keep thread count, labels and row order fixed for comparisons. Disabling refinement with `--no-refine` changes the requested workflow.

## Build and verification notes

As an alternative to Make, use CMake 3.20 or newer. Set `-DWARPMSA_OPENMP=OFF` for the C++ thread backend. To build the optional CUDA target, add `-DWARPMSA_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=86` for an RTX 3090. Adjust the architecture for other GPUs. CUDA tests require an available device.

```bash
cmake -S . -B out -DWARPMSA_NATIVE=ON
cmake --build out -j4
ctest --test-dir out --output-on-failure
```

For the Make CUDA build, `make check-gpu CUDA_HOME=/usr/local/cuda ARCH=86` tests the guide tree and Accurate consistency. Run it on the target device with the same settings used to build the binary.

The [quick start](../README.md) uses `-march=native`. For a portable x86-64 CPU build, use `make -B CXXFLAGS="-O3 -march=x86-64"`. Force a rebuild with `-B` whenever changing compiler flags, toolkit or target architecture. The default vectorized profile path requires AVX-512F, DQ, BW and VL. For an opt-in AVX2 profile kernel on AVX2-only builds, use -DWARP_ENABLE_AVX2_DP in CPPFLAGS or enable WARPMSA_AVX2_DP in CMake. The CPU binary has no CUDA dependency.

An optional research target, `make wave ARCH=86`, produces `warpmsa-wave`. Only `--gpu --wave-min CELLS` enables attempts to use [tiled GPU profile alignment](../src/wave.cu) in that binary. Other eligibility checks still apply. This path was off in the reported timing comparisons. `make check-wave ARCH=86` tests GPU paths against CPU calculations on a compatible device.

Run `make check` for profile, score and generated CLI checks. To add a comparison against a separately installed official build, use a path to its executable.

```bash
python3 tests/smoke.py ./warpmsa --famsa /path/to/famsa
python3 tests/smoke.py ./warpmsa-gpu --gpu --famsa /path/to/famsa
```

The tests create temporary synthetic records. No benchmark inputs or reference executables ship with WarpMSA. For your own plain FASTA, choose fresh output paths and compare both programs directly.

```bash
./warpmsa -t 6 proteins.fa warpmsa.aligned.fa
/path/to/famsa -t 6 proteins.fa reference.aligned.fa
cmp reference.aligned.fa warpmsa.aligned.fa
```

## Changes in 0.3.0-dev

The original 64 MiB mask estimate is retained as part of the automatic GPU choice. Actual CPU execution budgets at most 1 GiB for the panel masks alone and computes the word count from the longest lane of each panel. Thus a CPU reference can remain vectorized on larger inputs. Other allocations are additional.

For large profile merges let C bound the absolute substitution score, the gap penalties and the opening-to-extension correction. The fixed matrix has maximum magnitude 20405. The code chooses the maximum of 32768 and the opening penalty magnitude. A residue can pay at most one score and one credit against each opposing row. Two gaps contribute zero. Thus an absolute path bound is 2 C times (live residues in A times row count in B plus live residues in B times row count in A). The implementation checks twice this bound against the separation of the finite and unreachable score ranges. It first uses a conservative width product, then counts actual live residues if necessary. Where only the refined bound passes, the scalar solver avoids the extra SIMD prefix terms. Otherwise supported compilers use signed 128-bit accumulation with the same recurrence and tie behavior. On unsupported compilers such a merge stops with an error. This reasoning assumes valid column counts and the fixed scoring convention.

The earlier guide and research-only GPU wave option concern Exact. See [the probability algorithm](ACCURATE.md) for the other modes.
