# Running WarpMSA from an agent

**Task.** Align a user-supplied set of unaligned protein sequences. The output is one aligned FASTA file. The program runs locally, uses no network service and needs no reference database. It does not search for homologs, infer structures or align pre-existing profiles.

## Pick a binary

Run commands from the repository root on Linux x86-64. Use an existing compatible build or build for the execution host. GNU Make, G++ with C++20 and OpenMP, and zlib headers and library are required. Python 3.9+ is only needed by the smoke tests.

| Condition | Build | Executable | Verification |
|---|---|---|---|
| CPU or no assigned GPU | `make` | `./warpmsa` | `make check` |
| Assigned NVIDIA GPU, CUDA toolkit and static runtime available | `make gpu ARCH=86 CUDA_HOME=/usr/local/cuda` | `./warpmsa-gpu` | `make check-gpu ARCH=86 CUDA_HOME=/usr/local/cuda` |

The values above are examples for an RTX 3090. Adapt them to the assigned device and toolkit. Use `make -B` with the same target and required variables after changing flags or architectures. The default host build uses `-march=native`. Avoid moving the binary between machines with different CPU features.

## Run

Pass the input and a fresh output path as separate arguments. Keep stderr for diagnostics. For instance, this Python call requests six threads. Select the count explicitly to match the allocation or comparator.

```python
from pathlib import Path
import subprocess

binary = Path("./warpmsa").resolve(strict=True)
source = Path("proteins.fa").resolve(strict=True)
target = Path("aligned.fa").absolute()
run = subprocess.run(
    [str(binary), "-t", "6", "--auto", str(source), str(target)],
    stderr=subprocess.PIPE, text=True, check=True,
)
print(run.stderr)
```

- Input is plain FASTA or gzip FASTA. Keep the original labels and row order. Never strip characters, rewrite IDs, deduplicate or change scoring options to get past an error without the user's approval.
- Both builds default to `--auto`. For a strict GPU request use `./warpmsa-gpu` and replace `--auto` with `--gpu`. Check for `backend=gpu` in stderr. A GPU tree leaves progressive alignment and refinement on the CPU.
- Use `--tree` only when the desired output is a plain Newick tree. It requires distinct sequences and unique labels matching `[A-Za-z0-9_.-]+`. Use `--no-refine` only for explicitly requested progressive-only comparisons.
- A `.gz` output suffix or `--gzip` produces concatenated gzip members. Use a reader that decodes all members, such as Python's `gzip.open`. A plain file ending in `.fa` is easiest to compare.

## Verify before reporting success

1. Check exit code zero and a nonempty output. A failed write may leave a partial file. Never treat file existence alone as success. Keep existing files and use a new destination for a retry.
2. For alignments, verify the input row count and header order, a single aligned width, no all-gap columns and matching ungapped residues. Compare ignoring case for duplicate groups. Flag `duplicate_case_changes` above zero if case carries annotation.
3. Report `--version`, thread count, `rows`, `unique`, `backend`, `refine`, `width` and the output path. Internal `total_s` excludes part of process startup and shutdown. Measure wall time externally for benchmarks.
4. For an equivalence claim, run the official FAMSA 2.8.22 default configuration on the same plain input with the same `-t`, labels, row order and a separate new destination. Compare the entire decoded FASTA. Report any mismatch without normalizing it away.

If the application rejects a request, surface its error along with the [documented limits](docs/ALGORITHM.md). The [results](RESULTS.md) describe the measured E3 workloads only.
