# WarpMSA 0.3.0-dev for agents

Use WarpMSA to align a supplied set of unaligned protein sequences on Linux. No external aligner, network call or database is needed. It does not search for homologs. See [README](README.md) for build requirements and [RESULTS](RESULTS.md) for benchmark definitions.

## Choose before running

| Request | Command after building | Expected behavior |
|---|---|---|
| Default MSA, large input or FAMSA default compatibility | `./warpmsa -t 6 in.fa exact.fa` | Exact on CPU |
| Same goal, NVIDIA GPU allocated | `./warpmsa-gpu --auto -t 6 in.fa exact.fa` | Exact chooses a CPU or GPU guide tree |
| Probabilistic alignment on a small input | `./warpmsa --accurate -t 6 in.fa accurate.fa` | Accurate on CPU, different alignment allowed |
| Explicit request for CUDA consistency | `./warpmsa-gpu --accurate --gpu -t 6 in.fa accurate.fa` | Only the consistency step can run on CUDA |
| Newick tree only | `./warpmsa --tree -t 6 in.fa guide.nwk` | Distinct sequences and unique simple labels required |

Use `make` for CPU. For a CUDA toolkit in `/usr/local/cuda` and an RTX 3090, use `make gpu CUDA_HOME=/usr/local/cuda ARCH=86`. Adapt those two variables to the assigned machine. Build on the execution host or choose an appropriate compiler target. Run `make check check-scores check-accurate` for CPU tests and `make check-gpu` with the same CUDA variables for device tests.

- Choose a positive thread count from the allocation. The examples use six. Both an omitted `-t` and `-t 0` select available CPUs, up to 256. Specify `-t 1` for the old 0.1.0 default.
- Exact targets FAMSA 2.8.22 default single linkage. Keep headers, order and thread count fixed for comparisons. Require `--gpu` in Exact if a GPU tree is mandatory, then confirm `backend=gpu` on stderr.
- Accurate requires at most 512 distinct sequences and 8,192 residues per row. Additional [work and memory limits](docs/ACCURATE.md#resource-guards-and-switches) apply. A limit error is a failed request. Never silently change modes, discard records or split a family to get around it.
- In Accurate check for `mode=accurate` and the actual `backend=cpu` or `backend=cuda-consistency`. Even a CUDA request can have no consistency work on a trivial input.
- `--accurate-blocks` is a separate experiment. Use it only on explicit request. `--no-refine` can change both modes' output.

## Invocation and verification

Use a real input path, preserve headers and order, and choose a fresh output path. Plain or gzip FASTA is accepted. The output suffix `.gz` or the flag `--gzip` enables compression. Read all gzip members. Passing `-` as the destination streams to stdout. Diagnostics go to stderr.

```python
from pathlib import Path
import subprocess

binary = Path("./warpmsa").resolve(strict=True)
source = Path("in.fa").resolve(strict=True)
target = Path("exact.fa").absolute()
completed = subprocess.run(
    [str(binary), "-t", "6", str(source), str(target)],
    stderr=subprocess.PIPE, text=True, check=True,
)
print(completed.stderr)
```

1. Check exit status and output integrity. A failed write may leave a partial file. Preserve it and use a different path for a retry.
2. For an MSA, check record count, header order, equal row widths, absence of all-gap columns and recovery of each ungapped sequence. Case-only duplicates can inherit the first representative's spelling. Flag `duplicate_case_changes` if case matters.
3. Report program version, mode, requested threads, actual backend and output path. For benchmarks keep external process time separate from internal stage timers.
4. For an Exact compatibility claim, compare decoded FASTA byte for byte against FAMSA on the identical input and thread count. For an Accurate quality claim use reference scores. Keep results from different modes, hardware and builds separate.
