# WarpMSA

WarpMSA aligns protein sequences on Linux using a multicore CPU and, optionally, an NVIDIA GPU. It runs independently and aims to reproduce the default single-linkage alignments of [FAMSA 2.8.22](https://github.com/refresh-bio/FAMSA/tree/5101541c951892ab5dac63c26a91ae89c2d67119).

Give it an unaligned protein FASTA file. It builds a guide tree, aligns the sequences, refines small alignments and writes aligned FASTA in the original row order. No database, trained model or family-specific setup is required.

[Benchmarks](RESULTS.md) · [How it works](docs/ALGORITHM.md) · [Guide for agents](README_LLM.md) · [Attribution](NOTICE.md)

## Quick start

Build on the Linux x86-64 machine where you plan to run WarpMSA. You need GNU Make, a C++20 compiler with OpenMP and the zlib development files. We tested GCC 13.3. On Ubuntu, the packages are `build-essential` and `zlib1g-dev`.

```bash
make
./warpmsa -t 6 proteins.fa aligned.fa
```

Replace `proteins.fa` with your input. Choose a **new output path** for every run. WarpMSA reads plain or gzip FASTA automatically. An output ending in `.gz` enables compression.

To try it without a dataset, run `make check` with Python 3.9+ installed. It runs the C++ checks and generates a temporary example.

### Optional CUDA build

Use a CUDA toolkit with `nvcc` and the static CUDA runtime. This example targets an RTX 3090 with CUDA 12.8. Set `ARCH` to your GPU's compute capability without the decimal point and set `CUDA_HOME` to your toolkit directory.

```bash
make gpu CUDA_HOME=/usr/local/cuda ARCH=86
./warpmsa-gpu -t 6 proteins.fa.gz aligned.fa.gz
```

The CUDA build chooses a guide-tree backend automatically. Small jobs usually stay on the CPU. Look for `backend=cpu` or `backend=gpu` on standard error. Progressive alignment and refinement run on the CPU. Use `--gpu` to require CUDA or `--cpu` to force a CPU tree. To verify the GPU path, run `make check-gpu` with the same build variables.

## Performance

The E3 research build produced byte-identical FASTA files to FAMSA 2.8.22 on all inputs in these tests. Times include process startup, alignment and file I/O.

| Workload | Threads | Guide trees | FAMSA 2.8.22 | WarpMSA | Speedup |
|---|---:|---|---:|---:|---:|
| 386 BAliBASE files | 1 | CPU | 101.04 s | 49.08 s | **2.06×** |
| 390 extHomFam prefixes, up to 2,048 rows each | 6 | CPU | 91.00 s | 37.01 s | **2.46×** |
| 12 full extHomFam families, 153,391 rows in total | 6 | 9 GPU, 3 CPU | 28.70 s | 10.60 s | **2.71×** |

We used Xeon Gold 6342 CPUs and one RTX 3090 for the GPU runs. The first two rows sum single runs. The last sums the median of three runs per family. FAMSA also wrote timing statistics. On the full families, WarpMSA used more peak host memory (194 vs 145 MiB) and up to 274 MiB of sampled GPU memory.

These measurements test output compatibility and speed on specific workloads. Biological accuracy against reference alignments requires separate evaluation. See [full results](RESULTS.md) for individual families, memory, timing details and limitations.

## Using the research preview

- Use nonempty, ungapped protein sequences with distinct FASTA headers. Preserve headers, row order and thread count when comparing alignments. Refinement can depend on all three.
- Refinement runs by default for 2–1,000 distinct sequences. `--no-refine` can change the result. Some duplicate sequences inherit the first copy's letter case.
- `./warpmsa --tree proteins.fa guide.nwk` exports only the guide tree. Supply distinct sequences and simple, unique labels.
- Run `./warpmsa --help` for options. Check the [input restrictions and build notes](docs/ALGORITHM.md) before a large run. This preview supports the single-linkage workflow only.

## License and credit

[GPL-3.0-only](LICENSE). WarpMSA builds on the [FAMSA](https://doi.org/10.1038/srep33964) and [FAMSA2](https://doi.org/10.1038/s41587-026-03095-3) methods. See [NOTICE.md](NOTICE.md) for the scoring matrix, software provenance and references.
