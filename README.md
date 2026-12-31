# WarpMSA

WarpMSA aligns protein sequences on Linux using a multicore CPU and an optional NVIDIA GPU. Give it an ungapped FASTA file and it writes an aligned FASTA in the original record order. Both modes run locally without an external aligner, a sequence database or a model download.

**0.3.0-dev · Research preview**  ·  [Benchmarks](RESULTS.md)  ·  [Reproduce a comparison](bench/README.md)  ·  [Agent guide](README_LLM.md)  ·  [License](LICENSE)

## Choose a mode

| Goal | Mode | Where the work runs |
|---|---|---|
| Align a large protein family or reproduce FAMSA 2.8.22 default single-linkage output | [Exact](docs/ALGORITHM.md), the default | CPU or CUDA guide tree, CPU profile alignment and refinement |
| Improve alignment quality on a small set, especially for remote homologs | [Accurate](docs/ACCURATE.md), add `--accurate` | CPU by default, with optional CUDA consistency |

**Exact** targets the reference program's output on supported inputs. **Accurate** uses a probabilistic model and can place gaps differently. It accepts up to 512 distinct sequences, subject to [additional limits](docs/ACCURATE.md#resource-guards-and-switches). The million-sequence tests used Exact.

## Quick start

On Linux x86-64, use GNU Make, G++ with C++20 and OpenMP, and the zlib development files. We tested GCC 13.3. On Ubuntu, install `build-essential` and `zlib1g-dev`. Run the following from the repository root on the target machine because Make uses `-march=native`.

```bash
make
./warpmsa -t 6 proteins.fa aligned.fa
```

For a small set where alignment quality matters most, try Accurate on the CPU first.

```bash
./warpmsa --accurate -t 6 proteins.fa accurate.fa
```

Use distinct FASTA headers and a **new output filename**. Gzip input is detected automatically. A `.gz` output suffix enables compression. Run `./warpmsa --help` for options or `make check check-scores check-accurate` for self-tests with Python 3.10+. The tests generate their own inputs.

**Upgrading from 0.1.0?** The default thread count changed from one to the CPUs available to the process, capped at 256. Pass `-t 1` to reproduce the old implicit setting. For comparisons, keep the thread count, headers and input order fixed. They can affect Exact refinement.

### Optional NVIDIA GPU

The example targets an RTX 3090 with CUDA 12.8. Adjust the toolkit path and `ARCH` for your GPU. The build needs `nvcc` and the static CUDA runtime.

```bash
make gpu CUDA_HOME=/usr/local/cuda ARCH=86
./warpmsa-gpu -t 32 family.fa family.aligned.fa
```

Exact selects the guide-tree backend automatically. Check `backend=cpu` or `backend=gpu` on stderr. Use `--gpu` to require a GPU tree. In Accurate, `--gpu` offloads only the consistency step and can increase total runtime. See [build options](docs/ALGORITHM.md#build-and-verification-notes) for CMake and GPU tests.

## What we measured

**Accurate on 386 BAliBASE inputs.** Each program used six CPU threads. SP measures the fraction of reference residue pairs recovered. TC measures the fraction of reference core columns recovered in full. Higher scores are better.

| Method | Mean SP | Mean TC | Total time | Peak host memory |
|---|---:|---:|---:|---:|
| WarpMSA Exact | 84.01% | 54.15% | 51.28 s | 60.1 MiB |
| **WarpMSA Accurate** | **88.87%** | **63.08%** | **273.47 s** | 891.6 MiB |
| MUSCLE 5.3 `-align` | 88.84% | 62.96% | 3,021.67 s | 909.1 MiB |

Accurate took **5.33×** as long as Exact and finished **11.05×** faster than MUSCLE in aggregate. Its mean scores were close to MUSCLE's. Both paired 95% intervals for the score differences included zero. Individual results varied, and Accurate scored lower on SP for 80 of 386 inputs.

**Exact against native FAMSA 2.8.22.** Both programs used the same thread count on Xeon Gold 6342 hosts. The GPU row adds one RTX 3090. The complete FASTA outputs matched byte for byte in these comparisons.

| Inputs | WarpMSA hardware | FAMSA | WarpMSA Exact | Speedup |
|---|---|---:|---:|---:|
| 386 BAliBASE files | 1 CPU thread | 96.99 s | 47.80 s | **2.03×** |
| 12 full extHomFam families | 6 CPU threads | 29.86 s | 20.78 s | **1.44×** |
| 4 full families, 111,255–357,541 sequences each | 32 CPU cores + GPU | 498.14 s | 117.97 s | **4.22×** |

The CPU rows sum per-file medians of three runs. The four large families ran once each. FAMSA Medoid and Kalign 4 were faster on that panel and produced different alignments.

**How far did it scale?** An [earlier development build](RESULTS.md#large-scale-tests-on-an-earlier-build) matched FAMSA on 1,262,576 HATPase_c sequences in 586 s versus 2,554 s (two-run medians). On TyrKc, GPU-assisted Exact was slower than FAMSA through 100,000 rows and 2.41× faster at one million. See [all results](RESULTS.md) for the selection rules, hardware, memory and scoring limits.

## Scope and credit

This preview targets Linux x86-64. Exact implements the default single-linkage workflow of [FAMSA2](https://doi.org/10.1038/s41587-026-03095-3). Accurate uses model parameters from [MUSCLE 5](https://doi.org/10.1038/s41467-022-34630-w) and draws on [ProbCons](https://doi.org/10.1101/gr.2821705). The optional `--accurate-blocks` mode is experimental and never selected automatically.

[GPL-3.0-only](LICENSE) · [Attribution](NOTICE.md) · [Source provenance](docs/PROVENANCE.md)
