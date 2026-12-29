# WarpMSA benchmarks

The **E3 research build** completed 12 full extHomFam alignments in **10.601 s**, compared with **28.701 s** for the official Linux build of **FAMSA 2.8.22**. The 2.71× speedup covers the entire process. WarpMSA selected GPU guide trees for nine families and CPU trees for three. On 386 BAliBASE input files it used the CPU throughout and ran **2.06×** faster in aggregate.

All paired alignments below matched FAMSA's default single-linkage output byte for byte. This measures compatibility on the tested inputs. Evaluating biological accuracy against curated reference alignments is a separate experiment.

## Release checks

We separately built the WarpMSA 0.1.0 CPU, CUDA and experimental binaries from the release sources on Linux x86-64 with GCC 13.3 and CUDA 12.8. On a GeForce RTX 3090, the [generated smoke test](tests/smoke.py) checked forced GPU tree construction against CPU output. The CPU and CUDA runs also matched the official FAMSA 2.8.22 executable on that input.

Additional checks covered 12 synthetic cases (six input sizes at one and three threads) across CPU, CPU with a zero traceback threshold, forced GPU trees and automatic routing in the CUDA build. All 48 comparisons matched the corresponding FAMSA output byte for byte. Internal tests checked 1,683 profile merge paths, 20,619 scoring cases and 488 experimental GPU DP paths. These checks validate the release build on a limited test set. All timing tables below come from the earlier E3 benchmark runs.

## End-to-end time

Times are in seconds. For repeated runs, each number is the sum of per-file median times. For single runs, it is the sum of the observed times. Each speedup divides the FAMSA total by the WarpMSA total before rounding. The panels overlap and should be read separately.

| Input panel | Files | Sequence rows | Threads | Runs per file | FAMSA | WarpMSA | Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full extHomFam families | 12 | 153,391 | 6 | 3 | 28.701 | 10.601 | **2.71×** |
| extHomFam prefixes, up to 2,048 rows each | 390 | 764,548 | 6 | 1 | 91.004 | 37.012 | **2.46×** |
| Prefixes that triggered refinement, timed again | 18 | 10,151 | 6 | 3 | 4.243 | 1.645 | **2.58×** |
| 96 rows sampled from each prefix | 390 | 37,440 | 1 | 1 | 47.729 | 20.551 | **2.32×** |
| BAliBASE, all input files | 386 | 11,081 | 1 | 1 | 101.040 | 49.077 | **2.06×** |
| BAliBASE, filtered subset of the same runs | 228 | 6,556 | 1 | 1 | 51.589 | 25.283 | **2.04×** |

Only the full-family panel used a GPU. The prefixes and their subsamples served as development and regression inputs. One run per file gives limited evidence about timing variability, particularly for short jobs where process startup counts heavily.

### Full families

We sampled extHomFam v37.0 files before timing. We excluded earlier full-family evaluation sets and limited the longest sequence to 600 residues. We grouped files by row count (4,096–8,999, 9,000–15,999 or 16,000–29,999) and mean length (below 135 residues or at least 135). A fixed hash ordering selected two files in each of the six groups. Some members had appeared in earlier prefix tests.

| Family | Rows | WarpMSA tree | FAMSA (s) | WarpMSA (s) | Speedup |
|---|---:|:---:|---:|---:|---:|
| ALBUMIN | 5,025 | CPU | 0.538 | 0.259 | 2.08× |
| ets | 6,099 | CPU | 0.319 | 0.162 | 1.96× |
| porin | 8,233 | GPU | 3.037 | 1.069 | 2.84× |
| rnase | 8,290 | CPU | 0.599 | 0.351 | 1.71× |
| ghf7 | 9,197 | GPU | 2.980 | 1.368 | 2.18× |
| CBM_20 | 12,549 | GPU | 1.196 | 0.656 | 1.82× |
| Cu_bind_like | 13,603 | GPU | 1.124 | 0.548 | 2.05× |
| ltn | 14,888 | GPU | 5.332 | 1.905 | 2.80× |
| pec_lyase | 16,182 | GPU | 3.804 | 1.139 | 3.34× |
| kringle | 17,424 | GPU | 1.693 | 0.633 | 2.67× |
| fbpase | 19,439 | GPU | 5.128 | 1.336 | 3.84× |
| igC1 | 22,462 | GPU | 2.953 | 1.175 | 2.51× |

WarpMSA used the CPU for progressive alignment in every run. No full family triggered refinement. The range of 1.71× to 3.84× describes these inputs on this hardware. Because the CPU and GPU groups differ in workload, their timings cannot isolate the benefit of moving tree construction to the GPU.

### BAliBASE

The [BAliBASE R1–5 archive](https://www.lbgi.fr/balibase/BalibaseDownload/BAliBASE_R1-5.tar.gz) supplied all 386 unaligned `.tfa` files, with 4 to 142 records per file. We measured runtime and checked the resulting FASTA files against FAMSA. We did not score against the BAliBASE reference alignments.

| Group | Files | FAMSA (s) | WarpMSA (s) | Speedup |
|---|---:|---:|---:|---:|
| RV11 | 76 | 7.094 | 3.893 | 1.82× |
| RV12 | 88 | 11.246 | 5.808 | 1.94× |
| RV20 | 82 | 20.749 | 10.233 | 2.03× |
| RV30 | 60 | 17.890 | 8.593 | 2.08× |
| RV40 | 49 | 32.210 | 14.441 | 2.23× |
| RV50 | 31 | 11.851 | 6.110 | 1.94× |

Two files were identical, leaving 385 distinct file digests. Of 8,451 distinct protein sequences, 159 also occurred in the 390 prefixes or the 12 full families, ignoring letter case. Removing duplicate files and every file containing any such shared sequence left the 228-file subset above. This check still allows related sequences.

## Host and device memory

Each host figure is in MiB. We took the maximum resident set size (RSS) for each file across its runs, then computed the median and maximum across files. Linux `wait4` reports the process high-water mark. The launcher can set a lower bound for small processes.

| Panel | FAMSA median | WarpMSA median | FAMSA maximum | WarpMSA maximum |
|---|---:|---:|---:|---:|
| Full families | 99.8 | 159.2 | 144.7 | 193.9 |
| Prefixes | 25.5 | 23.6 | 105.8 | 49.7 |
| Refinement subset | 27.8 | 19.5 | 65.0 | 20.3 |
| 96 rows per family | 19.5 | 19.5 | 24.8 | 19.5 |
| BAliBASE | 19.5 | 19.5 | 322.0 | 29.0 |

**Memory use depends on the workload.** The same long BAliBASE alignment, `RV40_BB40023`, produced both maxima, while the median stayed at 19.5 MiB. On full families WarpMSA used more host memory and up to **274 MiB of sampled GPU memory** in addition. We polled NVML by process ID every 50 ms, so short peaks may be higher.

## Where time went

WarpMSA reports internal elapsed time per stage. These figures use the same per-file aggregation as the end-to-end table. Process startup and teardown fall outside the internal timers, and medians of individual stages need not add up to the median total.

| Panel | Load | Group | Dispatch | Guide tree | Progressive alignment | Project rows | Refine | Write |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Full families | 0.228 | 0.064 | 0.577 | 4.634 | 4.014 | 0.103 | 0 | 0.098 |
| Prefixes | 1.195 | 0.306 | 0.010 | 17.526 | 14.331 | 0.370 | 1.396 | 0.720 |
| Refinement subset | 0.013 | 0.003 | <0.001 | 0.066 | 0.144 | 0.004 | 1.377 | 0.005 |
| BAliBASE | 0.074 | 0.021 | 0.010 | 0.534 | 4.981 | 0.016 | 42.346 | 0.047 |

### Refinement experiment

On the 18 refinement inputs, the earlier E2 implementation spent 4.159 of 4.517 seconds in refinement. A separate six-thread experiment held the CPU tree implementation, compiler settings and other stages fixed. It varied how the engine partitions profiles, exchanges gap blocks and expands rows, and how it scores proposals. Each combination ran four times per file and matched the FAMSA output.

| Partitioning, gap exchange and row expansion | Scoring | End-to-end (s) | Refinement (s) |
|---|---|---:|---:|
| E2 | E2 | 4.493 | 4.122 |
| E2 | Blocked interval scoring | 3.741 | 3.449 |
| Sparse coordinates and bit sets | E2 | 2.373 | 2.088 |
| Sparse coordinates and bit sets | Blocked interval scoring | **1.686** | **1.401** |

The combined change gave a **2.67×** speedup over the first row of this experiment. The separate comparison against FAMSA gave **2.58×** on these inputs. The benefit varied elsewhere. On BAliBASE, E3 was faster than E2 on 273 files and slower on 113. On the 12 full families E3 took 10.601 s versus 10.531 s for E2, about 0.7% longer.

## Measurement and compatibility checks

- **Hardware and build.** Shared Linux nodes used Intel Xeon Gold 6342 CPUs with AVX-512. GPU runs had one NVIDIA GeForce RTX 3090 (24 GiB). The E3 benchmark build used G++ with `-O3 -std=c++20 -march=native -fopenmp` and CUDA targeting `sm_86`. The experimental GPU profile alignment path stayed off.
- **Timing.** We rotated program order by file and repetition, requested the same thread count with `-t`, and used plain FASTA on local storage. FAMSA ran with `-stats` and WarpMSA with `--auto`. Timing covered process launch through exit, including file I/O, device initialization and FAMSA statistics output. We did not subtract startup or statistics overhead.
- **Verification.** After timing we compared the full output files byte by byte, checked digests, and verified record count, header order, equal row widths, ungapped residues ignoring case, and absence of all-gap columns. FAMSA and WarpMSA both reused the representative sequence's letter case for some duplicates. This affected 30 rows in the prefix panel and six in the full-family panel. Preserve case-sensitive annotations separately.
- **Dispatch.** A separate check used 95 generated sets in six forms each, varying paths, labels, order or residues while retaining sequence lengths and counts. All 570 outputs matched FAMSA on the corresponding input. The tree backend and refinement switch remained stable within each set. Label order can still affect refinement. Hardware and input size affect which backend is faster.
- **Scope.** These measurements describe the E3 research executable before release packaging. They cover the default protein single-linkage workflow only. Earlier prototypes' large-scale runs and comparisons with Medoid or Kalign do not establish E3 performance on those tasks. No million-sequence run was timed here.

For a local check, follow the [build and usage instructions](README.md), run FAMSA 2.8.22 and WarpMSA on the same unmodified input with the same thread count and separate plain FASTA output paths, then compare the files with `cmp`. Keep comparison time separate from alignment time. Benchmark inputs, trial logs and external binaries are excluded from this source release.
