# WarpMSA benchmarks

There are two separate comparisons. **Accurate** changes the alignment and is evaluated against reference residue pairs and columns. **Exact** aims to reproduce FAMSA 2.8.22 default single linkage. Its primary checks are complete output equality and time to produce that output.

[Accurate](#accurate-on-small-protein-sets) · [Exact](#exact-on-the-current-source) · [Million-sequence tests](#large-scale-tests-on-an-earlier-build) · [Methods](#measurement-and-reproduction)

| Evidence | Software measured | What it supports |
|---|---|---|
| Small-set quality, CPU and CUDA consistency, four-way comparison | 0.3.0-dev memory-reduced build | The 28 implementation files in `src/` match this build byte for byte. |
| Exact CPU checks | Clean rebuild of the 0.3.0-dev source archive | Three runs per file against a native FAMSA build. |
| Seven large families, two additional families and TyrKc scaling | Earlier 0.3 development build with the revised score bounds | Separate scaling evidence. The later build adds experimental subtree alignment and changes the probabilistic implementation. |

All times below are end-to-end wall seconds unless otherwise specified. Speedup is the baseline time divided by WarpMSA time, calculated before rounding. A ratio below 1 means WarpMSA was slower. Panels overlap and should be read separately.

## Accurate on small protein sets

We compared WarpMSA Exact, WarpMSA Accurate and MUSCLE 5.3 `-align` on **six CPU threads**. Each program ran once per input in a fresh process on the same host for that input. We rotated the order. The table reports the unweighted mean of the file scores, the sum of wall times and the highest single-process resident set size (RSS) in each panel.

**SP** is the percentage of reference residue pairs recovered. **TC** is the percentage of reference columns recovered in full. Higher is better. Scoring regions differ across datasets.

| Panel | Files | Method | SP (%) | TC (%) | Time (s) | Max RSS (MiB) |
|---|---:|---|---:|---:|---:|---:|
| BAliBASE | 386 | Exact | 84.01 | 54.15 | 51.28 | 60.1 |
| | | **Accurate** | **88.87** | **63.08** | **273.47** | **891.6** |
| | | MUSCLE 5.3 | 88.84 | 62.96 | 3,021.67 | 909.1 |
| SABRE | 423 | Exact | 56.59 | 36.85 | 5.90 | 9.0 |
| | | **Accurate** | **59.96** | **39.74** | **8.70** | **43.2** |
| | | MUSCLE 5.3 | 60.03 | 39.78 | 31.63 | 121.1 |
| OXBench subset | 100 | Exact | 89.00 | 79.73 | 0.71 | 5.2 |
| | | **Accurate** | **89.70** | **80.56** | **1.97** | **77.4** |
| | | MUSCLE 5.3 | 89.71 | 80.54 | 12.82 | 70.0 |
| PREFAB4 subset | 100 | Exact | 64.76 | 64.76 | 5.94 | 22.7 |
| | | **Accurate** | **67.74** | **67.74** | **34.42** | **144.8** |
| | | MUSCLE 5.3 | 67.55 | 67.55 | 495.03 | 309.6 |

On BAliBASE, Accurate gained **4.86 percentage points in SP** and **8.93 points in TC** over Exact at **5.33× the runtime**. Relative to MUSCLE the aggregate time ratio was **11.05×**. The geometric mean of the 386 individual speedups was **7.77×**. Short tests are particularly sensitive to startup overhead.

### How close were the scores?

Differences below are Accurate minus MUSCLE in percentage points. Brackets show descriptive 95% intervals from 10,000 paired bootstrap resamples. We sampled 217 groups on BAliBASE, keeping short and full versions and duplicates together, and sampled files on the other panels. These intervals measure sensitivity to the inputs. They do not quantify timing uncertainty or establish formal equivalence.

| Panel | SP difference [95% interval] | TC difference [95% interval] | MUSCLE / Accurate | Files faster with Accurate |
|---|---:|---:|---:|---:|
| BAliBASE | +0.036 [−0.079, +0.161] | +0.119 [−0.350, +0.657] | 11.05× | 386/386 |
| SABRE | −0.073 [−0.202, +0.058] | −0.043 [−0.295, +0.283] | 3.63× | 422/423 |
| OXBench subset | −0.008 [−0.091, +0.084] | +0.027 [−0.132, +0.226] | 6.49× | 100/100 |
| PREFAB4 subset | +0.186 [−0.057, +0.539] | Same as SP | 14.38× | 100/100 |

Every interval includes zero. On BAliBASE, Accurate had higher SP on 101 inputs, lower SP on 80 and tied on 205. TC was higher on 46 inputs, lower on 37 and tied on 303. On `RV40_BB40002`, Accurate recovered **0 of 19** core columns while MUSCLE recovered **10 of 19**. The averages can hide substantial differences on a single alignment.

- **BAliBASE 3.** We scored the XML core blocks for all 386 unaligned inputs (4–142 rows), including 218 full and 168 short files. One input and reference pair was duplicated. Earlier Exact results on this dataset were available during development.
- **External checks.** We used all 423 SABRE inputs from [Drive5](https://drive5.com/bench/) and the first 100 files in ascending SHA-256 order from each of OXBench and PREFAB4. We scored uppercase reference columns with at least two residues. PREFAB4 has only two reference rows per alignment, so SP and TC coincide.
- **Overlap.** The 1,009 files include 385 distinct BAliBASE inputs and 611 distinct external inputs by file digest. The panels were not globally filtered for homologous sequences. We report each panel separately.

### Threads, memory and GPU use

On BAliBASE the memory-reduced implementation used 891.6 MiB at peak versus 1,441.3 MiB for an earlier six-thread Accurate build. Its total time rose from 247.83 to 273.47 s. The two builds produced identical output hashes on all 1,009 files.

| Separate BAliBASE run | CPU model | Threads | Time (s) | Max RSS (MiB) | Sampled GPU MiB |
|---|---|---:|---:|---:|---:|
| Accurate CPU | Xeon Gold 6342 | 1 | 1,176.36 | 894.8 | — |
| MUSCLE 5.3 | Xeon Gold 6342 | 1 | 12,552.27 | 538.3 | — |
| Accurate CPU | Xeon Gold 6342 | 6 | 272.74 | 894.8 | — |
| Accurate + RTX 3090 consistency | Xeon Gold 6342 | 6 | 282.76 | 1,499.0 | 1,116 |
| Accurate CPU | Core i7-14700K | 6 | 162.75 | 896.1 | — |
| Accurate + RTX 4080 consistency | Core i7-14700K | 6 | 154.24 | 1,512.3 | — |

The last four rows are two separate CPU versus CUDA experiments. Compare rows within a host. The i7 system ran Debian under WSL2. A dash indicates no reported device measurement. Each GPU comparison matched its CPU output byte for byte on all 386 files. The CPU results also matched across the two hosts. The CUDA path accelerates only consistency. It cost extra host memory on both machines and was slower on the Xeon system. We recommend trying the CPU first.

## Exact on the current source

### CPU rebuild

We rebuilt the source archive and compared Exact with FAMSA 2.8.22 built from source for the same CPU. Each time is the sum of per-input medians over three runs. All **1,194 paired FASTA comparisons** matched byte for byte.

| Panel | Threads | FAMSA (s) | Exact (s) | Speedup | FAMSA max RSS (MiB) | Exact max RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| BAliBASE, 386 inputs | 1 | 96.99 | 47.80 | 2.03× | 323.6 | 28.0 |
| extHomFam, 12 full families | 6 | 29.86 | 20.78 | 1.44× | 148.5 | 94.8 |

The one-thread BAliBASE output has mean SP/TC of 83.52%/52.61% in a separate scored run. The six-thread values above are higher because the reference refinement path can depend on the requested thread count. Comparisons to FAMSA always use matching counts.

### Four methods on the same large inputs

We ran all four methods once per family with 32 physical cores, rotating the starting method. Exact selected an RTX 3090 for the guide tree on all four. The remaining stages ran on the CPU. Each Exact file matched FAMSA default byte for byte.

| Family | Sequences | FAMSA default (s) | Exact (s) | Speedup | FAMSA Medoid (s) | Kalign 4 (s) |
|---|---:|---:|---:|---:|---:|---:|
| aadh | 111,255 | 28.56 | 7.97 | 3.58× | 5.76 | 4.95 |
| AAA | 357,541 | 224.59 | 55.72 | 4.03× | 17.42 | 24.43 |
| aabp | 201,228 | 172.77 | 39.18 | 4.41× | 18.38 | 17.86 |
| Ald_Xan_dh_2 | 162,930 | 72.22 | 15.10 | 4.78× | 9.46 | 7.18 |
| **Total** | **832,954** | **498.14** | **117.97** | **4.22×** | **51.02** | **54.43** |

For extHomFam we project the full output onto the rows with structural references. **TC*** counts only reference columns containing at least two residues. The four families have 21 reference rows in total. Scores below give each family equal weight. They describe a small subset of the aligned proteins.

| Method | SP (%) | TC* (%) | Max RSS (MiB) | Sampled GPU MiB |
|---|---:|---:|---:|---:|
| FAMSA default | 73.83 | 47.82 | 2,069.6 | — |
| WarpMSA Exact | 73.83 | 47.82 | 1,073.4 | 500 |
| FAMSA Medoid | 69.96 | 50.44 | 1,520.8 | — |
| Kalign 4.0.0 default | 44.74 | 21.16 | 1,649.7 | — |

Medoid and Kalign finished faster than Exact on every family and changed the alignments. Medoid also scored higher on both measures for `Ald_Xan_dh_2`. A separate MAFFT 7.526 PartTree experiment finished six of seven large families. The seventh, `HATPase_c`, hit the four-hour limit. We exclude that incomplete run from timing comparisons.

## Large-scale tests on an earlier build

These measurements use the **earlier score-bound build**, before the Accurate memory update and experimental Blocks option. They show the scale achieved in development. The four-family experiment above uses the current implementation. No million-row Accurate benchmark was run.

### Seven full families

Each pair ran on the same allocation with 32 physical cores. The automatic Exact route used one RTX 3090 for every tree. All **20/20** outputs matched native FAMSA default byte for byte. Times are per-family medians. Memory columns give the maximum observed per family across repeats.

| Family | Sequences | Runs | FAMSA (s) | Exact (s) | Speedup | FAMSA / Exact RSS (MiB) | GPU MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| aadh | 111,255 | 3 | 29.17 | 7.91 | 3.69× | 873 / 540 | 354 |
| AAA | 357,541 | 3 | 228.88 | 52.04 | 4.40× | 2,074 / 1,092 | 500 |
| aabp | 201,228 | 3 | 162.60 | 40.00 | 4.07× | 1,570 / 886 | 484 |
| Ald_Xan_dh_2 | 162,930 | 3 | 68.61 | 15.38 | 4.46× | 1,049 / 716 | 414 |
| adk | 144,392 | 3 | 38.39 | 11.41 | 3.37× | 1,166 / 617 | 372 |
| Acetyltransf | 597,523 | 3 | 451.17 | 98.01 | 4.60× | 3,248 / 1,625 | 584 |
| HATPase_c | 1,262,576 | 2 | 2,553.93 | 586.33 | 4.36× | 10,820 / 5,749 | 1,010 |

The first four families totalled 489.26 s versus 115.33 s (**4.24×**). Across all seven, the sum of medians fell from 3,532.75 to 811.07 s (**4.36×**). The family-level geometric mean was 4.11×. Host RSS fell by 31.7–50.0% per family, with additional GPU memory shown above.

`HATPase_c` alone accounted for about 72% of the combined time saved. Its six reference rows scored only 32.75% SP and 8.91% TC* for both Exact and FAMSA. Matching the reference software does not guarantee a good structural alignment.

Two additional single-run comparisons illustrate the hardware trade-off. On `rrm` (328,667 rows), FAMSA took 92.57 s, CPU Exact 150.50 s and GPU-assisted Exact 16.71 s. On `p450` (496,506 rows) they took 1,636.42, 2,349.18 and 696.75 s. For `p450`, the tree stage fell from 1,464.79 to 258.66 s while the progressive stage rose from 159.39 to 425.84 s. The net speedup was 2.35×.

### When GPU execution was slower

We sampled TyrKc at seven sizes using three seeds each. All three methods produced identical output for all 21 inputs. Times below **sum the three seeds** at each size. The GPU tree was explicitly requested. The crossover on this family is specific to its sequence lengths, alignment widths and hardware.

| Rows per input | FAMSA (s) | CPU Exact (s) | GPU-assisted Exact (s) | FAMSA / GPU-assisted Exact |
|---|---:|---:|---:|---:|
| 10,000 | 8.98 | 13.41 | 14.44 | 0.62× |
| 25,000 | 30.60 | 47.46 | 45.32 | 0.68× |
| 50,000 | 78.13 | 124.93 | 108.36 | 0.72× |
| 100,000 | 221.90 | 347.45 | 252.83 | 0.88× |
| 200,000 | 722.69 | 1,231.00 | 623.30 | 1.16× |
| 500,000 | 3,884.53 | 6,468.52 | 2,287.13 | 1.70× |
| 1,000,000 | 15,576.53 | 22,365.23 | 6,461.51 | 2.41× |

## Experimental subtree alignment

A separate six-thread study tested `--accurate-blocks`. It computes probabilistic alignments inside small subtrees and merges them with Exact. Over 390 extHomFam prefixes SP rose from 78.78% to 79.18%, while time rose from 38.51 to 125.79 s. Over 12 full families SP fell from 83.16% to 81.78% and TC* from 67.10% to 65.10%. Time rose from 11.41 to 27.43 s. This option remains experimental and is never enabled automatically.

## Measurement and reproduction

- **Environment.** Unless noted, Linux x86-64, Xeon Gold 6342, GCC 13.3 and one RTX 3090 for GPU runs, CUDA 12.8. The CPU target was native for both WarpMSA and FAMSA 2.8.22. GPU-assisted Exact uses extra hardware relative to CPU FAMSA. The experimental GPU profile DP path stayed off.
- **Timing.** We timed fresh processes through exit, including startup, input, device initialization, computation and output to local storage. We used uncompressed FASTA. Large FAMSA runs included `-stats` output. Verification and reference scoring were outside the timers. Small inputs can be dominated by process startup.
- **Memory.** Linux `wait4` reports host high-water marks. We used a small native launcher for the main Accurate comparison. For GPU runs we sampled process memory via NVML every 50 ms. Brief peaks may be missed. Host and device figures are separate.
- **Checks.** Complete Exact files were compared directly and hashed. Checks also covered row identities, order where required, equal widths, ungapped residues ignoring case and all-gap columns. Case-only duplicates can inherit the representative's spelling. We checked 50 distinct large-input reference projections against FastSP. Numerical tests cover short HMM paths, sparse consistency and profile scores.
- **Reproduction.** See [commands, input sources and scoring conventions](bench/README.md) and the [family manifest](bench/manifest.csv). This repository contains source, test generators and aggregate results. Obtain benchmark data and comparator binaries separately. See the [0.1.0 results](https://github.com/yunyun3906/WarpMSA/blob/f4da3190165a4dd5d6f2d6944f024fbba1111587/RESULTS.md) for the earlier release.
