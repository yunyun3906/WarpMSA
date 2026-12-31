# Reproducing a comparison

Use Linux, Python 3.11+ and a new output directory for each run. [paired.py](paired.py) runs local executables in rotating order and retains all outputs. It checks input digests when given a manifest, verifies ungapped residues and equal widths, and compares the entire Exact FASTA to FAMSA. The benchmark programs do not download datasets.

## Build and inputs

- Build [FAMSA 2.8.22](https://github.com/refresh-bio/FAMSA/tree/5101541c951892ab5dac63c26a91ae89c2d67119) with its pinned submodules and `make TYPE=release PLATFORM=native`. Build [WarpMSA](../README.md#quick-start) with the same compiler and CPU target. Use a separate MUSCLE 5.3 executable for Accurate comparisons.
- Supply uncompressed, unaligned FASTA files. Use distinct filenames and unique first-token IDs within each input. Do not change headers, row order or thread counts between methods.
- [BAliBASE 3](https://www.lbgi.fr/balibase/BalibaseDownload/BAliBASE_R1-5.tar.gz) supplies unaligned `.tfa` inputs and reference `.xml` files. The scorer checks the archive digest. Copy inputs to names such as `inputs/RV11_BB11001.fa` by combining the parent directory and original stem. Keep the reference archive separate.
- [extHomFam v37.0](https://zenodo.org/records/15883613) supplies whole families and structural reference rows. [manifest.csv](manifest.csv) contains input metadata and SHA-256 digests, including planned inputs. An entry does not imply a completed measurement. For example, ABC_tran was outside this study.
- The [Drive5 archive](https://drive5.com/bench/) used for the external checks had SHA-256 `0728653fd132b96a019c189f92a3fb8829fbb5971d43884199af0fe1b1afa436`. Use all SABRE files and the first 100 unaligned files by ascending SHA-256 within each of OXBench and PREFAB4.

## Compare and score small inputs

From the repository root, replace the executable and input paths with your own. Start with one file. To run a full BAliBASE set, use `inputs/RV*.fa` and add `--require-full` to the scoring command.

```bash
python3 bench/paired.py --exe ./warpmsa --famsa /path/to/famsa \
    --threads 6 --muscle /path/to/muscle --out small-runs --reps 1 \
    inputs/RV11_BB11001.fa
python3 bench/score.py --archive BAliBASE_R1-5.tar.gz --out scores.csv \
    --tests small-runs/0
```

The optional `--muscle` argument adds both Accurate and MUSCLE `-align` to the Exact and FAMSA comparison. The driver stops on any failed command or a mismatch between the two Exact reference paths. The BAliBASE scorer returns fractions, so multiply by 100 for percentages. It accepts `--official` for an optional compatible `bali_score` executable.

## Compare a large family

Provide the original file under the manifest name, e.g. `inputs/rrm.fa`. Check free space first. Large alignments can occupy tens of gigabytes **per output**. The script retains every method and repeat.

```bash
python3 bench/paired.py --exe ./warpmsa-gpu --backend auto \
    --famsa /path/to/famsa --threads 32 --out one-family --reps 1 \
    --manifest bench/manifest.csv inputs/rrm.fa
```

For extHomFam, [quality.py](quality.py) exposes `score_file(ref, aln)` to project the alignment by first-token ID. Use `sp` and `tc_multi` on the reference subset. The latter excludes columns with fewer than two reference residues. It differs from BAliBASE core-column TC.

For the TyrKc size series, keep every reference row. Rank the remaining rows by SHA-256 of the ASCII string `seed|i` with the original one-based FASTA row number `i`. Use seeds 12001, 12002 and 12003. Fill to each target size with the lowest hashes and restore original row order. These subsets overlap across sizes.

## Interpreting local runs

The driver records wall time through process exit, Linux `wait4` RSS in KiB, commands and file digests. The Python parent can raise the RSS floor for short jobs. The published small-set comparison used a native timing helper and three methods. The large-family study also recorded FAMSA statistics, GPU samples and extra software baselines. Those measurements, the historical builds and the external Drive5 scoring procedure are outside this portable driver. Consult [RESULTS.md](../RESULTS.md) before comparing values. Keep trial logs and data outside version control.
