# SPDX-License-Identifier: GPL-3.0-only
"""Compare tree backends and alignments on generated inputs. Python 3.9+."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import random
import subprocess
import tempfile


def generate(rows, length, seed):
    rng = random.Random(seed)
    alphabet = "ARNDCQEGHILKMFPSTWYV"
    def record(i):
        seq = "".join(rng.choice(alphabet) for _ in range(length - i % 3))
        return f">p{i:04d}\n{seq}\n"
    return "".join(map(record, range(rows))).encode("ascii")


def check(args, work):
    binary = args.binary.resolve(strict=True)
    reference = args.famsa.resolve(strict=True) if args.famsa else None
    env = {k: v for k, v in os.environ.items() if not k.startswith("EXACT_")}
    source = work / "in.fa"
    index = 0

    def run(*flags, scalar=False, oracle=False, path=source):
        nonlocal index
        index += 1
        out = work / f"out-{index}.fa"
        cmd = [reference if oracle else binary, *flags, path, out]
        p = subprocess.run(cmd, cwd=work, capture_output=True, timeout=120,
                           env=dict(env, EXACT_SCALAR_LCS="1") if scalar else env)
        if p.returncode or not out.is_file() or out.stat().st_size == 0:
            raise RuntimeError(f"{cmd}: {p.stderr.decode(errors='replace')}")
        if "--gpu" in flags and b"backend=gpu" not in p.stderr.split():
            raise RuntimeError("GPU tree did not run")
        return out.read_bytes()

    # Cover all 16 mask widths, vector tails, ambiguous symbols and multiword
    # carries. Test the tree directly so progressive alignment cannot hide a tie.
    for words in range(1, 17):
        data = generate(19, 64 * words, 177 + words)
        source.write_bytes(data.replace(b"K", b"X") if words % 2 else data)
        serial = run("--cpu", "--tree", scalar=True)
        if run("--cpu", "--tree") != serial:
            raise RuntimeError(f"panel/scalar tree mismatch at {words} words")
    print("PASS 16 CPU tree comparisons against scalar LCS")

    digest = hashlib.sha256()
    for threads in ("1", "3"):
        for n, m in ((3, 3), (10, 32), (21, 65), (7, 129), (11, 257), (1001, 12)):
            source.write_bytes(generate(n, m, n * m + int(threads)))
            opts = ("-t", threads)
            expected = run(*opts, oracle=True) if reference else run(*opts, "--cpu", scalar=True)
            for flags in [("--cpu",), ("--cpu", "--trace-limit", "0"), ("--auto",)]:
                if run(*opts, *flags) != expected:
                    raise RuntimeError(f"alignment mismatch {threads=} {n=} {m=} {flags=}")
            if args.gpu and run(*opts, "--gpu") != expected:
                raise RuntimeError(f"GPU mismatch {threads=} {n=} {m=}")
            digest.update(expected)
    print("PASS 12 alignment cases against", "FAMSA" if reference else "scalar-tree CPU")
    print("Combined output SHA-256", digest.hexdigest())

    # Exercise multiple input and output buffers, including a member boundary.
    data = generate(137, 519, 52)
    source.write_bytes(data)
    packed = work / "in.fa.gz"
    packed.write_bytes(gzip.compress(data[:40960]) + gzip.compress(data[40960:]))
    tree = run("--tree", "--cpu", scalar=True)
    if run("-t", "3", "--tree", "--cpu", path=packed) != tree:
        raise RuntimeError("multiworker tree or multi-member gzip mismatch")
    print("PASS multiworker tree on compressed input")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary", type=Path)
    cli.add_argument("--gpu", action="store_true")
    cli.add_argument("--famsa", type=Path)
    with tempfile.TemporaryDirectory(prefix="warpmsa-check-") as tmp:
        check(cli.parse_args(), Path(tmp).resolve())
