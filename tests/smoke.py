# SPDX-License-Identifier: GPL-3.0-only
"""Exercise a local WarpMSA executable with generated, temporary inputs."""

import argparse
import gzip
from pathlib import Path
import random
import re
import subprocess
from tempfile import TemporaryDirectory


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def synthetic_rows():
    """Cross the 64-residue boundary with distinct lengths and a common core."""
    rng = random.Random(173)
    core = "".join(rng.choice("ARNDCQEGHILKMFPSTWYV") for _ in range(72))
    return [(f"row{i:02d}", core[:3*i] + core[4*i:]) for i in range(12)]


def check_alignment(data, rows):
    lines = data.decode("ascii").splitlines()
    check(lines and lines[0].startswith(">"), "missing FASTA header")
    labels, aligned = [], []
    for line in lines:
        if line.startswith(">"):
            labels.append(line[1:])
            aligned.append("")
        else:
            aligned[-1] += line
    recovered = [(name, seq.replace("-", "")) for name, seq in zip(labels, aligned)]
    check(recovered == rows, "labels, row order or residues changed")
    check(len(set(map(len, aligned))) == 1, "inconsistent row widths")
    check(all(set(col) != {"-"} for col in zip(*aligned)), "all-gap column")


def smoke(args, work):
    def run(*cmd, reject=False):
        result = subprocess.run(cmd, cwd=work, capture_output=True, timeout=120)
        ok = result.returncode > 0 if reject else result.returncode == 0
        check(ok, f"unexpected exit {result.returncode} for {cmd}: "
                  f"{result.stderr.decode(errors='replace')}")
        return result

    exe = args.binary.resolve(strict=True)
    for flag in ("--help", "--version"):
        info = run(exe, flag)
        check(b"WarpMSA" in info.stdout + info.stderr, f"missing name in {flag}")

    rows = synthetic_rows()
    data = "".join(f">{name}\n{seq}\n" for name, seq in rows).encode("ascii")
    source = work / "input.fa"
    source.write_bytes(data)
    output = work / "cpu.fa"
    opts = (exe, "-t", "2")
    cpu = run(*opts, "--cpu", source, output)
    check(b"backend=cpu" in cpu.stderr.split(), "CPU backend missing")
    expected = output.read_bytes()
    check_alignment(expected, rows)

    compressed = work / "input \u03b1 01.fa.gz"
    compressed.write_bytes(gzip.compress(data[:90]) + gzip.compress(b"") + gzip.compress(data[90:]))
    archived = work / "auto \u03b2 02.fa.gz"
    run(*opts, "--auto", compressed, archived)
    check(gzip.decompress(archived.read_bytes()) == expected, "gzip/auto mismatch")

    tree = work / "tree.nwk"
    run(*opts, "--tree", source, tree)
    newick = tree.read_text(encoding="ascii").strip()
    leaves = re.findall(r"row[0-9]+(?=:)", newick)
    check(newick.endswith(";") and sorted(leaves) == sorted(name for name, _ in rows),
          "unexpected Newick leaves or terminator")

    occupied = work / "occupied.fa"
    occupied.write_bytes(b"keep")
    run(*opts, source, occupied, reject=True)
    check(occupied.read_bytes() == b"keep", "existing file modified")
    bad = work / "bad.fa"
    bad.write_bytes(data + b"-\n")
    rejected = work / "rejected.fa"
    run(*opts, bad, rejected, reject=True)
    run(exe, "-t", "2x", source, rejected, reject=True)
    run(exe, "--trace-limit", "-1", source, rejected, reject=True)
    run(exe, "--cpu", "--auto", source, rejected, reject=True)
    for label in (b"row01", b"row:00"):
        bad.write_bytes(data.replace(b"row00", label, 1))
        run(*opts, "--tree", bad, rejected, reject=True)
    bad.write_bytes(gzip.compress(data)[:-5])
    run(*opts, bad, rejected, reject=True)
    bad.write_bytes(gzip.compress(data) + gzip.compress(data)[:-1])
    run(*opts, bad, rejected, reject=True)
    damaged = bytearray(gzip.compress(data))
    damaged[-8] ^= 1
    bad.write_bytes(damaged)
    run(*opts, bad, rejected, reject=True)
    check(not rejected.exists(), "rejected request created output")
    check(source.read_bytes() == data, "input changed")
    print("PASS CPU alignment, gzip, automatic routing, tree and input checks")

    if args.gpu:
        target = work / "gpu.fa"
        gpu = run(*opts, "--gpu", source, target)
        check(b"backend=gpu" in gpu.stderr.split(), "GPU backend missing")
        check(target.read_bytes() == expected, "GPU and CPU outputs differ")
        print("PASS forced GPU tree and byte comparison with CPU")
    if args.famsa:
        target = work / "reference.fa"
        run(args.famsa.resolve(strict=True), "-t", "2", source, target)
        check(target.read_bytes() == expected, "FAMSA and WarpMSA outputs differ")
        print("PASS byte comparison with supplied FAMSA")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="path to the WarpMSA executable")
    parser.add_argument("--gpu", action="store_true", help="also require a CUDA tree")
    parser.add_argument("--famsa", type=Path, help="optional path to FAMSA 2.8.22")
    with TemporaryDirectory(prefix="warpmsa-") as tmp:
        smoke(parser.parse_args(), Path(tmp).resolve())
