#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Offline reconstruction of the WarpMSA compatibility scores.

No FAMSA code, headers or runtime are read to create the output. The pinned
input is data/PFASUM.RData in Bioconductor DECIPHER, commit
64bb3997792504e28b165bb0bb67f1ec04a88341 (2017). The data file is GPL-3
at the package level. Its row order includes J, its units are third-bits.
A second path reads the archived quarter-bit decimal PFASUM40 table.
That 24x24 file includes J but not *. The stop-symbol rule on that path
is the one in DECIPHER's 40 slice. See the provenance report for detail.

Python 3.10+. This parser is deliberately limited to a single verified
R XDR data object. It never invokes R, eval, pickle or external programs.
"""
import argparse
import gzip
import hashlib
import re
import struct
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

DECIPHER_URL = ("https://raw.githubusercontent.com/bioc/DECIPHER/"
                "64bb3997792504e28b165bb0bb67f1ec04a88341/data/PFASUM.RData")
MIRROR_URL = ("https://raw.githubusercontent.com/Wang-lab-UCSD/benchmarking_xGPR/"
              "6ec251a65da302e13c221d12bb1fbb9058358f05/"
              "data_preprocessing_scripts/protein_tools/pssm_encoder/pfasum_matrices/PFASUM40.mat")
DECIPHER_HASH = "1156891fde37e1ab097f67f2182ba5bd0427ccdb33ea8080d117dd089a5aac25"
MIRROR_HASH = "a770318f34da3ae2f22f660f27579a1e5c3efd7baf5a83ac38b4b556445b296a"
INPUT = "ARNDCQEGHILKMFPSTWYVBZJX*"
OUTPUT = INPUT.replace("J", "")


def require(test, message):
    if not test:
        raise ValueError(message)


def source_hash(data):
    return hashlib.sha256(data).hexdigest()


def unpack_r(data):
    require(source_hash(data) == DECIPHER_HASH, "Unrecognised DECIPHER archive")
    obj = gzip.decompress(data)
    # RDX2, named array PFASUM, REALSXP length 25*25*90.
    marker = b"PFASUM" + struct.pack(">II", 526, 25*25*90)
    require(obj.startswith(b"RDX2\nX\n") and obj.count(marker) == 1, "Unexpected R data format")
    start = obj.index(marker) + len(marker)
    attrs = obj[start + 8*25*25*90:]
    require(b"dim" + struct.pack(">IIIII", 13, 3, 25, 25, 90) in attrs, "Array dimensions changed")
    strings = re.findall(rb"\x00\x04\x00\x09\x00\x00\x00[\x01-\x03]([A-Z*0-9]+)", attrs)
    require([s.decode("ascii") for s in strings] ==
            list(INPUT)*2 + [str(i) for i in range(11,101)], "Unexpected row, column or slice names")
    return struct.unpack_from(">56250d", obj, start)


def slice_r(values, number=40):
    require(11 <= number <= 100, "Invalid PFASUM slice")
    offset = 625 * (number - 11)
    result = {}
    for a in INPUT:
        for b in INPUT:
            # R arrays are column-major. Decimal quarter-bit input rounded to
            # four places becomes exact to at most six places in third-bits.
            x = values[offset + INPUT.index(a) + 25*INPUT.index(b)]
            val = Decimal(f"{x:.6f}")
            require(abs(float(val)-x) < 1e-10, "Score requires more than six decimal places")
            result[a,b] = val
    return result


def parse_decimal(data, number, bits):
    rows = data.decode("ascii").splitlines()
    require(f"# Decimal PFASUM{number} substitution matrix" in rows and
            f"# Units = 1/{bits} Bits" in rows, "Check the matrix number and units")
    rows = [r.split() for r in rows if r.strip() and not r.startswith("#")]
    symbols = list(INPUT[:-1])
    require(rows[0] == symbols and [r[0] for r in rows[1:]] == symbols, "Unexpected symbols")
    require(all(len(row) == 25 for row in rows[1:]), "Bad decimal data")
    return {(row[0], b): Decimal(score)*3/bits
            for row in rows[1:] for b, score in zip(symbols, row[1:])}


def from_mirror(data):
    require(source_hash(data) == MIRROR_HASH, "Unrecognised decimal input")
    result = parse_decimal(data, 40, 4)
    # The decimal table does not define a stop symbol. This rule is a separate
    # compatibility convention independently attested by DECIPHER, slice 40.
    for residue in INPUT[:-1]:
        result[residue,"*"] = result["*",residue] = Decimal(-11)
    result["*","*"] = Decimal(13)
    return result


def integerize(table):
    require(all(table[a,b] == table[b,a] for a in OUTPUT for b in OUTPUT), "Not symmetric")
    return [[int((table[a,b]*1000).to_integral_value(rounding=ROUND_HALF_UP))
             for b in OUTPUT] for a in OUTPUT]


def generate(data):
    h = source_hash(data)
    if h == DECIPHER_HASH:
        table = slice_r(unpack_r(data))
        origin = "DECIPHER PFASUM array, slice 40 (third-bits)"
        url = DECIPHER_URL
        rule = "The stop-symbol row and column are present in the input."
    elif h == MIRROR_HASH:
        table = from_mirror(data)
        origin = "PFASUM40 decimal archive (quarter-bits), converted to third-bits"
        url = MIRROR_URL
        rule = "Stop-symbol convention from DECIPHER PFASUM slice 40."
    else:
        raise ValueError("Unexpected input SHA-256. No file was generated.")
    matrix = integerize(table)
    header = [
        "// SPDX-License-Identifier: GPL-3.0-only",
        "// WarpMSA compatibility scores. Generated by rebuild.py.",
        "// PFASUM: Keul et al. (2017), doi:10.1186/s12859-017-1703-z",
        "// Source: " + origin,
        "// " + url,
        "// SHA-256: " + h,
        "// " + rule,
        "// Alphabet: " + OUTPUT + ". Units: 1/3000 bit. Ties round away from zero.",
        "#pragma once", "constexpr int pfasum[24][24] = {"]
    header += ["    {" + ",".join(map(str,row)) + "}," for row in matrix]
    return matrix, "\n".join(header+["};",""])


def read_header(path):
    # Optional check only. No value from this file contributes to generation.
    fields = path.read_text(encoding="utf-8").split("=",1)[-1]
    fields = re.sub(r"//[^\n]*", "", fields)
    rows = [list(map(int,re.findall(r"-?\d+", row)))
            for row in re.findall(r"\{([^{}]+)\}",fields)]
    require(len(rows) == 24 and all(len(row)==24 for row in rows), "Bad comparison header")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--compare", type=Path, help="Optional external check only")
    args = p.parse_args()
    matrix, text = generate(args.source.read_bytes())
    if args.compare:
        require(matrix == read_header(args.compare), "Comparison failed. No file was generated.")
        print("Comparison passed: 576/576")
    with args.out.open("x",encoding="utf-8",newline="\n") as fh:
        fh.write(text)
    print("Wrote",args.out,source_hash(text.encode("utf-8")))


if __name__ == "__main__":
    main()
