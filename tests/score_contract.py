#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Check the committed scoring contract without any external reference software."""
import sys
import hashlib
from pathlib import Path
from decimal import Decimal
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'tools'))
from rebuild import OUTPUT, read_header, require, generate, integerize

m=read_header(root/'src/pfasum.hpp')
require(len(m)==len(OUTPUT)==24, 'unexpected alphabet')
require(all(m[i][j]==m[j][i] for i in range(24) for j in range(24)), 'asymmetry')
require(m[-1]==[-11000]*23+[13000], 'stop symbol mismatch')
require(m[0][:2]==[3603,-946], 'scaling mismatch')
require(m[OUTPUT.index('T')][OUTPUT.index('Y')]==-1508, 'rounding mismatch')
values=','.join(str(x) for row in m for x in row).encode('ascii')
require(hashlib.sha256(values).hexdigest()=='13c236a6331f46b32fc1cd0a8c3e0979c234449f0d37d1b20d4b71705b3f9fa4','unapproved score change')
for value,want in [('-1.5075',-1508),('1.5075',1508)]:
    trial=integerize({(a,b):Decimal(value) for a in OUTPUT for b in OUTPUT})
    require(all(v==want for row in trial for v in row),'tie rounding')
try:
    generate(b'unpinned input')
except ValueError:
    pass
else:
    raise AssertionError('unverified source accepted')
print('PASS score contract (576 cells), symmetry, stop symbols, tie rounding, source guard')
