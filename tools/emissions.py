#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Rebuild the fixed amino acid joint distribution from MUSCLE v5.3."""
import hashlib,sys,re,pathlib
p=pathlib.Path(sys.argv[1]).read_bytes().replace(b'\r\n',b'\n')
assert hashlib.sha256(p).hexdigest()=='6a1024bd33b891bf756d3c425f5d997ab719ccd6f2480b13aa9a2fa47a654f8d' or hashlib.sha256(p.replace(b'\n',b'\r\n')).hexdigest()=='6a1024bd33b891bf756d3c425f5d997ab719ccd6f2480b13aa9a2fa47a654f8d'
abc='ACDEFGHIKLMNPQRSTVWY'
d={}
for a,b,s in re.findall(r'ADD_STR\("E\.([A-Z])([A-Z])\s+([\d.e-]+)"',p.decode())[:210]:
 d[a,b]=d[b,a]=s
assert len(d)==400
out=pathlib.Path(__file__).resolve().parents[1]/'src'/'emissions.hpp'
with out.open('x',newline='\n') as f:
 print('// SPDX-License-Identifier: GPL-3.0-only\n// Protein joint probabilities from Robert C. Edgar, MUSCLE v5.3,\n// src/defaulthmmparams.cpp at 2cf9d33078c9a85697e38a6f3ad827e6862420df.\n// Generated with tools/emissions.py. Retain attribution and license.\n#pragma once\nnamespace warp_prob {\nconstexpr double joint[20][20]={',file=f)
 for a in abc: print('    {'+', '.join(d[a,b] for b in abc)+'},',file=f)
 print('};\n}',file=f)
