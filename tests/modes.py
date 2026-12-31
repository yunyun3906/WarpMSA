#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""CLI coverage of posterior blocks, stream output and consistency offload."""
from pathlib import Path
import os, sys, subprocess, tempfile, random, gzip
binary=Path(sys.argv[1]).resolve()
rng=random.Random(314159)
def generated(n):
 aa='ARNDCQEGHILKMFPSTWYV'
 base=rng.choices(aa,k=96);s=[]
 for i in range(n):
  x=list(base)
  for j in rng.sample(range(len(x)),22):x[j]=rng.choice(aa)
  s.append(''.join(x[i%9:]))
 return s
def run(*flags):
 q=subprocess.run([binary,*flags,src,'-'],capture_output=True,check=True)
 return q.stdout
with tempfile.TemporaryDirectory()as td:
 src=Path(td)/'fixture.fa'
 for n in (2,3,16,17,33,80):
  seqs=generated(n)
  src.write_text(''.join(f'>row{i}\n{x}\n' for i,x in enumerate(seqs)))
  b=run('--accurate-blocks','--no-refine','-t','3')
  rows=[''.join(r.splitlines()[1:])for r in b.decode().split('>')[1:]]
  assert len({len(x)for x in rows})==1 and all(any(y!='-' for y in x) for x in zip(*rows))
  assert [x.replace('-','') for x in rows]==seqs
  if n<=16:assert b==run('--accurate','--no-refine','-t','2')
  original=run('--accurate','-t','1')
  assert original==run('--accurate','-t','3')
  assert original==gzip.decompress(run('--accurate','--gzip','-t','2'))
  if '--cuda' in sys.argv:assert original==run('--accurate','--gpu','-t','3')
 print('Mode checks passed',binary.name)
