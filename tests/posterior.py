#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
import sys,gzip,os,itertools,subprocess,tempfile,pathlib,random,math
P=pathlib.Path
root=P(__file__).resolve().parent.parent
exe=P(sys.argv[1]).resolve()
abc='ACDEFGHIKLMNPQRSTVWY'
q=[[float(x) for x in r.strip().strip(',').strip('{}').split(',')] for r in (root/'src'/'emissions.hpp').read_text().splitlines() if r.strip().startswith('{')]
freq=list(map(sum,q))
def emit(a,b):
 if a not in abc or b not in abc:return 1.
 i,j=abc.index(a),abc.index(b)
 return q[i][j]*sum(freq)/freq[i]/freq[j]
def truth(a,b):
 # Enumerate complete state paths, with endpoint weights on both sides.
 T=[[.96,.012,.012,.008,.008],[.65,.35,0,0,0],[.65,0,.35,0,0],[.1,0,0,.9,0],[.1,0,0,0,.9]]
 ends=[.60,.02,.02,.18,.18]
 n=len(a);m=len(b);vals=[0.]*(n*m)
 def rec(i,j,p,k,sites):
  if i==n and j==m:
   w=p*ends[k]
   for pos in sites:vals[pos]+=w
   return w
  tot=0.
  for s,v in enumerate(T[k] if k>=0 else ends):
   r=i+(s in [0,1,3]);c=j+(s in [0,2,4])
   if r>n or c>m or not v:continue
   if not s:tot+=rec(r,c,p*v*emit(a[i],b[j]),s,sites+[i*m+j])
   else:tot+=rec(r,c,p*v,s,sites)
  return tot
 z=rec(0,0,1.,-1,[])
 probs=[x/z for x in vals]
 dp=[[0.]*(m+1) for i in range(n+1)]
 for i in range(n):
  for j in range(m):dp[i+1][j+1]=max(dp[i+1][j],dp[i][j+1],dp[i][j]+probs[i*m+j])
 return [dp[-1][-1]/min(n,m)]+probs
with tempfile.TemporaryDirectory() as td:
 t=P(td);o=t/'oracle'
 subprocess.run([os.environ.get('CXX','g++'),'-std=c++20','-pthread','-O3','-march=native','-fopenmp',root/'tests/oracle.cpp','-o',o],check=True)
 rng=random.Random(123)
 def s(n):return ''.join(rng.choices(abc+'X',k=n))
 pairs=[(s(n),s(m))for n in range(1,6) for m in range(1,6) for _ in range(9)]
 res=subprocess.run([o],input=''.join(a+' '+b+'\n' for a,b in pairs),text=True,capture_output=True,check=True)
 lines=res.stdout.splitlines();assert len(lines)==len(pairs)
 err=max(abs(u-v) for row,(a,b) in zip(lines,pairs) for u,v in zip(map(float,row.split()),truth(a,b),strict=True))
 print('Enumerated paths and dense MEA',len(pairs),'max_abs_error',err,flush=True);assert err<2e-12
 for k,n in enumerate([1,2,3,4,8,19,22,35]):
  seqs=[s(32+i%13)for i in range(n)]
  if k==3:seqs[2]=seqs[1]
  if k==4:seqs=['W'*310+'D'*(i+1)+'G'*108 for i in range(n)]
  for j in range(3):
   order=list(range(n))
   if j==2:rng.shuffle(order)
   source=t/('rename'+str(j)+'.fa')
   source.write_text(''.join(f'>label_{i+j*100}\n{seqs[i]}\n' for i in order))
   out=subprocess.run([exe,'--accurate','-t',str([1,6,12][j]),source,'-'],capture_output=True,check=True)
   rows=[''.join(v.splitlines()[1:]) for v in out.stdout.decode().split('>')[1:]]
   assert len(rows)==n and len(set(map(len,rows)))==1
   assert all(set(c)!={'-'} for c in zip(*rows))
   indexed=dict(zip(order,rows))
   assert all(indexed[i].replace('-','')==seqs[i] for i in order)
   if j==0:base=indexed
   else:assert indexed==base
 for opts in [['--gpu'],['--tree'],['--consistency','3'],['--no-refine','--full-refine']]:
  test=subprocess.run([exe,'--accurate',*opts,source,'-'],capture_output=True)
  assert test.returncode and not test.stdout
 source.write_text(''.join(f'>row{i}\n{s(15)}\n' for i in range(513)))
 test=subprocess.run([exe,'--accurate',source,'-'],capture_output=True)
 assert test.returncode and not test.stdout
 print('relabel, permute, threads, gaps, repeats, resource guards PASS')
