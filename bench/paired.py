#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Independent CPU driver for paired Linux benchmarks with new outputs."""
import argparse,hashlib,csv,subprocess,time,tempfile,json,os,socket,platform,itertools,sys
from pathlib import Path
def sha(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def identical(a,b):
 with a.open('rb') as x,b.open('rb') as y:
  while True:
   u=x.read(1<<20);v=y.read(1<<20)
   if u!=v:return False
   if not u:return True
def read(p):
 with p.open('rb')as f:
  name=None;buf=bytearray()
  for row in f:
   row=row.strip()
   if not row:continue
   if row.startswith(b'>'):
    if name is not None:yield name,bytes(buf)
    name=row[1:].split()[0];buf.clear()
   else:buf.extend(row)
  if name is not None:yield name,bytes(buf)
def records(p):
 d={}
 for k,s in read(p):
  if k in d:raise ValueError('use unique first-token identifiers')
  d[k]=s.replace(b'-',b'').upper()
 return d
def main():
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('--exe',type=Path,required=True)
 a.add_argument('--famsa',type=Path,required=True)
 a.add_argument('--muscle',type=Path)
 a.add_argument('--threads',type=int,required=True)
 a.add_argument('--reps',type=int,default=3)
 a.add_argument('--backend',choices=('cpu','auto','gpu'),default='cpu')
 a.add_argument('--out',type=Path,required=True,help='New private output directory, including all predictions')
 a.add_argument('--manifest',type=Path,help='Require name and sha256 fields, keyed by input stem')
 a.add_argument('inputs',nargs='+',type=Path)
 args=a.parse_args()
 if not 1<=args.threads<=256 or args.reps<1:a.error('positive explicit threads and repeats required')
 t=str(args.threads)
 runs={'famsa':[str(args.famsa.resolve()),'-t',t],'exact':[str(args.exe.resolve()),'-t',t,'--'+args.backend]}
 if args.muscle:
  runs['acc']=[str(args.exe.resolve()),'-t',t,'--accurate']
  runs['muscle']=[str(args.muscle.resolve())]
 args.out.mkdir(mode=0o700)
 want={}
 if args.manifest:
  with args.manifest.open(encoding='utf-8-sig')as h:want={r['name']:r['sha256']for r in csv.DictReader(h)}
 meta=dict(node=socket.gethostname(),os=platform.platform(),threads=args.threads,affinity=sorted(os.sched_getaffinity(0)),
           binaries={k:sha(Path(v[0]))for k,v in runs.items()})
 (args.out/'meta.json').write_text(json.dumps(meta))
 for r in range(args.reps):
  for m in runs:(args.out/str(r)/m).mkdir(parents=True)
 env=dict(os.environ,OMP_NUM_THREADS=t,OMP_PROC_BIND='close',OMP_PLACES='cores',OMP_WAIT_POLICY='ACTIVE')
 with (args.out/'trials.jsonl').open('x')as log:
  for i,src in enumerate(sorted(args.inputs)):
   digest=sha(src)
   if args.manifest and want.get(src.stem)!=digest:raise ValueError('input digest mismatch')
   gold=records(src)
   if not gold:raise ValueError('empty input')
   for rep in range(args.reps):
    order=list(runs);k=(rep+i)%len(order)
    results={};files={}
    for m in order[k:]+order[:k]:
     dest=args.out/str(rep)/m/(src.stem+'.fa')
     files[m]=dest
     cmd=runs[m]+(['-align',str(src),'-output',str(dest),'-threads',t] if m=='muscle' else [str(src),str(dest)])
     with dest.with_suffix('.stderr').open('xb')as f:
      start=time.monotonic()
      p=subprocess.Popen(cmd,stdout=f,stderr=f,env=env)
      _,st,u=os.wait4(p.pid,0);elapsed=time.monotonic()-start
      p.returncode=os.waitstatus_to_exitcode(st)
     if p.returncode or not dest.is_file():raise RuntimeError(cmd)
     results[m]=dict(method=m,name=src.stem,run=rep,src=digest,seconds=elapsed,rss_kib=u.ru_maxrss,cmd=cmd)
    same=identical(files['famsa'],files['exact'])
    for m,rec in results.items():
     if records(files[m])!=gold:raise RuntimeError('input records changed')
     if len({len(s)for k,s in read(files[m])})!=1:raise RuntimeError('ragged alignment')
     rec.update(sha=sha(files[m]),same_exact=same)
     print(json.dumps(rec),file=log,flush=True)
    if not same:raise RuntimeError('FAMSA and Exact differ, inspect preserved outputs')
if __name__=='__main__':main()
