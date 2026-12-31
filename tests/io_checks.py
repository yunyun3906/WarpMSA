#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
import gzip,os,subprocess,sys,tempfile,pathlib,re
exe,ref=map(lambda s:pathlib.Path(s).resolve(),sys.argv[1:])
with tempfile.TemporaryDirectory() as td:
 p=pathlib.Path(td);f=p/'in.fa'
 f.write_text('>a\nACGTA\n>b\nATA\n>c\nCTAGG\n')
 env={k:v for k,v in os.environ.items() if k not in ('OMP_PLACES','OMP_PROC_BIND')}
 def call(cmd):
  return subprocess.run(cmd,capture_output=True,check=True,env=env)
 o=call([exe,f,'-'])
 nt=int(re.search(rb'\bthreads=(\d+)',o.stderr)[1])
 if hasattr(os,'sched_getaffinity'):assert nt==min(256,len(os.sched_getaffinity(0)))
 assert call([exe,'-t','0',f,'-']).stdout==o.stdout
 assert gzip.decompress(call([exe,'--gzip',f,'-']).stdout)==o.stdout
 call([ref,'-t',str(nt),f,p/'ref'])
 call([exe,'-t',str(nt),f,p/'out'])
 assert o.stdout==(p/'ref').read_bytes()==(p/'out').read_bytes()
 assert call([exe,'--tree',f,'-']).stdout.strip().endswith(b';')
print('io checks passed',nt)
