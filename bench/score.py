#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Score BAliBASE 3 XML core blocks and verify against its official bali_score 3.01.
Inputs are FASTA files under <method>/RV11_BBS11001.fa, potentially in tar archives.
All numbers are fractions. Do not silently discard unscorable results.
"""
import argparse,csv,gzip,hashlib,io,json,os,re,statistics,struct,subprocess,sys,tarfile,tempfile
from collections import Counter,defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET

ARCHIVE_SHA='5378cf4e2e0741f788a0175d4fcb78c54387102b243e8de16c5e2cafed928190'
FILE=re.compile(r'^(RV(?:11|12|20|30|40|50)_BBS?\d{5})(?:\.([a-zA-Z0-9_-]+))?\.(?:afa|fa|fasta|aln|tfa)(?:\.gz)?$',re.I)
def need(condition,msg):
    if not condition: raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def comb2(k):return k*(k-1)//2
def f32(x):return struct.unpack('f',struct.pack('f',x))[0]

def fasta(b):
    if b.startswith(b'\x1f\x8b'): b=gzip.decompress(b)
    records={};label=None
    for raw in b.splitlines():
        line=raw.strip()
        if not line:continue
        if line.startswith(b'>'):
            label=line[1:].split()[0].decode('ascii')
            need(label and label not in records,'missing or duplicate identifier '+repr(label))
            records[label]=[]
        else:
            need(label,'residues before identifier')
            records[label].append(b''.join(line.split()).upper().replace(b'.',b'-'))
    return {key:b''.join(value)for key,value in records.items()}

def readref(xml):
    aln=ET.fromstring(xml).find('alignment')
    keys=[];rows=[]
    for r in aln.findall('sequence'):
        keys.append(r.findtext('seq-name').strip())
        rows.append(''.join(r.findtext('seq-data').split()).upper().encode('ascii'))
    n=len(keys)
    need(n>1 and len(set(k.upper()for k in keys))==n,'nonunique label')
    cols=[r for r in aln.findall('column-score') if r.findtext('colsco-name')=='coreblock']
    need(len(cols)==1,'expected exactly one coreblock annotation')
    flags=list(map(int,cols[0].findtext('colsco-data').split()))
    need(1 in flags and set(flags)<={-1,0,1},'invalid coreblock values')
    need(all(len(row)==len(flags) and re.fullmatch(b'[A-Z-]+',row) for row in rows),'invalid sequence or annotation width')
    # Direct residue-index representation. Ignore all non-core residues for SP,
    # but keep them in the prediction when checking exact gapped column equality.
    core=[[] for _ in range(flags.count(1))]
    indices={j:k for k,j in enumerate(j for j,m in enumerate(flags)if m==1)}
    for i,row in enumerate(rows):
        rank=-1
        for col,v in enumerate(row):
            if v!=45:
                rank+=1
                if flags[col]==1:core[indices[col]].append((i,rank))
    need(all(len(col)>=2 for col in core),'singleton/empty core column not supported')
    return keys,rows,core

def score(ref,test,allow_empty_columns=False):
    keys,rows,core=ref
    need(set(keys)==set(test),'reference/test identifiers differ '+repr(sorted(set(keys)^set(test))[:3]))
    sizes=set(map(len,test.values()))
    need(len(sizes)==1,'alignment has different row lengths')
    width=sizes.pop()
    occ=[0]*width;positions=[]
    for key,row in zip(keys,rows):
        line=test[key]
        need(line.replace(b'-',b'')==row.replace(b'-',b''),'residues changed: '+key)
        loc=[j for j,x in enumerate(line)if x!=45]
        for j in loc:occ[j]+=1
        positions.append(loc)
    need(width>0 and (allow_empty_columns or min(occ)>0),'empty predicted column')
    n=len(keys); ncore=len(core)
    hit=possible=full=first=exact_layout=missing=0
    for col in core:
        predicted=Counter(positions[i][a]for i,a in col)
        hit+=sum(comb2(v)for v in predicted.values())
        possible+=comb2(len(col))
        missing+=len(col)<n
        first+=col[0][0]==0
        if len(predicted)==1:
            full+=len(col)==n
            exact_layout+=occ[next(iter(predicted))]==len(col)
    # The official XML path treats every marked column as a full N-row block
    # and evaluates TC using first-reference-row core positions as denominator.
    # Its TC display uses integer truncation at percent precision.
    all_pairs=comb2(n)*ncore
    need(first>0,'no first-row core residues')
    sp=hit/all_pairs
    tc=full/first
    sp_print=float(format(f32(f32(hit)/f32(all_pairs)),'.3f'))
    tc_print=int(f32(f32(full*100)/first))/100
    return dict(rows=n,width=width,core_cols=ncore,core_gapped=missing,correct_pairs=hit,pairs_official=all_pairs,
                pairs_observed=possible,correct_allrows=full,firstcore=first,correct_layout=exact_layout,
                sp_exact=sp,tc_exact=tc,sp_observed=hit/possible,tc_observed=exact_layout/ncore,
                sp_reprinted=sp_print,tc_reprinted=tc_print)

def official(program,work,xml,ref,test):
    keys,rows,core=ref
    # Preserve biological sequences, use XML order and a 50-character MSF block.
    # The official C parser uses a fixed 30-character label field.
    need(all(len(k)<=30 and ' ' not in k for k in keys),'name too long for bali_score')
    with (work/'test.msf').open('wb') as f:
        f.write(b'PileUp\n\n//\n\n')
        for start in range(0,len(test[keys[0]]),50):
            for k in keys:
                f.write(k.encode('ascii')+b' '+test[k][start:start+50]+b'\n')
            f.write(b'\n')
    (work/'ref.xml').write_bytes(xml)
    p=subprocess.run([program,'ref.xml','test.msf'],cwd=work,capture_output=True,timeout=20)
    text=p.stdout.decode('latin1')
    need(p.returncode==0 and 'Using core blocks defined' in text,'official CLI failed '+str(p.returncode)+' '+p.stderr.decode('latin1')[-150:]+' '+text[-140:])
    m=re.search(r'(?m)^auto\s+\S+\s+([0-9.]+)\s+([0-9.]+)',text)
    need(m,'missing official scores')
    return float(m[1]),float(m[2])

def candidates(paths):
    for p in paths:
        if p.is_dir():
            for q in sorted(p.rglob('*')):
                if q.is_file() and FILE.match(q.name):yield q,q.read_bytes()
        elif FILE.match(p.name):
            yield p,p.read_bytes()
        else:
            with tarfile.open(p)as z:
                for f in z:
                    if f.isfile() and FILE.match(Path(f.name).name):
                        yield Path(f.name),z.extractfile(f).read()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--tests',nargs='+',type=Path,default=[])
    p.add_argument('--official',type=Path)
    p.add_argument('--selfcheck',action='store_true')
    p.add_argument('--require-full',action='store_true',help='require 386 files per detected method')
    a=p.parse_args()
    os.umask(0o077)
    need(sha(a.archive.read_bytes())==ARCHIVE_SHA,'unexpected BAliBASE archive')
    need(a.tests or a.selfcheck,'provide test files or use --selfcheck')
    xmls={};inputs={}
    with tarfile.open(a.archive) as z:
        for m in z:
            path=Path(m.name);name=path.parent.name+'_'+path.stem
            if path.suffix in ('.tfa','.xml') and name.startswith('RV'):
                dst=inputs if path.suffix=='.tfa' else xmls
                need(name not in dst,'duplicate archive member')
                dst[name]=z.extractfile(m).read()
    need(len(xmls)==386 and xmls.keys()==inputs.keys(),'missing reference')
    refs={k:readref(v) for k,v in xmls.items()}
    for k,(ids,rows,_) in refs.items():
        need({label:row.replace(b'-',b'')for label,row in zip(ids,rows)}==fasta(inputs[k]),'reference/input mismatch '+k)
    prog=str(a.official.resolve(strict=True))if a.official else None
    def items():
        if a.selfcheck:
            for k,(ids,rows,_) in sorted(refs.items()):
                yield 'SELF',k,b''.join(b'>'+i.encode()+b'\n'+r+b'\n'for i,r in zip(ids,rows))
        for path,b in candidates(a.tests):
            m=FILE.match(path.name)
            yield m[2] or path.parent.name or 'test',m[1].upper(),b
    counters=defaultdict(list);seen=set();errors=0
    names=['method','name','ok','error','source_sha','xml_sha','test_sha','rows','width','core_cols','core_gapped',
           'correct_pairs','pairs_official','pairs_observed','correct_allrows','firstcore','correct_layout','sp_exact','tc_exact',
           'sp_observed','tc_observed','sp_reprinted','tc_reprinted','sp_official','tc_official','official_match']
    with tempfile.TemporaryDirectory(dir='.') as wd,a.out.open('x',newline='',encoding='utf8')as f:
        writer=csv.DictWriter(f,fieldnames=names);writer.writeheader()
        for method,k,b in items():
            rec=dict(method=method,name=k,ok=0,error='',test_sha=sha(b))
            try:
                need((method,k)not in seen,'duplicate key')
                seen.add((method,k))
                rec.update(source_sha=sha(inputs[k]),xml_sha=sha(xmls[k]))
                test=fasta(b)
                res=score(refs[k],test,allow_empty_columns=method=='SELF');rec.update(res)
                if method=='SELF':
                    need(res['sp_observed']==res['tc_observed']==1.0,'self-score mismatch')
                if prog:
                    sp,tc=official(prog,Path(wd),xmls[k],refs[k],test)
                    match=(sp,tc)==(res['sp_reprinted'],res['tc_reprinted'])
                    rec.update(sp_official=sp,tc_official=tc,official_match=int(match))
                    need(match,'official/independent mismatch')
                rec['ok']=1
                counters[method].append(rec)
            except Exception as e:
                rec['error']=repr(e);errors+=1
                print(method,k,repr(e),file=sys.stderr,flush=True)
            writer.writerow(rec);f.flush()
    for method,lst in sorted(counters.items()):
        result=dict(method=method,n=len(lst),unique_sources=len({r['source_sha']for r in lst}),gap_cases=sum(r['core_gapped']>0 for r in lst))
        for field in ['sp_official','tc_official','sp_exact','tc_exact','sp_observed','tc_observed']:
            if field in lst[0]:result[field]=statistics.mean(r[field]for r in lst)
        print(json.dumps(result),flush=True)
        if a.require_full and len(lst)!=386:errors+=1
    if (a.tests and not any(k!='SELF' for k in counters)) or not counters: errors+=1
    print('scoring_errors',errors,flush=True)
    return 1 if errors else 0
if __name__=='__main__':sys.exit(main())
