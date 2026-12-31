# SPDX-License-Identifier: GPL-3.0-only
"""Streaming integrity and a reference-only SP/TC implementation.
All counts refer to the structural subset, never the added homologues."""
import hashlib, gzip, itertools, json
from collections import Counter
from pathlib import Path
def opened(path):
    with open(path,'rb') as f: gz=f.read(2)==b'\x1f\x8b'
    return (gzip.open if gz else open)(path,'rb')
def digest(path, raw=False):
    with (open(path,'rb') if raw else opened(path)) as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def rows(path):
    with opened(path) as f:
        header=None; row=[]
        for l in f:
            l=l.strip()
            if not l:continue
            if l.startswith(b'>'):
                if header is not None:yield header,b''.join(row)
                row=[]; header=l[1:].strip()
            else:
                if not header:raise ValueError("missing FASTA header")
                row.append(l)
        if header is not None: yield header,b''.join(row)
def ungap(s):
    return s.replace(b'-',b'').replace(b'.',b'')
def positions(aln):
    if not aln or len({len(x) for x in aln})!=1: raise ValueError("unequal or missing rows")
    pos=[0]*len(aln)
    for col in zip(*aln):
        for j,b in enumerate(col):
            if b not in (45,46):pos[j]+=1
        t=tuple(0 if b in (45,46) else pos[j] for j,b in enumerate(col))
        if any(t):yield t
def evaluate(ref, test):
    # Project onto reference rows and discard columns empty after projection.
    if len(ref)<2 or len(ref)!=len(test):raise ValueError("invalid number of references")
    if any(ungap(x).upper()!=ungap(y).upper() for x,y in zip(ref,test)):raise ValueError("reference sequence changed")
    rc=list(positions(ref)); tc=set(positions(test))
    tested=[{} for _ in test]
    for col_id,col in enumerate(sorted(tc)):
        for i,j in enumerate(col):
            if j:tested[i][j]=col_id
    a=b=info=ti=0
    for col in rc:
        matches=Counter(tested[i][j] for i,j in enumerate(col) if j)
        n=sum(matches.values())
        b+=n*(n-1)//2
        a+=sum(c*(c-1)//2 for c in matches.values())
        if n>1:
            info+=1;ti+=int(col in tc)
    if not b:raise ValueError('no reference pairs')
    t=len(set(rc)&tc)
    return dict(ref_rows=len(ref),correct_pairs=a,total_pairs=b,correct_cols=t,total_cols=len(rc),
                sp=a/b,tc=t/len(rc),tc_multi=ti/info,n_multi=info,ref_only_test_width=len(tc))
def score_file(ref,aln):
    r=list(rows(ref));ids=[x[0].split()[0] for x in r]
    if len(set(ids))!=len(ids):raise ValueError("duplicate reference ID")
    wanted=set(ids); t={}
    for h,s in rows(aln):
        x=h.split()[0]
        if x in wanted:
            if x in t: raise ValueError("non-unique sequence identifier in test")
            t[x]=s
    if len(t)!=len(ids): raise ValueError(f"{len(t)} of {len(ids)} references found")
    return evaluate([s for h,s in r],[t[i] for i in ids])
def verify(src,aln,ref=None):
    a,b=rows(src),rows(aln)
    ca=Counter(); cb=Counter()
    width=None;reordered=casechanges=bad=zero=0
    used=0;count=0
    table=bytes(int(i not in (45,46)) for i in range(256))
    gaps=hashlib.sha256(); exact_semantics=hashlib.sha256()
    crows=cbytes=diff_symbols=0
    for u,v in itertools.zip_longest(a,b):
        if u is None or v is None:raise ValueError('row count mismatch')
        h,x=u; g,y=v; count+=1
        if width is None:width=len(y)
        if not width or len(y)!=width:raise ValueError('ragged output')
        if len(ungap(y))==0:zero+=1
        p,q=ungap(x),ungap(y)
        if h!=g:reordered+=1
        layout=y.translate(table)
        used |= int.from_bytes(layout,'little')
        gaps.update(layout);gaps.update(b'\n')
        exact_semantics.update(g+b'\n'+y.upper()+b'\n')
        if p!=q:
            casechanges+=1
            if h==g and p.upper()==q.upper():
                crows+=1
                cbytes+=sum(i!=j for i,j in zip(p,q))
            elif h==g:diff_symbols+=1
        if h!=g or p.upper()!=q.upper():
            bad+=1
            ca[(h,p.upper())]+=1; cb[(g,q.upper())]+=1
    if count==0:raise ValueError('empty')
    same_bag=ca==cb
    rec=dict(n_output=count,width=width,empty_rows=zero,changed_headers_or_order=reordered,
        changed_lettercase_or_row=casechanges,changed_rows_ignore_case=bad,
        preserves_names_sequences=same_bag,strict_roundtrip=(not reordered and not casechanges and not zero),
        gap_sha256=gaps.hexdigest(),upper_sha256=exact_semantics.hexdigest(),
        case_only_rows=crows,case_only_chars=cbytes,noncase_rows=diff_symbols,
        allgap_cols=width-used.bit_count(),fasta_sha256=digest(aln))
    if ref is not None:
        try:rec.update(score_file(ref,aln))
        except Exception as e:rec['score_error']=repr(e)
    return rec
def selfcheck():
    exact=[b'A-C',b'ABC',b'AB-']
    r=evaluate(exact,exact)
    assert (r['correct_pairs'],r['total_pairs'],r['correct_cols'],r['total_cols'])==(5,5,3,3)
    shifted=[b'AC-',b'ABC',b'AB-']
    r=evaluate(exact,shifted)
    assert (r['correct_pairs'],r['total_pairs'],r['correct_cols'],r['total_cols'])==(4,5,1,3)
    a=evaluate(exact,[b'-A-C',b'-ABC',b'-AB-']);assert a['tc']==1 and a['sp']==1
    s=evaluate([b'AB',b'A-'],[b'AB',b'A-'])
    assert s['tc_multi']==1 and s['n_multi']==1
    try:evaluate(exact,[b'AA-',b'ABC',b'AB-'])
    except ValueError:pass
    else:raise AssertionError('failed to reject changed residues')
    print('Scoring controls passed')
if __name__=='__main__':selfcheck()
