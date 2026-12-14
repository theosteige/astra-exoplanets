"""Index and reproduce cached discovery-only full-frame series.

Preserve byte hashes of the actual FFI products and the original metadata,
including failed URLs. Never try a new product on restore. No held-out data.
"""
import sys,gzip,io,json,hashlib,time
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import hybrid_ffi as h
ROOT=Path(__file__).resolve().parents[1]
INDEX=ROOT/'survey/hybrid/early_receipts.jsonl.gz'
def sha(b):return hashlib.sha256(b).hexdigest()
@lru_cache(None)
def plan():
    df,v=h.check_inputs()
    return {r.tic:r for r in df.itertuples(index=False)},v
def protect():
    ids=set(int(p.name) for p in Path('mixed_testing').glob('*')if p.name.isdigit())
    for f in (ROOT/'reports').glob('mixed*'):
        ids.update(int(p.name)for p in f.iterdir()if p.name.isdigit())
        a=f/'targets.json'
        if a.exists():ids.update(map(int,json.loads(a.read_bytes())))
        for n in ['selection.csv','scores.csv','morphology.csv']:
            p=f/n
            if not p.exists():continue
            q=pd.read_csv(p)
            if 'tic' in q:ids.update(map(int,q.tic.dropna()))
    for p in [ROOT/'survey/controls.csv',ROOT/'survey/discovery/mixed_controls.csv']:
        if p.exists():
            q=pd.read_csv(p)
            if 'tic'in q:ids.update(map(int,q.tic.dropna()))
    return ids
def parse(d):
    x=json.loads(d['header'])
    t=x['tic'];s,v=plan();u=v[t];star=s[t]
    assert sorted(u)==x['allowed'] and t==d['tic'] and type(t)is int
    m=x['records'];secs=[y['SECTOR'] for y in m]
    assert sorted(set(secs))==secs
    for y in m:
        j=int(y['SECTOR']);g=u[j]
        assert not g.reserved and int(g.tic)==t
        canonical=y['url'].replace('https://stpubdata.s3.amazonaws.com/mast/hlsp/','https://archive.stsci.edu/hlsps/')
        assert (y['kind'],canonical) in h.urls(star,g),(t,y['url'])
        assert y['nbin']>0 and y['bytes']>0 and len(y['sha256'])==64
    for j,k,*_ in x['errors']:assert k in dict(h.urls(star,u[j]))
    return star,u,m
def index():
    ban=protect();v=plan()[0]
    out=[]
    for f in sorted(h.FF.glob('*.npz')):
        t=int(f.stem)
        if t in ban or v[t].group=='control':continue
        b=f.read_bytes()
        with np.load(io.BytesIO(b),allow_pickle=False) as a:
            w=a['m'].tobytes().decode()
            d=dict(tic=t,header=w,n=len(b),sha256=sha(b))
            _,_,m=parse(d)
            if not m:continue
            assert {len(a[k])for k in ['t','p','q','exp']}=={sum(y['nbin']for y in m)}
        out.append(d)
    assert len(out)>200 and len({q['tic']for q in out})==len(out)
    save=gzip.compress(''.join(json.dumps(x,separators=(',',':'))+'\n'for x in out).encode(),mtime=0)
    if INDEX.exists():assert INDEX.read_bytes()==save
    else:
        with INDEX.open('xb')as f:f.write(save)
    print('excluded peers',len(ban),'indexed',len(out),sum(z['n']for z in out),sha(save))
def restore(d):
    r,u,m=parse(d)
    parts=[]
    for y in m:
        http=h.session().get(y['url'],timeout=(12,65))
        http.raise_for_status()
        b=http.content
        assert len(b)==y['bytes']and sha(b)==y['sha256']
        x,meta=h.parse(r,u[int(y['SECTOR'])],y['kind'],b)
        assert len(x)==y['nbin']
        parts.append(x)
        time.sleep(1.2)
    obs=np.vstack(parts)
    f=io.BytesIO()
    np.savez_compressed(f,t=obs[:,0],p=obs[:,1].astype('f4'),q=obs[:,2].astype('f4'),
        exp=obs[:,3].astype('u2'),m=np.frombuffer(d['header'].encode(),dtype='u1'))
    b=f.getvalue()
    assert sha(b)==d['sha256']and len(b)==d['n']
    return b
def operate(cmd,values):
    with gzip.open(INDEX,'rt')as f:items=[json.loads(l)for l in f]
    if cmd=='examples':
        for kind in ['spoc','qlp','tglc']:
            g=[d['tic'] for d in items if len((m:=parse(d)[2]))==1 and m[0]['kind']==kind]
            print(kind,len(g),g[:3])
        return
    if cmd in ['check','restore']:
        want=set(map(int,values))
        assert want and want<=set(d['tic']for d in items)
        for d in items:
            if d['tic']not in want:continue
            f=h.loc(d['tic'])
            if f.exists():assert sha(f.read_bytes())==d['sha256']
            if cmd=='check'or not f.exists():
                b=restore(d)
                if f.exists():assert f.read_bytes()==b
                elif cmd=='restore':
                    f.parent.mkdir(exist_ok=True)
                    with f.open('xb')as w:w.write(b)
            print(cmd,d['tic'],d['sha256'],flush=True)
        return
    assert cmd in ['audit','trim']
    if cmd=='trim':assert values==[sha(INDEX.read_bytes())]
    n=kept=freed=0;ban=protect()
    todo=[]
    for d in items:
        star,u,m=parse(d)
        p=h.loc(d['tic'])
        if not p.exists():continue
        assert p.parent==h.FF and p.is_file()and not p.is_symlink()and sha(p.read_bytes())==d['sha256']
        if d['tic'] in ban or star.group=='control':
            kept+=1;continue
        todo.append(d)
    for d in todo:
        p=h.loc(d['tic'])
        if cmd=='trim':
            assert not p.is_symlink() and p.stat().st_nlink==1 and sha(p.read_bytes())==d['sha256']
            p.unlink()
        n+=1;freed+=d['n']
    print(cmd,'checked',len(items),'eligible',n,'protected',kept,'bytes',freed)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='index':index()
    else:operate(sys.argv[1],sys.argv[2:])

