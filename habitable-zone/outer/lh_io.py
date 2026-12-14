"""Discovery-only local reader, no external requests or fallback."""
from pathlib import Path
import csv,hashlib,math,io,json
import numpy as np
P=Path('lhs')
C=Path('cheops')
TIC='318022259'
CH='6f4131026f176dc30b8304bb2de2d3b6522403b23856cef1cc371c3ec03305b4'
LEDGER='86b2616075756effa0070f2e71d2ab335e8eefc3b37cb0f21e1876f844b3c961'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    with open(p,newline='')as f:return list(csv.DictReader(f))
def allowed(code):
    p=P/'lock.json'
    if sha(p)!=code:raise ValueError('LHS 1903 allocation mismatch')
    for f,h in json.loads(p.read_bytes())['files'].items():
        if not Path(f).resolve().is_relative_to(Path.cwd())or sha(f)!=h:raise ValueError(f)
    if sha(C/'allocation.json')!=CH or sha(C/'products.json.gz')!=LEDGER:raise ValueError('historical allocation mismatch')
    old=json.loads((C/'allocation.json').read_bytes())['files']
    for f in [C/'visits.csv',C/'tess.csv',C/'products.csv']:
        if sha(f)!=old[str(f)]:raise ValueError(f)
    raw={q['file_key']:q['role']for q in read(C/'visits.csv')if q['tic']==TIC}
    assert len(raw)==35 and sum(q=='reserve'for q in raw.values())==8
    obs={q['sector']:q['role']for q in read(C/'tess.csv')if q['tic']==TIC}
    assert obs=={'20':'discovery','47':'discovery','60':'discovery'}
    rows=read(P/'inputs.csv')
    seen=set()
    for r in rows:
        key=r['key'];t=r['kind'];u=t,key
        if u in seen or r['role']!='discovery'or r['tic']!=TIC:raise ValueError(u)
        if t=='2min':
            if obs.get(key)!='discovery':raise ValueError(u)
            f=C/'raw/tess'/TIC/(key.zfill(3)+'.npz')
        else:
            if t not in ('default','rinf')or raw.get(key)!='discovery':raise ValueError(u)
            f=C/'raw'/t/TIC/(key+'.npz')
        if str(f)!=r['file']or not f.resolve().is_relative_to((C/'raw').resolve()):raise ValueError(u)
        seen.add(u)
    if len(seen)!=57:raise ValueError('wrong number of inputs')
    return rows
def arrays(code):
    for r in allowed(code):
        f=Path(r['file']);b=f.read_bytes()
        if hashlib.sha256(b).hexdigest()!=r['extracted']:raise ValueError('changed extracted archive '+str(f))
        with np.load(io.BytesIO(b))as x:a={k:x[k]for k in x.files}
        yield r,a
