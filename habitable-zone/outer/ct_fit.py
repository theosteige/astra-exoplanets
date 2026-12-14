"""Symmetric flux signs and timing spectra on the historical CT discovery subset."""
from tt_fit import *
from tx_fit import diagnostic
import tt_scan
T=Path('community')
def access(code):
    p=T/'allocation.json'
    if sha(p)!=code:raise ValueError('incorrect CT lock')
    for f,h in json.loads(p.read_bytes())['files'].items():
        if not Path(f).resolve().is_relative_to(Path.cwd())or sha(f)!=h:raise ValueError(f)
    a=gzrows(T/'allvis.csv.gz')
    h=read(T/'history.csv')
    banned={(x['tic'],x['sector'])for x in h if x['role']in ['reserve','holdout','test']}
    good={(x['tic'],x['sector'])for x in h if x['discovery']=='True'and x['role']=='discovery'and x['method']=='2min'}
    keys={(x['tic'],x['sector'])for x in a}
    if len(a)!=171 or len(keys)!=171 or len(banned)!=68 or not keys<=good or keys&banned:raise ValueError('unsafe allocation')
    for x in a:
        if x['method']!='2min'or x['role']!='discovery'or not x['cache']:raise ValueError(x['tic'])
        if x['origin']!=('previous'if x['tic']=='259377017'else'outer'):raise ValueError('origin')
        if Path(x['cache']).is_absolute()or '..'in Path(x['cache']).parts:raise ValueError('path')
    return a
def read_arrays(r):
    data=known(r)
    if data is None:raise FileNotFoundError(r['cache'])
    return data
def motion(vis,rows):
    sums=[];epochs=[]
    for r in rows:
        g,ev=events(r,vis,rows);both=[]
        for sign in [1,-1]:
            if sign<0:
                for v in ev:v.mat[::2]*=-1.
            t=template(g,ev)if len(ev)>=3 else None
            score=reverse=dep=ratio=0.;det=False;tt=[]
            if t is not None:
                score,reverse,dep=t.z,t.reverse,t.depth;ratio=dep/float(r['depth_ppm'])
                det=bool(score>=6.5 and score>1.15*reverse and .24<ratio<2.25)
                if det:tt=eventrows(r,g,ev,t)
            for q in tt:q['sign']=sign
            both.append((score,reverse));sums.append(dict(**r,sign=sign,nsectors=len(vis),nevents=len(ev),z=score,reverse=reverse,depth=dep,ratio=ratio,width=t.width if t else '',ingress=t.ingress if t else '',center=t.center if t else '',slope=t.slope if t else '',recover=int(det),measured=len(tt),strict=sum(x['strict']for x in tt)))
            epochs.extend(tt)
        np.testing.assert_allclose(both[0],both[1][::-1],atol=1.e-11,rtol=1.e-11)
    return sums,epochs
def run(code):
    v=access(code);stars=defaultdict(list);assigned=defaultdict(list)
    for r in read(T/'clocks.csv'):stars[r['tic']].append(r)
    for r in v:assigned[r['tic']].append(r)
    rec=[];fits=[];ev=[]
    for t,rows in stars.items():
        seq=[]
        for r in assigned[t]:
            a=read_arrays(r);seq.append((int(r['sector']),*a,float(r['crowd'])))
            rec.append(dict(tic=t,sector=r['sector'],n=len(a[0]),array_sha256=array_hash(a)))
        q,e=motion(seq,rows);fits.extend(q);ev.extend(e)
        print(t,[(x['sign'],round(x['z'],2),x['strict'])for x in q],flush=True)
    write(T/'samples.csv',rec);write(T/'signed.csv',fits);write(T/'signed_events.csv.gz',ev)
    pos=[r for r in fits if r['sign']==1];keep=[r for r in ev if r['sign']==1]
    write(T/'fits.csv',pos);write(T/'events.csv.gz',keep)
    tt_scan.V=T;tt_scan.run();timing=[]
    for r in pos:
        m=diagnostic(r,[v for v in keep if v['id']==r['id']and v['strict']])
        if m:timing.append(m)
    if timing:write(T/'sparse.csv',sorted(timing,key=lambda r:r['p']))
    for s in [1,-1]:
        a=[r for r in fits if r['sign']==s and r['status']=='explore'];print('science',s,len(a),sum(q['recover']for q in a),sum(q['strict']for q in a),flush=True)
    print('inputs',len(rec),sum(q['n']for q in rec),flush=True)
if __name__=='__main__':run(sys.argv[1])
