"""K2 plus TESS exploratory search. Aligned dimming and brightening scores, two K2 reductions."""
import math, time, argparse, io, json
from collections import Counter
from types import SimpleNamespace as Row
import numpy as np
from kb_series import star, mask, reference, digest, load, schedule, K, LOCK
from kb_fetch import order, put, now, check_space
from common import flux_at
import deep_rank, triage
from deep_scan import trend
from late_kernel import dense
F=K/'discovery'
def discover(h,seq,full=False):
    lo=max(5.,h.pmin);hi=min(h.pmax,215.)
    if not seq or hi<=lo:return []
    length=h.tau*np.cbrt(np.sqrt(lo*hi))
    q={sec:trend(v,length)for sec,v in seq.items()}
    return dense(q,lo,hi,h.tau,(3.20/(109.08*h.rad))**2*1.e6,full=full)
def screen(r):
    if not (r['n']>=2 and r['n2']>=2 and r['z']>=5.05 and r['drop']>=2.58 and r['qsum']/r['n']>=.62 and r['chi']<7.0 and r['worst']>=-1.6):return False
    if r['n']==2 and r['worst']<2.68:return False
    return True
def inspect(h,r,seq,alt,raw,mode):
    o=Row(**r)
    a=triage.assess(seq,o)
    if not a or a['nvis']<2 or a['zc']<4.6 or a['leave']<2.35 or a['ntwo']<2:return
    ev=json.loads(a['details']);keps=[x for x in ev if x['sec']>=200]
    if max((x['z1'] for x in keps),default=-1)<1.9:return
    b=triage.assess(alt,o)
    if not b or b['nvis']<2 or b['zc']<3.85 or b['leave']<1.70:return
    q=json.loads(b['details'])
    common=[(x,y)for x in keps for y in q if x['sec']==y['sec']and x['n']==y['n']]
    both=max((min(x['z1'],y['z1']) for x,y in common),default=-1)
    if both<1.55:return
    n2k=sum(min(x['z1'],y['z1'])>=2. for x,y in common)
    n2t=sum(x['z1']>=2. for x in ev if x['sec']<200)
    g=dict(tic=h.tic,epic=h.epic,host=h.host,mode=mode,**r,**a)
    note,prior=deep_rank.match(g,reference()[0][h.epic])
    ctl=triage.assess(raw,o)if raw else {}
    dist=109.08*h.rad*math.sqrt((a['depthgp']+b['depthgp'])*.5e-6)
    tests=triage.forecast(o,schedule().get(h.epic,[]))
    rating=.58*min(a['zc'],b['zc'])+.42*min(a['leave'],b['leave'])-.30*max(0.,-a['zmin']-1)
    g.update(tied=bool(prior),known=note,rr=dist,flux=flux_at(r['p'],h.rad,h.mass,h.teff),visits=tests,ntest=len(tests),
             k2_both=both,k2_n2=n2k,tess_n2=n2t,alt_z=b['zc'],alt_leave=b['leave'],alt_dep=b['depthgp'],alt_err=b['sgp'],alt_min=b['zmin'],
             alt_n=b['nvis'],alt_fixed=b['dln_fixed'],alt_detail=b['details'],raw_z=ctl.get('zc',0.),raw_leave=ctl.get('leave',0.),raw_fixed=ctl.get('dln_fixed',0.),rank=rating)
    g['pass_screen']=bool(not prior and min(a['zc'],b['zc'])>=5.45 and min(a['leave'],b['leave'])>=3.1
       and min(a['zmin'],b['zmin'])>=-1.7 and both>=2.3 and n2k+n2t>=2 and min(a['cover'],b['cover'])>=.66
       and min(a['side'],b['side'])>=.1 and .2<=dist<=2.60 and a['dln_fixed']>0 and b['dln_fixed']>0)
    return g
def fit(e):
    h=star(e);sff,pdc,tes,raw,prov=load(e)
    st=time.monotonic();ct=Counter();peaks=[];short=[];keys=set()
    modes=[('sff',sff,pdc),('pdc',pdc,sff)]
    for name,primary,other in modes:
        joined=dict(sorted({**primary,**tes}.items()));alt=dict(sorted({**other,**tes}.items()))
        runs=[(name+'+T',joined,alt,{**other,**raw})]
        # Repeated high-precision K2 events can be diluted by an unconstrained TESS extrapolation.
        if tes and (h.pmin<=81. or len(primary)>1):runs.append((name,primary,other,{}))
        if not primary:continue
        for mode,seq,check,rawseq in runs:
            c=Counter()
            full=(len(seq)<=2 or h.pmin<37.) and not ('+T'in mode and len(seq)>2)
            periods=discover(h,seq,full)
            ct[mode+'_peaks']=len(periods)
            for v in periods:
                if not h.pmin<=v['p']<=min(215.,h.pmax):continue
                if not screen(v):continue
                peaks.append(dict(mode=mode,**v))
                k=(v['sign'],v['n']==2)
                if c[k]>=9:continue
                c[k]+=1;ct['assess']+=1
                g=inspect(h,v,seq,check,rawseq,mode)
                if not g:continue
                short.append(g)
                if g['pass_screen']:ct['dips'if g['sign']==1 else'bright']+=1
    return dict(epic=e,tic=h.tic,lock=LOCK,provenance=prov,masks=len(mask(e)),stats=dict(ct),peaks=peaks,
         screen=sorted(short,key=lambda x:-x['rank']))
def run(lo,hi):
    assert not (K/'prospective/freeze.json').exists()
    start=time.monotonic()
    for j,e in enumerate(order()[lo:hi],lo):
        dst=F/f'{e}.json'
        if dst.is_file():continue
        check_space()
        try:r=fit(e)
        except FileNotFoundError as err:print('missing',e,err,flush=True);continue
        r['utc']=now()
        put(dst,json.dumps(r,sort_keys=True,allow_nan=False).encode())
        v=[(round(x['p'],5),round(x['rank'],2),int(x['sign']),x['mode'],x['ntest']) for x in r['screen'] if x['pass_screen']]
        print(j,e,round(time.monotonic()-start,1),sum(n for k,n in r['stats'].items()if k.endswith('_peaks')),r['stats'].get('assess',0),len(r['screen']),v[:8],flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('lo',type=int,nargs='?',default=0);parser.add_argument('hi',type=int,nargs='?',default=278)
    a=parser.parse_args();run(a.lo,a.hi)
