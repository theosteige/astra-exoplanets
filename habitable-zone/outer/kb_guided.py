"""K2-seeded frequency scan of all TESS discovery epochs. Does not require a second peak seed."""
import math, os, json, sys, subprocess, ctypes as ct
from types import SimpleNamespace as Row
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter1d
from kb_series import K,load,star,reference,schedule
from kb_fetch import order,put,now
from kb_scan import inspect
from deep_scan import trend
import triage
@lru_cache(None)
def library():
    so=Path('kb_guided.so')
    if not so.exists()or so.stat().st_mtime<max(Path(s).stat().st_mtime for s in ['kb_guided.cpp','transit_kernel.cpp']):
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fPIC','-shared','kb_guided.cpp','-o',str(so)],check=True)
    lib=ct.CDLL(str(so.resolve()));ptr=ct.c_void_p; i=ct.c_int; d=ct.c_double
    lib.intervals.argtypes=[i,ptr];lib.intervals.restype=i
    lib.maps.argtypes=[ptr,ptr,i,d,d,i,i,i,i,i,ptr,d,d];lib.maps.restype=d
    lib.guided.argtypes=[ptr,i,i,i,d,d,d,d,d,d,d,ptr,i];lib.guided.restype=i
    return lib
def allowed(x):
    return x['floor']>=2.70 and min(x['s_wing'],x['p_wing'])>.15 and min(x['s_cover'],x['p_cover'])>=.55 and .2<x['rp']<=2.70 and .38<x['s_d']/max(1.,x['p_d'])<2.65
def paths(seq,x):
    lib=library();step=168
    epoch=x['mid'];lo=x['pl'];hi=x['ph'];d=x['hours']/24.;sg=x['sign'];dep=x['depth']
    sd=np.hypot(max(x['s_sd'],x['p_sd']),.19*dep)
    base=math.floor(min(z[0][0]for z in seq.values())*step)-1
    end=math.ceil(max(z[0][-1]for z in seq.values())*step)+1
    X=np.zeros((end-base+1,4),dtype='f4');bounds=[]
    for sec,v in seq.items():
        t,y,cad,wn=trend(v,d)
        j=math.ceil(t[0]*step);k=math.floor(t[-1]*step)
        if lib.maps(t.ctypes.data,y.ctypes.data,len(t),d,cad,sec,j,k,base,step,X.ctypes.data,wn,2.15)>0.:
            bounds.append((j-base,k-base))
    if not bounds:return []
    slots=np.asarray(sorted(bounds),dtype='i4')
    assert lib.intervals(len(slots),slots.ctypes.data)==0
    baseline=max(abs(epoch-base/step),abs(end/step-epoch));frac=.13*d/baseline
    cap=3+math.ceil(math.log(hi/lo)/math.log1p(frac))
    if cap>2500000:raise ValueError(cap)
    out=np.empty((cap,10),dtype='f8')
    n=lib.guided(X.ctypes.data,len(X),base,step,epoch,lo,hi,frac,sg,dep,sd,out.ctypes.data,cap)
    assert n>=0
    if n==0:return []
    y=out[:n];best=np.argsort(-y[:,1]);chosen=[]
    for ix in best:
        p,s,da,zt,nt,nk,mx,mn,first,last=y[ix]
        if any((abs(first-u)<.45*d and abs(last-v)<.45*d and nt==n1) for u,v,n1 in chosen):continue
        chosen.append((first,last,nt))
        yield dict(sign=sg,hours=x['hours'],p=p,epoch=epoch,depth=da,seed_depth=dep,seed_weak=x['floor'],guide_ll=s,guide_z=zt,guide_nt=int(nt),guide_nk=int(nk),first_guide=first,last_guide=last)
        if len(chosen)>=14:return
def evaluate(e,anchors):
    sff,pdc,tes,raw,_=load(e)
    out=[];attempts=0
    if tes:
        h=star(e);seq={**sff,**tes};alt={**pdc,**tes};check={**pdc,**raw}
        for x in anchors:
            for r in paths(seq,x):
                attempts+=1
                g=inspect(h,r,seq,alt,check,'anchor')
                if not g:continue
                gt=triage.assess(tes,Row(**r))
                g['tess_z']=gt.get('zc',0.)
                g['tess_ll']=gt.get('dln_fixed',0.)
                g['tess_leave']=gt.get('leave',0.)
                out.append(g)
    return dict(epic=e,attempts=attempts,nanchors=len(anchors),screen=sorted(out,key=lambda r:-r['rank']))
def run():
    assert not (K/'prospective/freeze.json').exists()
    for j,e in enumerate(order()):
        src=K/'anchors'/f'{e}.json';dst=K/'guided'/src.name
        if dst.exists():continue
        anchors=[v for v in json.loads(src.read_bytes())['rows']if allowed(v)]
        if not anchors:continue
        q=evaluate(e,anchors)
        put(dst,json.dumps(q,sort_keys=True,allow_nan=False).encode())
        print(j,e,q['nanchors'],q['attempts'],len(q['screen']),[(round(float(x['p']),4),int(x['sign']),round(float(x['rank']),2),x['ntest'])for x in q['screen']if x['pass_screen']][:5],flush=True)
if __name__=='__main__':run()
