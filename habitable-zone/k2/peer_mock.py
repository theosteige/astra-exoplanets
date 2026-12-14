"""No real data. Verify score symmetry, calendar grid and target exclusion."""
from types import SimpleNamespace as NS
import numpy as np
from peer_kernel import *
from peer_search import diagnostics
from imaged_kernel import template,prepare
from peer_access import PLAN,dr


def check():
    r=NS(r=.40,mass=.39,prv=28.,prg=39.,pem=95.,lum=.024,blend=.01)
    p=35.821234;e=2316.6723;d=.125
    rng=np.random.default_rng(67802)
    star={};fake={}
    for c,(start,end)in TIMES.items():
        a=np.arange(start+1.4,end-2.,CAD)
        t=a[rng.random(len(a))>.022]
        f=850.*template(t,p,e,d,CAD)
        pos=180.*rng.normal(size=len(t))
        for m in MODES:
            primary=pos+rng.normal(size=len(t))*65.-f
            star[c,m]=prepare(t,primary,CAD)
            fake[c,m]=prepare(t,-primary,CAD)
    # A fully symmetric 48-member comparison population in the event domain.
    ref={}
    for k in (5,18):
        _,n=calendar(k)
        for m in MODES:
            for w in WIDTHS:ref[k,m,w]=np.tile([48.,0.,48.,0.],(n,1))
    saved={};allhits={a:[]for a in (1,-1)}
    for w in WIDTHS:
        tests={1:star,-1:fake}
        data={1:{},-1:{}}
        for c in (5,18):
            for result in corrected(c,w,{},ref,tests):
                sg=result[0];data[sg][c]=result[1]
                if sg==1:saved[c,w]=result
            assert np.allclose(data[1][c]*[-1,1],data[-1][c])
        for sg in tests:allhits[sg]+=hits(r,w,data[sg])[0]
    results=[]
    for sg,alltrials in allhits.items():
        selected=prune(alltrials)
        matches=[h for h in selected if h['sign']==sg and abs(h['period']-p)<.003 and abs(phase(e,h['period'],h['epoch']))<.07]
        best=max(matches,key=lambda v:v['z'])
        assert best['review']
        row=dict(sign=sg,matches=len(matches),z=best['z'],p=best['period'])
        if sg==1:
            for h in selected:
                if h['order']<=3 or h['review']:diagnostics(h,saved)
            row['stable']=diagnostics(best,saved)[0]['stable']
        results.append(row)
    assert abs(results[0]['z']-results[1]['z'])<1.e-8
    v=np.array([[12.,1.],[-6.,1.],[3.,1.],[0.,0.]])
    out=np.tile([48.,0.,47.,0.],(4,1));out[0]=[48,96,240,24]
    no_self=without(out+stat(v),v)
    assert np.allclose(no_self,without(out,v*0.))
    z,w=apply(v,no_self)
    assert z[0]<.5*v[0,0]and z[1]==v[1,0]
    print('Recovery',results,'crowded score',z[0])
    dr.store(PLAN/'mock.json',dict(trials=results,reference_stars=48,unchanged_negative=z[1],crowded_after=z[0],crowded_before=v[0,0]))


if __name__=='__main__':check()
