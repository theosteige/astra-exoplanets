"""Check a near-coincidence with a known ephemeris and angular common mode.

Reads C5 only. K2-124 b serves as a catalog-only clock. Its photometry is never read.
All local fits are descriptive because the single was chosen after selection.
"""
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sparse_event_search import load,inputs,save
from sparse_event_kernel import fit,mad,CAD,shape

E=211950843
T=2309.1786911
D=.12848918654
REF=2309.18106
P=6.413651


def run(digest):
    stars=load(digest)
    sample=sorted([e for e,r in stars.items()if r.train==(5,)])
    ra=np.radians([float(stars[e].ra) for e in sample])
    dec=np.radians([float(stars[e].dec) for e in sample])
    xy=np.c_[np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)]
    dist=np.degrees(2*np.arcsin(np.linalg.norm(xy-xy[sample.index(E)],axis=1)/2))
    rows=[];cross=[];flux=[]
    for rank,j in enumerate(np.argsort(dist)):
        e=sample[j]
        _,fc,ss,_=inputs(e,5)
        for label,series in [('FCOR',fc[0]),('SFF',ss[0])]:
            c,t,f,s=series[:4]
            if e==E:
                for cycle in range(12):
                    tc=REF+cycle*P
                    for degree,radius in [(1,3.5),(2,4.25)]:
                        w=fit(t,f,s,tc,D,1,degree,radius)
                        if w:cross.append(dict(epic=e,source=label,cycle=cycle,degree=degree,**w))
            w=fit(t,f,s,T,D,1,1,3.5)
            if w:rows.append(dict(epic=e,source=label,angle_deg=dist[j],rank=rank,**w))
            if rank>24:continue
            keep=np.abs(t-T)<.47
            u=t[keep]-T
            good=np.abs(u)>.08
            if min(sum((u>0)&good),sum((u<0)&good))<4:continue
            y=f[keep]
            for rep in range(4):
                res=y-np.polyval(np.polyfit(u[good],y[good],1),u)
                sc=max(s,mad(res[good]))
                good=(np.abs(u)>.08)&(np.abs(res)<4.*sc)
            flags=series[5][keep] if label=='FCOR'else np.full(len(u),-1)
            for a,b,fl in zip(u,res,flags):
                flux.append(dict(epic=e,source=label,relative=a,offset=round(a/CAD),flags=fl,
                                 rank=rank,residual=b,sigma=sc,z=-b/sc))
    save('k2124_clock',cross);save('circle',rows);save('target_neighbors',flux)
    a=pd.DataFrame(cross)
    for k,x in a.groupby(['source','degree']):
        for name,b in {'all':x,'later':x[x.cycle>0]}.items():
            w=b.error**-2;s=w.sum()**-.5;y=np.average(b.depth,weights=w)
            print(k,name,len(b),round(y),round(s),round(y/s,3))
    f=pd.DataFrame(flux)
    y=pd.DataFrame(rows)
    for src,x in y.groupby('source'):
        ref=f[(f.source==src)&(f['rank']>0)]
        target=f[(f.source==src)&(f['rank']==0)].copy()
        target['neighbor_mean']=target.offset.map(ref.assign(z=ref.z.clip(-3,3)).groupby('offset').z.mean())
        target['neighbor_med']=target.offset.map(ref.groupby('offset').z.median())
        print(src);print(target.query('abs(offset)<=6')[['offset','flags','relative','z','neighbor_mean','neighbor_med']].round(3).to_string(index=False))
        for name,sub in {'24':x.query('0<rank<=24'),'rest':x.query('rank>24')}.items():
            print(name,len(sub),np.round([sub.z.median(),sub.z.clip(-3,3).mean(),sub.z.min(),sub.z.max()],3))
    print(y.query('0<rank<=24').pivot(index='epic',columns='source',values='z').sort_values('FCOR',ascending=False).head(5).round(3))


if __name__=='__main__':run(sys.argv[1])
