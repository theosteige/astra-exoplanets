"""Field-star controls for the two additional TOI signals."""
from multi_peer_fit import basic,field_stats
import numpy as np,pandas as pd,sys
from pathlib import Path
def measure(t,dir,wins,mods):
    rows=[];z=[]
    for s,k,i,tc in wins:
        v=basic(t,s,tc,mods[k],other_bodies=mods)
        if v is None:print('no controls',s,k,i,flush=True);continue
        for mode in ('plain','own','peerPos','mom3'):
            a=pd.DataFrame(field_stats(v,mode))
            if not len(a):continue
            a['k']=k;a['cycle']=i
            rows.append(a)
            for typ,g in a.groupby('typ'):
                star=g[g.i==0]
                if not len(star):continue
                r=star.iloc[0];d=g[g.i!=0]
                z.append(dict(tic=t,k=k,s=s,cy=i,mid=tc,mode=mode,typ=typ,depth=r.depth,err=r.err,z=r.z,n=len(d),nz3=sum(d.z>3),inv3=sum(d.z< -3.),loss=sum(d.z>0),medz=d.z.median(),medppm=d.depth.median(),pmax=d.z.max()))
    if rows:pd.concat(rows,ignore_index=True).to_csv(dir/'peer_measure.csv',index=False)
    b=pd.DataFrame(z)
    if len(b):
        b.to_csv(dir/'peers.csv',index=False)
        print(b[(b.typ==1)&(b['mode']=='plain')][['s','k','cy','depth','err','z','n','nz3','inv3','loss','medz','medppm']].round(2).to_string(index=False))
def run(tag):
    if tag=='2256':
        import tic262_pixels as p
    else:import tic425_pixels as p
    measure(p.T,p.HOME,[(s,k,i,tc) for s in p.SECS for k,i,tc in p.events(s)],p.models())
if __name__=='__main__':
    for k in sys.argv[1:]:run(k)
