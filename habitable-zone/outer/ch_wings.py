"""Sideband-asymmetry diagnostic and exact-epoch inner-planet check before the RV test."""
import numpy as np,json
from ch_modes import TARGETS,selected
from ch_series import refs,tess_curve,star,read,C,Row
from ch_inventory import write
import triage
def run():
    arr=[]
    for t in [439403362,218263393,406941612,178351350]:
        a=json.loads((C/'dense'/(str(t)+'.json')).read_bytes())
        seq=tess_curve(t)
        for ix,g in enumerate(a['rows']):
            if g['sign']!=1 or not g['screen']:continue
            for obs in json.loads(g['details']):
                sec=obs['sec'];mid=obs['btjd']
                x,y,cad,w=seq[sec];q=(x-mid)*24./g['hours']
                z=np.median(y[abs(q)<.32]);left=(q> -1.6)&(q<-.6);right=(q>.6)&(q<1.6)
                a1=np.median(y[left])-z if left.any()else None
                a2=np.median(y[right])-z if right.any()else None
                arr.append(dict(tic=t,index=ix,p=g['p'],mid=mid,sector=sec,depth=g['depthgp'],left=a1,right=a2,peak_sigma=(y[abs(q)<2.].max()-z)/w,wing_min=min(a1,a2)if a1 is not None and a2 is not None else None))
    write('wings.csv',arr)
    t=406941612;a=refs()[0][t][0]
    q=Row(p=a.p,epoch=a.e,sign=1,hours=a.width,depth=a.depth)
    rows=[]
    for raw in [False,True]:
        z=tess_curve(t,unmask=a.p,raw=raw);r=triage.assess(z,q)
        print(a.name,raw,round(r['zc'],2),round(r['depthgp']),r['nvis'],r['ntwo'])
        rows.append(dict(tic=t,name=a.name,raw=raw,p=a.p,epoch=a.e,hours=a.width,depth=a.depth,**r))
    write('inner_control.csv',rows)
if __name__=='__main__':run()
