"""Blind-to-late-sector checks of signed timing propagation and matched scoring.

Apply actual D predictions to unrelated, time-translated control noise.
This is a unit/attenuation test of the response after light-curve extraction.
It is not a measurement of planet occurrence or target detection efficiency.
"""
import numpy as np,pandas as pd,time,sys
from frontier_score import signal,parts,accumulate,get_controls,summary,test,C
from frontier_predict import B,fc,late,HERE
def shifted(data,mid,offset):
    r,a=data
    t=a['t']
    x=(t-r['btjd']+.5*r['period'])%r['period']-.5*r['period']
    keep=abs(x)>r['duration_hours']*.7/24.
    return {'t':t[keep]+mid-.5*(t.max()+t.min())+offset,
            'prf':a['prf'][keep],'exp':a['exp'][keep]}
def plant(visits,d,sample):
    out=[]
    t0,p,h,_,_=np.median(d,axis=0)
    work=list(parts(d[2::4],t0,p,visits))
    # U, the un-normalized matched projection, changes sign when a
    # perturbation is reversed. Calibrate the noise on the same time series.
    for factor in [0,1,-1]:
        data={s:{k:r[k]for k in ('t','exp','prf')} for s,r in visits.items()}
        for s,v,r in work:
            if abs(v.middle-r['t'].mean())>16.:continue
            t=r['t']
            use=np.where(abs(t-v.middle)<v.half)[0]
            if not len(use):continue
            if sample is None:y=np.interp(t[use]-v.middle,v.grid,v.model,left=0.,right=0.)
            else:y=signal(d[sample:sample+1],v.j,t[use],v.dt)[0]
            data[s]['prf']=data[s]['prf'].copy()
            data[s]['prf'][use]-=factor*y*1.e-6
        z=accumulate([(s,v,data[s])for s,v,r in work],np.zeros(1),'prf')
        if z.w[0]>1.e-9:
            out.append((z.u[0]/z.w[0],np.sqrt(z.w[0]),int(z.n[0])))
    if not len(out):return {}
    (u,w,n),(pos,_,np_),(neg,_,nn)=out
    assert n==np_==nn
    return dict(a0=u,expected=w,events=n,gain_pos=pos-u,gain_neg=u-neg,
                positive_z=pos*w,negative_z=-neg*w,null_z=u*w)
def run():
    subjects=pd.read_csv(C/'forecast.csv.gz')
    ctrl=[(a,x)for a,g in get_controls()for x in g.values()]
    assert len(ctrl)==7
    loc=late()
    rng=np.random.default_rng(3100312)
    rows=[]
    for k,v in enumerate(subjects.itertuples(index=False)):
        d=pd.read_csv(B/f'refine_{v.index_}'/'p.csv.gz').to_numpy()
        assert np.sign(d[:,4]).min()==np.sign(d[:,4]).max()==v.sign
        geo=loc[loc.order==v.order]
        base={j.sec:shifted(ctrl[(k+i)%7],j.mid,rng.uniform(-1.,1.))
              for i,j in enumerate(geo.itertuples(index=False))}
        for case in ('expected','individual'):
            sample=None if case=='expected'else rng.integers(len(d))
            obs=plant(base,d,sample)
            rows.append(dict(order=v.order,tic=v.tic,sign=v.sign,index_=v.index_,
                             sample=-1 if sample is None else sample,kind=case,**obs))
        if k%50==0:print(k,flush=True)
    z=pd.DataFrame(rows)
    fc.save(C/'injection.csv.gz',z)
    for case,u in z.groupby('kind'):
        ok=u[u.events>=2];tr=ok[ok.expected>=6]
        print(case,len(u),len(ok),len(tr),
            round(ok.gain_pos.median(),4),round(ok.gain_neg.median(),4),
            round((ok.gain_pos-ok.gain_neg).abs().quantile(.95),4),
            sum(tr.positive_z>=5),sum(tr.negative_z>=5))
if __name__=='__main__':run()
