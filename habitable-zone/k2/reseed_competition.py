"""Post-selection discovery check of aliases sharing two measured event windows."""
import sys,json
import numpy as np
import pandas as pd
from scipy.special import log_ndtr
from reseed_kernel import CAD,shape,sparse,nested,scale
from reseed_search import FOLD,sha,authorize,data,persist


def candidate_times(start,stop,delta,t0):
    # Keep all periods 2 d or longer fitting the two highest-scoring windows.
    nmax=int(np.floor(delta/2.))
    cycles=np.arange(1,nmax+1)
    p=delta/cycles
    lo=np.ceil((start-t0)/p).astype(int)
    hi=np.floor((stop-t0)/p).astype(int)
    count=np.maximum(0,1+hi-lo)
    idx=np.repeat(cycles,count)
    k=np.arange(len(idx))-np.repeat(np.cumsum(count)-count-lo,count)
    return idx,k,t0+delta*k/idx,nmax


def diagnostic(obs,delta,t0,width,sg):
    records=[];total=int(np.floor(delta/2.))
    # Accumulate precision and signed precision-weighted amplitude by cycle count.
    for c,b in obs.items():
        n,k,t,nmax=candidate_times(b.lo,b.hi,delta,t0)
        assert nmax==total
        for left,right,model in b.pieces:
            loc=np.flatnonzero((t>=left)&(t<right))
            if not len(loc):continue
            h=sparse(model.t,np.array([[0.,width,.13,1.]]),t[loc])
            sq=h.multiply(h)
            raw=np.asarray(sq.sum(axis=1)).ravel()
            info=raw-np.sum((h@model.Q)**2,axis=1)
            support=CAD*np.asarray(h.sum(axis=1)).ravel()/(.87*width)
            top=sq.max(axis=1).toarray().ravel()/np.maximum(1.e-20,raw)
            valid=(support>=.57)&(info>=.2*raw)&(raw>0.)&(top<=.82)
            loc=loc[valid]
            w=info[valid]/model.sigma**2
            f=(-sg*(h@model.y))[valid]/model.sigma**2
            records.append(np.column_stack([n[loc],k[loc],t[loc],f,w]))
    if not records:return
    n,k,t,f,w=np.concatenate(records,axis=0).T
    n=n.astype(int)
    anchor=(k==0)|(k==n)
    def sums(x):return np.bincount(n,weights=x,minlength=total+1)[1:]
    all_n=sums(np.ones(len(n)))
    u=sums(f);v=sums(w);us=sums(f*anchor);vs=sums(w*anchor)
    def contrast(a,b):
        # Log marginal score, conditional on the chosen sign and half-normal
        # depth scale of 4500 ppm. Shared data and correlated noise preclude odds claims.
        q=b+4500.**(-2.)
        z=a/np.sqrt(q)
        return .5*z*z+log_ndtr(z)+np.log(2.)-.5*np.log(q*4500.**2)
    z=u/np.sqrt(np.maximum(1.e-20,v));ns=sums(anchor)
    extra=(u-us)/np.sqrt(np.maximum(1.e-20,v-vs))
    ids=np.arange(1,total+1)
    frame=pd.DataFrame(dict(n=ids,period=delta/ids,covered=all_n,anchors=ns,z=z,additional_z=extra,
           depth_ppm=u/np.maximum(1.e-20,v),delta_ln=contrast(u,v)-contrast(us,vs)))
    frame.loc[frame.anchors!=2,'delta_ln']=np.nan
    return frame


def anchors(points,v):
    rows=points[(points.epic==v.epic)&(points.sign==v.sign)&(points['group']==v.events)&
                (points['rank']==v.rank)&(points['mode']=='PDC')]
    a,b=[rows[rows.camp==c].sort_values('z',ascending=False).iloc[0]for c in (5,18)]
    return a.tc,b.tc-a.tc,int(round((b.tc-a.tc)/v.period))


def run(seal):
    rows=authorize(seal)
    p=FOLD/'scan.json';d=json.loads(p.read_bytes())
    assert d['lock']==seal
    for k,h in d['files'].items():assert sha((FOLD/k).read_bytes())==h
    try:leaders=pd.read_csv(FOLD/'leaders.csv')
    except pd.errors.EmptyDataError:return
    points=pd.read_csv(FOLD/'events.csv.gz')
    out=[];details=[]
    for e,hits in leaders.groupby('epic'):
        r=rows[e]
        train=data(e)
        sets={key:{c:nested(y,key)for c,y in train.items()}for key in ('PDC','SAP','bare')}
        for v in hits.itertuples():
            a,delta,n=anchors(points,v)
            q=dict(epic=e,sign=v.sign,group=v.events,reference=v.period,epoch=a,delta=delta,
                      cycles=n,metric=v.metric,z=v.PDC_z,rp=v.rp,flux=v.flux,earlier=v.earlier)
            for mode,obs in sets.items():
                f=diagnostic(obs,delta,a,v.duration,v.sign)
                if f is None:continue
                f['dr']=24.*v.duration/(r.dur_h*(f.period/r.prg)**(1./3.))
                f['in_range']=f.period.between(r.prv,r.pem)
                f['selected']=f.n==n
                top=f[f.dr.between(.2,1.65)&~f.selected].sort_values(['delta_ln','n'],ascending=[False,True])
                base=f[f.selected].iloc[0]
                for k in ['delta_ln','anchors','additional_z','covered']:q[mode+'_'+k]=base[k]
                if len(top):
                    alt=top.iloc[0]
                    q[mode+'_rival']=alt.period;q[mode+'_rival_gain']=alt.delta_ln
                    q[mode+'_gap']=base.delta_ln-alt.delta_ln
                for v2 in f.itertuples():
                    details.append(dict(epic=e,sign=v.sign,group=v.events,mode=mode,
                        **{k:getattr(v2,k)for k in f.columns}))
            out.append(q)
    persist('alternatives.csv.gz',details);persist('competition.csv',out)
    summary=pd.DataFrame(out)
    print(summary[['epic','sign','group','reference','z','PDC_delta_ln','SAP_delta_ln','PDC_rival','PDC_gap']].round(3).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
