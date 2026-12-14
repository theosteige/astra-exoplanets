"""Common decision function for all three Campaign 16 predictions and synthetic tests."""
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.spatial import cKDTree
from fold_family import FAMILY,PRODUCTS,load,store,studies,read,protected,shape,phase,scale,CAD
from joint import win,diagnostics
from heldout import predtest
from search import prep
import pdc

MODES=('line','step','quadratic','buffer')
NTRIALS=3


def event_table(e,t,y,reset,post,mode):
    if mode=='buffer'and len(reset):
        ok=cKDTree(reset[:,None]).query(t[:,None])[0]>1.15*CAD
        t=t[ok];y=y[ok]
    sig=scale(t,y)
    zero,period,d,g,h=np.median(post,axis=0)
    rows=[];ell=np.zeros(len(post));rev=np.zeros(len(post))
    for j in FAMILY[e]:
        centers=post[:,0]+j*post[:,1]
        u=float(np.median(centers))
        row=dict(cycle=j,center_bkjd=u,sensitive=False,covered=False)
        if np.sum(abs(t-u)<max(.16,3.65*d))<13 or np.sum(abs(t-u)<.76*d)<2:
            rows.append(row);continue
        l=win(t,y,sig,u,d,2 if mode=='quadratic'else 1,3.65)
        if l is None:rows.append(row);continue
        l.j=j;l.camp=16
        if mode=='step':
            points=reset-u
            for a in points[abs(points)<1.30*d]:
                b=(l.x>a).astype(float)
                v=l.K@b
                if b@v>1.e-12:l.K-=np.outer(v,v)/(b@v)
            l.ky=l.K@l.y
        local=diagnostics(l,u-j*period,period,d,g)
        if not local:rows.append(row);continue
        signal=shape(l.x[None,:]+u-centers[:,None],post[:,2,None],post[:,3,None])*post[:,4,None]
        info=np.maximum(0.,np.einsum('ij,ij->i',signal,signal@l.K))
        num=-signal@l.ky
        expected=float(np.sqrt(info.mean()))
        row.update(local)
        row.update(expected=expected,covered=bool(row['support']>=.4 and row['n']>=2))
        row['sensitive']=bool(row['covered']and expected>=1.35)
        forward=np.logaddexp(np.log(.1),np.log(.9)+num-.5*info)
        reverse=np.logaddexp(np.log(.1),np.log(.9)-num-.5*info)
        row.update(ln_dip=float(logsumexp(forward)-np.log(len(post))),
                   ln_rise=float(logsumexp(reverse)-np.log(len(post))))
        if row['covered']:
            ell+=forward;rev+=reverse
        rows.append(row)
    return dict(events=rows,noise=float(sig),n=len(t),ln_dip=float(logsumexp(ell)-np.log(len(post))),
                ln_rise=float(logsumexp(rev)-np.log(len(post))))


def scores(e,t,y,reset,post):
    assert e in FAMILY and len(t)>500 and np.all(np.diff(t)>0)and np.isfinite(y).all()
    assert 3245.<t[0]<t[-1]<3355.
    x,f,sig,_=prep(t,y)
    q={k:predtest(x,f,sig,post[::8],sign)for k,sign in [('dip',1),('rise',-1)]}
    for side in ('dip','rise'):
        q[side]['family_rank']=min(1.,NTRIALS*q[side]['phase_rank'])
    for mode in MODES:q[mode]=event_table(e,t,y,reset,post,mode)
    return q


def evaluate(q,expected_depth):
    v=q['dip'];r=q['rise']
    positive=bool(v['measured_depth']is not None and v['corrected']>max(0.,r['corrected']))
    ratio=float(v['measured_depth']/expected_depth)if v['measured_depth']is not None else None
    covered=[a for a in q['line']['events']if a['covered']]
    sensitive=[a for a in covered if a['sensitive']]
    outcome=dict(covered=len(covered),sensitive=len(sensitive),positive=positive,
                 primary=False,secondary=False,depth_ratio=ratio)
    if not positive or len(covered)<2:return outcome
    weights=np.array([a['err']**-2 for a in covered])
    depth=np.array([a['depth']for a in covered])
    chi=float(np.dot(weights,(depth-np.average(depth,weights=weights))**2)/(len(covered)-1))
    z=np.array([a['z']for a in covered])
    outcome['chi']=chi
    outcome['secondary']=bool(v['corrected']>=2.5 and v['phase_rank']<=.025 and
                 .20<ratio<2. and sum(z>.35)>=2 and z.min()>-1.5)
    outcome['primary']=bool(v['corrected']>=4.30 and v['family_rank']<=.0025 and .35<ratio<1.80 and
                 sum(a['z']>=1.5 for a in sensitive)>=2 and z.min()>-1.5 and chi<=5.0 and
                 q['line']['ln_dip']>=2. and q['line']['ln_dip']>q['line']['ln_rise']and
                 q['step']['ln_dip']>0. and q['quadratic']['ln_dip']>0.)
    return outcome


def classify(e,groups,x):
    assert e in FAMILY and len(FAMILY)==NTRIALS and set(groups)==set(PRODUCTS)
    q={k:scores(e,*groups[k],x)for k in PRODUCTS}
    quality={k:evaluate(v,float(np.median(x[:,4])))for k,v in q.items()}
    f,k,p=[quality[src]for src in PRODUCTS]
    if f['sensitive']<2 or min(k['covered'],p['covered'])<2:result='coverage'
    elif f['primary']and k['positive']and p['positive']and(k['secondary']or p['secondary']):result='recovery'
    else:result='miss'
    return dict(epic=e,trial_count=NTRIALS,outcome=result,scores=q,assessments=quality)


def synthetic():
    specs,inv,screen,mask=studies()
    groups=specs.reset_index()
    rows=[]
    for e,cycles in FAMILY.items():
        t,f,pos,k,w=read(e,5,inv[e,5],mask)
        q,m=pdc.load(e,5)
        ts=q['TIME'].astype(float);use=np.isfinite(ts)
        assert np.all(ts[use]==t)
        flags=q['SAP_QUALITY'][use].astype(int)
        reset=np.r_[t[(flags&(32768|524288|1048576))!=0],.5*(t[1:]+t[:-1])[np.diff(t)>.03065]]
        r=groups[groups.epic==e].to_dict('records')
        allowed=k&protected(t,r)
        draws=load(e)
        epoch,p,d,g,h=np.median(draws,axis=0)
        radius=1.20 if len(cycles)>2 else 6.0
        for offset in np.linspace(-radius,radius,9):
            delta=epoch+np.mean(cycles)*p-.5*(t.min()+t.max())+offset
            u=t+delta
            profile=shape(phase(u,p,epoch),d,g)*h
            for sign in (0,1,-1):
                values={}
                for src in PRODUCTS:
                    good=allowed&np.isfinite(f[src])
                    values[src]=u[good],f[src][good]-sign*profile[good],reset+delta
                v=classify(e,values,draws)
                for src,sc in v['scores'].items():
                    b=sc['dip']
                    rows.append(dict(epic=e,offset=offset,sign=sign,outcome=v['outcome'],source=src,
                        z=b['corrected'],opposite=sc['rise']['corrected'],rank=b['phase_rank'],
                        family_rank=b['family_rank'],expected_z=b['predicted_z'],**v['assessments'][src]))
        print(e,'tested',flush=True)
    q=pd.DataFrame(rows)
    f=q[q.source=='FCOR']
    same=f.pivot(index=['epic','offset'],columns='sign',values='z')
    assert (same[1]>same[-1]).all()
    store('injection_tests',q)
    print(pd.crosstab([f.epic,f.sign],f.outcome).to_string())


if __name__=='__main__':synthetic()
