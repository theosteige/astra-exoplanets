"""Prospective test of two orbital hypotheses. Run self-tests only in C5."""
import math
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from coherent187 import E,CASE,ROOT,CAD,SEAL,authorize,emit,frame,primary_mask,clock,phase,supported,scale
from coherent187_model import read,PREDICT,event,event_stats,condition
from joint import shape
from search import prep
from heldout import predtest

SIGNS=('dip','rise')
PRODUCTS=('FCOR','SFF','PDC')
MAIN=(44,46)
ADDED=(43,45)
MODES=('standard','step','buffer','quadratic')


def inner():
    # Only the two training campaigns' prior ephemeris adjustments are used.
    a=pd.read_csv(ROOT/'known_models.csv')
    b=a[a.epic==E]
    assert set(b.campaign)=={5,18} and (b.name=='EPIC 211718187.01').all()
    n=np.rint((b.center-2308.7112)/5.51633)
    p,e=np.polyfit(n,b.center,1)
    return float(e),float(p),float(b.duration.median())


def nonprior(t):
    e,p,d=inner()
    return abs(phase(t,p,e))>.105


def phases(t,y,x):
    v=prep(t,y)
    if v is None or len(t)<400:raise ValueError('Insufficient light curve')
    t,y,sig,rot=v
    return dict(dip=predtest(t,y,sig,x,1),rise=predtest(t,y,sig,x,-1))


def pair_phases(t,y,x):
    # Deterministic 256-draw phase approximation. The local model uses all draws.
    v=x[::8].copy()
    long=phases(t,y,v)
    v[:,1]*=.5
    short=phases(t,y,v)
    return dict(long=long,short=short)


def inner_control(t,y,post):
    e,p,d=inner()
    # Known inner candidate, with fixed fiducial depth affecting expected z only.
    x=np.array([[e,p,d,.13,1100.]])
    a,q,d0,_,_=np.median(post,axis=0)
    k=abs(phase(t,q*.5,a))>.17
    return phases(t[k],y[k],x)


def slices(t,y,reset,mode,post):
    t=np.array(t,dtype=float);y=np.array(y,dtype=float)
    assert np.all(np.diff(t)>0)and np.isfinite(y).all()
    assert 3250<t[0]<t[-1]<3350
    if mode=='buffer'and len(reset):
        k=cKDTree(reset[:,None]).query(t[:,None])[0]>1.15*CAD
        t=t[k];y=y[k]
    sigma=scale(t,y)
    frames={}
    for j in PREDICT:
        q=event(t,y,sigma,j,mode,reset)
        if q:q.camp=16;frames[j]=q
    rows=event_stats(frames,post,PREDICT)
    use=[r['half_index']for r in rows if r['usable']]
    fixed=[j for j in use if j in MAIN]
    extra=[j for j in use if j in ADDED]
    records=[]
    for b in (.10,0.,.20) if mode=='standard'else (.10,):
        h_l=condition(frames,post,fixed,blackout=b)
        h_s=condition(frames,post,use,blackout=b)
        h_e=condition(frames,post,extra,blackout=b)
        h_rev=condition(frames,post,use,blackout=b,reverse=True)
        records.append(dict(blackout=b,ln_long=h_l,ln_short=h_s,ln_extra=h_e,
                             ln_short_over_long=h_s-h_l,ln_reverse_short=h_rev))
    return dict(sigma=float(sigma),n=len(t),common=fixed,extra=extra,events=rows,odds=records)


def assess(t,y,resets,post,sim=False):
    t,y,resets=map(np.asarray,(t,y,resets))
    control=inner_control(t,y,post) if not sim else None
    k=nonprior(t)
    t=t[k];y=y[k]
    result=dict(phase=pair_phases(t,y,post),inner_control=control)
    for mode in MODES:result[mode]=slices(t,y,resets,mode,post)
    return result


def classify(scores,post):
    # Test in two stages. Select neither period when the common signal fails.
    if set(scores)!=set(PRODUCTS):raise ValueError('Need all three products')
    expected=float(np.median(post[:,4]))
    f,k,p=[scores[label]for label in PRODUCTS]
    def trend(v,branch='long',level=0):
        a=v['phase'][branch]
        z=a['dip']['corrected'];zopp=a['rise']['corrected']
        if a['dip']['measured_depth']is None or z<=max(0.,zopp):return False
        ratio=a['dip']['measured_depth']/expected
        if level==0:return True
        if level==1:return bool(z>=2.5 and a['dip']['phase_rank']<=.025 and .2<ratio<2.)
        return bool(z>=4. and a['dip']['phase_rank']<=.003 and .35<ratio<1.8)
    def zmin(v,which):
        return min((r['z']for r in v['standard']['events']if r['half_index']in which and r['usable']),default=-1.e6)
    def verdict(label,recovery=False,period='undetermined'):
        return dict(verdict=label,recovery=recovery,period=period)
    if any(len(v['standard']['common'])!=2 for v in (f,k,p)):return verdict('coverage')
    common=[r for r in f['standard']['events']if r['half_index']in MAIN]
    diff=abs(common[1]['depth']-common[0]['depth'])/np.hypot(common[0]['err'],common[1]['err'])
    if not(trend(f,'long',2) and zmin(f,MAIN)>=1.5 and diff<=2.5 and
           f['standard']['odds'][0]['ln_long']>=2. and
           trend(k)and trend(p)and any(trend(a,'long',1)and zmin(a,MAIN)>.35 for a in (p,k))):
        return verdict('miss')
    if any(len(v['standard']['extra'])!=2 for v in (f,k,p)):
        return verdict('recovery with incomplete period coverage',True)
    def odds(v,mode='standard',i=0):
        return v[mode]['odds'][i]['ln_short_over_long']
    sense=1 if odds(f)>0 else -1
    # The decision requires both extra events, not a single extreme point.
    required=math.log(10.)
    robust=(sense*odds(f)>=required and sense*odds(f,i=2)>0.
            and sense*odds(f,'step')>0. and sense*odds(f,'quadratic')>0.
            and len(f['step']['extra'])==2 and len(f['quadratic']['extra'])==2
            and len(f['buffer']['extra'])>=1 and sense*odds(f,'buffer')>0.
            and max(sense*odds(k),sense*odds(p))>=math.log(2.)
            and min(sense*odds(k),sense*odds(p))>-math.log(3.))
    extra=[r for r in f['standard']['events']if r['half_index']in ADDED]
    if robust and sense>0 and trend(f,'short',2)and zmin(f,ADDED)>=1.0 and all(r['ln_robust']>0. for r in extra):
        return verdict('recovery at half period',True,'short')
    if robust and sense<0 and max(r['ln_robust']for r in extra)<0.:
        return verdict('recovery at full period',True,'long')
    return verdict('recovery with unresolved period',True)


def injection():
    # Copy only previously opened C5, erasing all primary windows before shifting.
    x=read();e,p,d,g,h=np.median(x,axis=0)
    frame5=frame(5)
    a=frame5.time.to_numpy()
    center=.5*(a.min()+a.max())
    bad=primary_mask(a,5,1.6)
    discontinuity=(frame5.q.to_numpy()&(32768|524288|1048576))!=0
    records=[]
    for offset in (-1.77,.30,2.18):
        ts=a+(e+22.25*p-center+offset)
        for sign,period in [(0,'flat'),(1,'long'),(-1,'long'),(1,'short'),(-1,'short')]:
            data={}
            for label in PRODUCTS:
                k=supported(frame5,label,'common')&~bad
                t=ts[k]
                f=shape(phase(t,p*(.50 if period=='short'else 1.),e),d,g)
                y=frame5[label].to_numpy()[k]-sign*h*f
                data[label]=assess(t,y,ts[discontinuity],x,sim=True)
            v=classify(data,x)
            for label,result in data.items():
                cell=dict(offset=offset,sign=sign,truth=period,source=label,outcome=v['verdict'])
                for branch in ('long','short'):
                    for side in SIGNS:cell[branch+'_'+side]=result['phase'][branch][side]['corrected']
                for mode in MODES:
                    b=result[mode]
                    cell[mode+'_ratio']=b['odds'][0]['ln_short_over_long']
                    cell[mode+'_extra']=len(b['extra'])
                    cell[mode+'_shared']=len(b['common'])
                records.append(cell)
    tab=pd.DataFrame(records)
    for offset in tab.offset.unique():
        subset=tab[(tab.offset==offset)&(tab.source=='FCOR')]
        for branch in ('long','short'):
            b=subset[subset.truth==branch].sort_values('sign')
            assert len(b)==2 and b.iloc[1][branch+'_dip']>b.iloc[0][branch+'_dip']
    emit('synthetic',records)
    print(tab.query("source=='FCOR'")[['offset','sign','truth','outcome','long_dip','short_dip','standard_ratio']].round(3).to_string(index=False))


if __name__=='__main__':
    authorize(SEAL)
    injection()
