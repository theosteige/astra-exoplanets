"""Exploratory fixed-ephemeris interventions for the precision discovery pass.

Run after the signed scan. No acquisition is allowed here. Every measurement
is from one of its two discovery products. These are *conditional* scores.
"""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree
from astropy.timeseries import LombScargle
from precision_replay import SEAL,scan,src
from precision_stress import fit,aggregate,epochs,CAD,phase,mad,shape


def no_network(event,args):
    if event in ('socket.connect','socket.getaddrinfo'):
        raise RuntimeError('Missing local discovery cache')


def scale(t,y):
    return max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))


def data(e):
    c=src.roster()[e].train[0]
    z=np.load(src.source(e,c)[0])
    t,f,q=z['t'],z['f'],z['q']
    ordinary=(q&(1130799|2048))==0
    y=(f/np.median(f[ordinary])-1.)*1.e6
    bad=np.r_[t[q&1572864!=0],.5*(t[:-1]+t[1:])[np.diff(t)>1.55*CAD]]
    away=cKDTree(bad[:,None]).query(t[:,None])[0]>1.1*CAD if len(bad) else np.ones(len(t),bool)
    for label,k in [('base',ordinary),('no_collateral',ordinary&(q&8192==0)),
                    ('no_high_bit',ordinary&(q&4194304==0)),('zero',q==0),
                    ('zero_buffer',(q==0)&away)]:
        yield label,t[k],y[k],scale(t[ordinary],y[ordinary])
    _,u,s,_=next(src.sff(e))
    yield 'SFF',u,s,scale(u,s)


def summary(key,v,t,y,sigma):
    rows=[]
    for n in epochs(t,v['first'],v.p):
        z=fit(t,y,sigma,v['first']+n*v.p,v.d,v.sign,1,3.)
        if z:
            rows.append(dict(**key,cycle=n,**z))
    return dict(**key,**aggregate(rows)),rows


def interventions(leads):
    results=[];individual=[]
    for _,v in leads.iterrows():
        for label,t,y,sigma in data(int(v.epic)):
            key=dict(epic=int(v.epic),sign=v.sign,p=v.p,first=v['first'],d=v.d,model=label)
            a,b=summary(key,v,t,y,sigma)
            results.append(a);individual+=b
    scan.save('interventions',results)
    scan.save('intervention_events',individual)


def controls():
    refs=src.read_rows(scan.D/'history.csv')
    rows=[]
    for e,r in src.roster().items():
        if not r.control: continue
        streams={'FCOR':list(src.curves(e)), 'SFF':list(src.sff(e))}
        streams['blend']=scan.combine(streams['FCOR'],streams['SFF'])
        truth=[t for t in refs if int(t['epic'])==e and t['disposition']=='CONFIRMED'
               and t['default_flag']=='1' and t['pl_orbper']]
        for seed,stream in streams.items():
            hits=scan.run_one(scan.Seed(e,stream),r)['hits']
            _,t,y,_=stream[0]
            sigma=scale(t,y)
            for planet in truth:
                p=float(planet['pl_orbper'])
                tc=float(planet['pl_tranmid'] or 'nan')
                if tc>2.e6: tc-=2454833
                d=float(planet['pl_trandur'] or 'nan')/24
                one=dict(epic=e,source=seed,name=planet['pl_name'],p=p,tc=tc,d=d)
                if np.isfinite(tc) and d>0:
                    catalog=pd.Series(dict(first=tc,p=p,d=d,sign=1))
                    one.update(summary({},catalog,t,y,sigma)[0])
                for sign,label in [(1,'dimming'),(-1,'brightening')]:
                    matches=[h for h in hits if h['sign']==sign and abs(h['period']/p-1.)<.003]
                    delta=[scan.closest(h,planet)[1]/h['duration'] for h in matches if np.isfinite(tc)]
                    one[label+'_period_hits']=len(matches)
                    one[label+'_offset_in_durations']=min(delta,default=np.nan)
                rows.append(one)
    scan.save('control_clocks',rows)


def harmonics(t,h,period):
    theta=2*np.pi*np.outer(t, np.arange(1,h+1))/period
    return np.column_stack([np.ones(len(t)),np.sin(theta),np.cos(theta)])


def refine(t,y,ok,p):
    # Initial peak chosen in the exploratory, full-visit FCOR periodogram.
    # Remove test windows before refining frequency within one Fourier bin.
    ok=ok & (np.abs(y-np.median(y[ok]))<5*mad(y[ok]))
    ls=LombScargle(t[ok],y[ok])
    w0=1/p
    dw=1/np.ptp(t)
    res=minimize_scalar(lambda w:-ls.power(w,method='cython'),
                        bounds=(w0-dw,w0+dw),method='bounded',options={'xatol':1.e-10})
    return 1/res.x,-res.fun


def remove_rotation(t,y,ok,p,nh,span):
    # Fit all neighboring rotations in a sliding window. Leave the central
    # cycle out each time so the in-cycle morphology is never trained on that
    # cycle, for candidate and comparison cycles alike. Permit linear evolution.
    idx=np.rint((t-t[0])/p).astype(int)
    out=np.full(len(t),np.nan)
    tt=t-t[0]
    M=harmonics(tt,nh,p)
    for i in np.unique(idx):
        use=ok&(abs(idx-i)<=span)&(i!=idx)
        if use.sum()<4*M.shape[1]:continue
        X=np.column_stack((M,((tt/(span*p)-i/span)[:,None])*M))
        for k in range(4):
            if use.sum()<4*M.shape[1]:break
            w=np.linalg.lstsq(X[use],y[use],rcond=1.e-9)[0]
            residual=y-X@w
            s=mad(residual[use])
            use&=abs(residual)<4.5*s
        out[idx==i]=residual[idx==i]
    return out


def rotation(leads):
    e=248722431
    v=leads[(leads.epic==e)&(leads.sign==1)].iloc[0]
    peaks=pd.read_csv(scan.DEST/'rotation.csv')
    approx=peaks[(peaks.epic==e)&(peaks.sign==1)&(peaks.source=='FCOR')].iloc[0].rotation
    rows=[];events=[];controls=[]
    for label,t,y,s in data(e):
        if label not in ('zero','SFF'):continue
        safe=abs(phase(t,v.p,v['first']))>.8*v.d+.5*CAD
        if label=='zero':
            p,power=refine(t,y,safe,approx)
        for nh,span in [(0,0),(1,8),(3,8),(5,8),(3,16),(5,16)]:
            u=y if nh==0 else remove_rotation(t,y,safe,p,nh,span)
            keep=np.isfinite(u)
            a,b=t[keep],u[keep]
            sig=scale(a,b)
            key=dict(epic=e,source=label,p=v.p,rotation=p,power=power,cycles=v.p/p,
                     harmonics=nh,span=span,sigma_floor=sig)
            result,ev=summary(key,v,a,b,sig)
            comps=[]
            for n in epochs(a,v['first'],p):
                center=v['first']+n*p
                if abs(phase(center,v.p,v['first']))<=1.2*v.d:continue
                z=fit(a,b,sig,center,v.d,1,1,3.)
                if z is not None:
                    comps.append(z['z'])
                    controls.append(dict(**key,cycle=n,**z))
            lo,med,hi=np.percentile(comps,[5,50,95])
            result.update(n_rot=len(comps),lo_rot=lo,median_rot=med,hi_rot=hi,max_rot=max(comps),
                          deeper_than_weaker=sum(np.array(comps)>=result['weakest']))
            rows.append(result);events+=ev
    scan.save('rotation_model',rows)
    scan.save('rotation_events',events)
    scan.save('rotation_phase_controls',controls)


def offsets(leads):
    # Same selected period, all phases spaced by roughly a cadence. This
    # diagnostic cannot pay the trials cost of selecting a star or a period.
    rows=[]
    for _,v in leads[(leads.sign==1)&(leads.epic.isin([212513299,211958142,248722431]))].iterrows():
        for label,t,y,s in data(int(v.epic)):
            if label not in ('zero','SFF'):continue
            nstep=int(np.ceil(v.p/CAD))
            for k in range(nstep):
                offset=k*v.p/nstep
                if k and min(offset,v.p-offset)<4*v.d:continue
                dep=[];err=[]
                first=v['first']+offset
                for n in epochs(t,first,v.p):
                    z=fit(t,y,s,first+n*v.p,v.d,1,1,3.)
                    if z:
                        dep.append(z['depth']);err.append(z['error'])
                if not dep:continue
                dep=np.array(dep);err=np.array(err); w=1./err**2
                z=(dep@w)/np.sqrt(np.sum(w))
                rows.append(dict(epic=int(v.epic),source=label,p=v.p,index=k,offset=offset,
                                 n=len(dep),z=z,positive=int(np.sum(dep>0)),
                                 weakest=min(dep/err),strongest=max(dep/err)))
    scan.save('phase_controls',rows)


def main():
    sys.addaudithook(no_network)
    src.authorize(SEAL)
    leads=pd.read_csv(scan.DEST/'leaders.csv')
    for func,args in [(interventions,[leads]),(controls,[]),(rotation,[leads]),(offsets,[leads])]:
        print(func.__name__,flush=True)
        func(*args)


if __name__=='__main__':
    main()
