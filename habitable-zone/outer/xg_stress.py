"""Instrument, orbital and support challenges to public-host discovery peaks."""
from ih_scan import *
from xg_fetch import Y,HOSTS
from xg_model import ranges
def nuisance_one(v,t,h):
    c=t['btjd'];i,j=np.searchsorted(v['t'],[c-2.15*h,c+2.15*h]);u=(v['t'][i:j]-c)/h
    if len(u)<21 or min(sum(u<-.6),sum(u>.6))<4 or sum(abs(u)<.5)<5:return
    y=np.column_stack([v[k][i:j]for k in ('pdc','sap')])
    aux=np.column_stack([v[k][i:j]for k in ('sky','x','yc')]);aux-=np.median(aux,axis=0)
    # The projection is sign-independent. Bound high-leverage points in each nuisance channel.
    span=np.maximum(ev.mad(aux,axis=0),np.array([v['floor'][k]for k in ('sky','x','y')]))
    aux=np.clip(aux/span,-5,5)
    X=np.column_stack([np.ones_like(u),u,u*u,aux])
    H=ev.integrated(u,ls.TICK/h)
    Q=H-X@np.linalg.lstsq(X,H,rcond=1.e-7)[0];hh=Q@Q
    if hh<.15*(H@H):return
    w=-Q/hh;dep=w@y
    yy=y+H[:,None]*dep
    resid=yy-X@np.linalg.lstsq(X,yy,rcond=1.e-7)[0]
    white=np.maximum(v['noise'],np.std(resid,axis=0,ddof=7))*np.linalg.norm(w)
    err=np.maximum.reduce([white]+[np.linalg.norm(np.add.reduceat(w[:,None]*resid,np.r_[0,np.arange(a,len(w),5)],axis=0),axis=0)for a in range(1,6)])
    return dict(cycle=t['cycle'],sector=v['sector'],pdc=float(dep[0]),sap=float(dep[1]),pdc_err=float(err[0]),sap_err=float(err[1]),norm_fraction=float(hh/(H@H)))
def challenge(vs,q,events):
    lookup={v['sector']:v for v in vs};s=q['sign']
    rows=[x for t in events if (x:=nuisance_one(lookup[t['sector']],t,q['hours']/24.))is not None]
    d,e,z=ls.joint(rows);chan=ls.joint(rows,'sap')[2]
    loo=min([s*ls.joint(rows[:i]+rows[i+1:])[2]for i in range(len(rows))],default=0.)
    sector=sum(s*ls.joint([r for r in rows if r['sector']==k])[2]>1. for k in sorted({r['sector']for r in rows}))
    zcomp=abs(q['local_ppm']-d*1.e6)/np.hypot(q['local_err_ppm'],e*1.e6)if rows and q['local_n']else np.nan
    # At least two in-sign isolated contributions, different visits, consistent amplitudes under detrending.
    ok=bool(s*z>=5. and s*chan>=2. and sector>=2 and loo>=2. and zcomp<3.)
    q.update(nuisance_n=len(rows),nuisance_z=s*z,nuisance_sap=s*chan,nuisance_drop=loo,nuisance_support=sector,nuisance_ppm=d*1.e6,nuisance_comparison=float(zcomp),nuisance_pass=ok)
    return rows
def prior_rows(tic):
    t=next(r for r in read(Y/'hosts.csv')if int(r['tic'])==tic)
    comp=[v for v in read(Y/'orbits.csv')if int(v['tic'])==tic]
    priors=[(v['name'],num(v['p']),num(v['sigma'],0.))for v in comp]
    priors.extend((v['tceid'],num(v['period']),num(v['period_err'],0.))for v in read(Y/'public_tces.csv')if int(v['tic'])==tic)
    rotations={233193964:60.,118608254:57.5,200385493:143.,352617553:160.,147670988:32.9}
    lo,hi=num(t['pin']),min(120.,num(t['pout']))
    ok=ranges(t,comp,lo,hi);shift=ranges(t,comp,lo,hi,10.,1.)
    ratio=num(next(x for x in read(Y/'limits.csv')if int(x['tic'])==tic)['ratio'])
    strict=[(max(a,ratio*lo),min(b,ratio*num(t['pout'])))for a,b in shift]
    return priors,rotations.get(tic,np.nan),ok,strict
def annotate(q,events,prior,span):
    facts,rot,ok,strict=prior;p=q['period'];h=q['hours']/24.
    cycles=[t['cycle']for t in events if q['sign']*t['pdc']/t['pdc_err']>1.]
    warnings=[];stop=[]
    for name,period,sigma in facts:
        for n in list(range(1,33))+[-u for u in range(2,33)]:
            f=n if n>0 else 1./abs(n)
            if abs(p-period*f)>max(1.5*p*h/span,3.*sigma*f,.0001*p):continue
            text=name+'*%.8g'%f
            # An RV orbit longer by n can generate only one primary transit per n candidate cycles.
            if n>0 or len({u%abs(n)for u in cycles})<=1:stop.append(text)
            else:warnings.append(text)
    q.update(prior='|'.join(stop),other_harmonics='|'.join(warnings),rotation_hint=bool(any(abs(p*f/rot-1.)<.05 for f in [.5,1,2,3,4])),
          clearance=bool(any(a<p<b for a,b in ok)),stress_clearance=bool(any(a<p<b for a,b in strict)))
