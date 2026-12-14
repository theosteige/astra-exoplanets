"""Short-transit, exposure-integrated, sign-symmetric search for a late M dwarf."""
from collections import defaultdict
import math
import numpy as np
from scipy.ndimage import median_filter
from search import CAD,STEP,code,mad,phase
from singlefold_kernel import kernel,KEYS,RETAIN,same
from joint import shape,win
from precision_stress import epochs
from reset_guard import event
from serendip_search import stats,near
from triplet_data import signal,scale

WIDTHS=(.80,1.10,1.45,1.85,2.40,3.15,4.2,5.40)

def search(train,r):
    t,y=train
    # Deliberately retain isolated one-sample signals with coverage.
    # Independent transits and strong event deletion are needed below.
    z=np.ascontiguousarray(y-median_filter(y,65,mode='nearest'),dtype=float)
    sig=scale(t,z);t=np.ascontiguousarray(t,dtype=float)
    n=int(round(np.ptp(t)/STEP))+1;lo=r.prv*.88;hi=min(.497*np.ptp(t),r.pem*1.07)
    control=r.role=='positive_control'
    if control:lo,hi=1.24,min(20.,.497*np.ptp(t))
    hits=[];summary=[]
    for width in WIDTHS:
        d=width*CAD
        a=max(lo,r.prg*(24*d/(1.52*r.dur_h))**3)
        b=min(hi,r.prg*(24*d/(.26*r.dur_h))**3)
        if b<=a:continue
        buf=np.zeros((n,4),float)
        ok=code().filter_k2(t.ctypes.data,z.ctypes.data,len(t),sig,t[0],n,STEP,d,CAD,buf.ctypes.data)
        assert ok==1
        dep,w,sup,rms=buf.T
        active=(w>0.)&(sup>=.60)&(rms<=3.)
        if active.sum()<100:continue
        ref=max(.96,mad((dep*w)[active]))
        w=w/ref/np.maximum(1.,rms/1.34)
        u=np.ascontiguousarray(np.column_stack((np.where(active,np.clip(dep*w,-6.,6.),0.),np.where(active,w,0.))),dtype=float)
        fit=np.zeros((2*RETAIN,len(KEYS)),float);counts=np.zeros(3,float)
        assert kernel()(u.ctypes.data,len(u),t[0],STEP,d,a,b,RETAIN,fit.ctypes.data,counts.ctypes.data)==1
        summary.append(dict(duration=d,lo=a,hi=b,periods=int(counts[0]),phases=int(counts[1]),
                      supported=int(counts[2]),retained=int(sum(fit[:,0]>0)),width=ref))
        for row in fit[fit[:,0]>0]:
            v=dict(zip(KEYS,row))
            for name in ('sign','n','cycles','strong'):v[name]=int(v[name])
            p=v['period']
            v.update(first=v['epoch'],last=v['epoch']+p*v['cycles'],
                     ratio=24*d/r.dur_h/(p/r.prg)**(1./3.),
                     flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),
                     radius=r.r*109.076*np.sqrt(v['depth']*1.e-6))
            hits.append(v)
    out=[]
    for sg in (1,-1):
        top=[]
        for v in sorted(hits,key=lambda u:-u['rating']):
            if v['sign']!=sg or any(same(v,b)for b in top):continue
            v['rank']=len(top)+1;top.append(v)
            if len(top)>=RETAIN:break
        out.extend(top)
    return out,summary

def one(source,t,y,s,gaps,flags,tc,d,sg):
    if source=='offset':
        u=event(t,y,s,gaps,flags,tc,d,sg)
        if not u or u['info1']<=0 or u['coverage']<.50:return
        return dict(info=u['info1'],depth=u['d1'],z=u['z1'],coverage=u['coverage'],contact=u['contact'],
                    jumps=u['jumps'],fraction=u['ratio1'],flag=u['flag'],sample_share=u['largest'],n=u['n'])
    q=win(t,y,s,tc,d,2 if source=='SAP'else 1,5.0)
    if not q:return
    h=shape(q.x,d);cover=h.sum()*CAD/d
    if cover<.50:return
    w=h@q.K@h
    if w<=1.e-18:return
    dep=-sg*(h@q.ky)/w
    return dict(info=w,depth=dep,z=dep*math.sqrt(w),coverage=cover,
        sample_share=(h*h).max()/(h@h),n=int((h>.1).sum()),red=q.red,sigma=q.sig)

def score(fc,data,r,sg,e,d,p):
    u=fc[0]
    out={};details=[]
    for source in ('FCOR','SFF','PDC','SAP','offset'):
        t,y,s=data[source if source!='offset'else 'FCOR'][0][1:]
        rows=[]
        for j in epochs(t,e,p):
            tc=e+j*p
            q=one(source,t,y,s,*u[4:],tc,d,sg)
            if q:rows.append(dict(source=source,tc=tc,cycle=j,**q))
        a=stats(rows)
        if rows:
            w=sum(v['info']for v in rows)
            a['leverage']=max(v['sample_share']*v['info']/w for v in rows)
            a['multi']=sum(v['n']>=2 and v['z']>0 for v in rows)
        else:a.update(leverage=1.,multi=0)
        out.update({source+'_'+k:v for k,v in a.items()})
        details.extend(rows)
    main=['FCOR','SFF','PDC']
    f=lambda p:[out[v+'_'+p] for v in main]
    out['min_z']=min(f('z'));out['min_drop']=min(f('drop'))
    out['depth']=np.median(f('depth'))
    out['radius']=r.r*109.076*math.sqrt(max(0.,out['depth'])*1.e-6*(1.+getattr(r,'blend',0.)))
    out['max_odd']=max([abs(u)for u in f('odd')if np.isfinite(u)]+[0.])
    out['min_n']=min(f('n'));out['max_chi']=max(f('chi'))
    out['leverage']=max(f('leverage'))
    out['duration_ratio']=d*24./(r.dur_h*(p/r.prg)**(1./3.))
    out['score']=.48*out['min_z']+.26*out['min_drop']+.26*min(10.,out['offset_z'])
    out['score']-=.5*max(0.,out['max_odd']-1.9)+.65*max(0.,np.sqrt(out['max_chi'])-1.5)
    out['screen']=bool(out['min_z']>=4.4 and out['min_drop']>=2.5 and out['offset_z']>=3.40
        and out['offset_drop']>=1.50 and out['min_n']>=3 and out['max_chi']<7 and out['max_odd']<3.35
        and out['leverage']<.46 and .28<out['duration_ratio']<1.48
        and .15<out['radius']<=2.80 and .94*r.prv<p<1.04*r.pem)
    return out,details

def evaluate(a,r,inject=None):
    train,fc,data=signal(a,inject)
    h,grid=search(train,r)
    y=defaultdict(list)
    common=dict(epic=r.epic,campaign=a.c,tier=r.tier)
    y['grid']=[dict(**common,**v)for v in grid]
    y['dense']=[dict(**common,**v)for v in h]
    for v in h:
        if v['rank']>10 or v['z']<4.7 or v['drop']<1.75:continue
        sg,e,d,p=[v[k]for k in ('sign','first','duration','period')]
        q,detail=score(fc,data,r,sg,e,d,p)
        seed=dict(**common,track='compact',sign=sg,epoch=e,duration=d,period=p)
        y['tested'].append(dict(**seed,raw_rank=v['rating'],rank=v['rank'],**q))
        if inject is None:y['events'].extend(dict(**seed,**row)for row in detail)
    return y
