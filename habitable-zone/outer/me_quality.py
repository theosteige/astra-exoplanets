"""Discovery-only fixed timing quality, meteorology, geometry and trigger checks.

Chi-squares are uncalibrated comparison statistics, with common input photons.
All retained periods and their two signed searches are treated identically.
"""
from me_stress import *
def stack(tm,raw=None):
    if raw is None:raw=get_raw(tm)
    rows=[]
    for a,tel in raw:
        y=process(a,tel,'catalog',True)
        if y is None:continue
        a=a[np.argsort(a[:,0])]
        ii=np.searchsorted(a[:,0],y[:,0])
        if np.any(a[ii,0]!=y[:,0]):raise ValueError(tm)
        x=a[ii]
        # Transparent, well sampled stellar images. The DR11 cautions are
        # DMag < -0.5 and FWHM < 1.5. We also limit seeing and airmass.
        clear=(x[:,4]>=-.5)&(x[:,5]>=1.50)&(x[:,5]<=5.)&(x[:,6]<=.2)&(x[:,7]<=2.1)
        change=(np.cos(np.radians(x[:,10]))<0).astype(int)
        key=10000*tel+10*x[:,13].astype(int)+change
        xy=x[:,8:10].copy()
        for k in np.unique(key):
            g=key==k;xy[g]-=np.median(xy[g],axis=0)
        col=np.column_stack([y[:,:5],clear,x[:,3],key,x[:,4:8],xy,x[:,17]])
        rows.append(col)
    z=np.concatenate(rows);return masked(tm,z[np.argsort(z[:,0],kind='stable')])
def night(arr):
    # Weighted profile model. A constant has no penalty. Each additional
    # variable is scaled by the one-sigma prior effect, expressed in ppm.
    t,y,err,tel,trig,weather,exp,key,dm,seeing,ell,air,xp,yp,cm=arr.T
    e=np.hypot(err,620.)
    w=1./e**2
    X=np.column_stack([np.full_like(t,1.e4),2200.*(t-t[0])*24.,4500.*dm,1100.*seeing,9000.*ell,1700.*air,15.*xp,15.*yp,80000.*cm]+[3500.*(key==k)for k in np.unique(key)[1:]])
    X[:,1:]-=np.average(X[:,1:],axis=0,weights=w)
    pen=np.eye(X.shape[1]);pen[0,0]=0.
    A=X.T@(w[:,None]*X)+pen
    C=np.linalg.inv(A)
    wy=w*y
    q=wy-w*(X@(C@(X.T@wy)))
    return SimpleNamespace(t=t,y=y,e=e,w=w,expo=exp/86400.,X=X,C=C,q=q,key=key,dm=dm,trigger=trig,air=air,seeing=seeing,cm=cm,tel=tel)
def component(z,trig=False):
    valid=(z[:,5]>0)
    if not trig:valid&=z[:,4]==0
    x=z[valid]
    key,j0,n=np.unique(np.floor(x[:,0]-.25).astype(int),return_index=True,return_counts=True)
    return {int(k):x[j:j+l]for k,j,l in zip(key,j0,n)if l>=5}
def shape(n,t0,h):
    # Trapezoid with FWHM h hours, finite-exposure averaging by Simpson's rule.
    limit=h/24.
    def f(offset):
        return np.clip(.5+(.5*limit-abs(n.t-t0+offset))/(.18*limit),0.,1.)
    return (f(-n.expo*.5)+4.*f(0.)+f(n.expo*.5))/6.
def event(n,t0,h,sign):
    g=shape(n,t0,h)
    if np.sum(g>.5)<1 or np.sum(g<.1)<2:return None
    u=n.X.T@(n.w*g)
    w=(n.w*g)@g-u@(n.C@u);num=sign*(n.q@g)
    if w<.10*(n.w*g)@g:return None
    z=num/math.sqrt(w);depth=num/w
    m=g>.5;nb=len(np.unique(np.floor(n.t[m]*480.)))
    left=(n.t<t0)&(g<.1);right=(n.t>t0)&(g<.1)
    both=min(np.sum(left),np.sum(right),nb)>=2
    return dict(t=float(t0),w=w,dep=depth,z=z,both=int(both),bins=nb,k=int(sum(m)),trig=int(sum(m&(n.trigger>0))),n=int(len(n.t)),left=int(sum(left)),right=int(sum(right)),ntel=int(len(np.unique(n.tel[m]))),tel=int(n.tel[m][0]),flips=len(np.unique(n.key)),dm=np.median(n.dm[m]),air=np.median(n.air[m]),seeing=np.median(n.seeing[m]),cm=np.median(n.cm[m]))
def batch(ns,r):
    t,p,h,s=[float(r[k])for k in ['epoch','period','hour','sign']]
    kk=np.arange(int(np.floor((min(ns)-1-t)/p)),int(np.ceil((max(ns)+2-t)/p))+1)
    rows=[]
    for i in kk:
        t0=t+i*p;k=int(math.floor(t0-.25))
        if k not in ns:continue
        if isinstance(ns[k],np.ndarray):
            x=ns[k];d=h/24.
            if x[0,0]>t0+d or x[-1,0]<t0-d:continue
            ns[k]=night(x)
        v=event(ns[k],t0,h,s)
        if v is not None:rows.append(dict(cycle=i,**v))
    return rows
def summary(rows):
    if not rows:return dict(z=0.,d=0.,e=0.,n=0,n2=0,n3=0,n4=0,nb=0,bz=0.,nb2=0,rb=0,loo=0.,chi=0.,dom=0.,trig=0)
    w,d,z,b,k,tr=np.array([[x[key]for key in ['w','dep','z','both','bins','trig']]for x in rows]).T
    W=w.sum();D=w@d/W;E=W**-.5;Z=D/E
    loo=(W*D-w*d)/np.sqrt(np.maximum(W-w,1.e-14))
    gb=b>0;both=(w[gb]@d[gb])/math.sqrt(w[gb].sum())if gb.any()else 0.
    return dict(z=Z,d=D,e=E,n=len(rows),n2=int(sum((z>=2)&(k>=2))),n3=int(sum((z>=3)&(k>=2))),n4=int(sum((z>=4)&(k>=2))),nb=int(sum(gb)),bz=both,nb2=int(sum(gb&(z>=2))),rb=int(sum(z<=-2.8)),loo=min(loo),chi=(w@(d-D)**2)/max(1,len(w)-1),dom=max(w)/W,trig=int(sum(tr)))
def run():
    rows=getcsv('derived/admitted.csv');st=roster()[1];table=defaultdict(list)
    for r in rows:table[r['tm']].append(r)
    out=[];events=[]
    for tm,rs in table.items():
        z=stack(tm);models=[component(z,t)for t in (False,True)]
        for r in rs:
            keys=['tic','tm','name','sign','period','epoch','hour']
            id={k:r[k]for k in keys}
            metrics=[]
            for j,m in enumerate(models):
                vv=batch(m,r);metrics.append(summary(vv))
                for v in vv:events.append(dict(**id,triggered=j,**v))
            a,b=metrics
            zz=min(float(r['zs']),a['z'],b['z'])
            bs=min(float(r['zb']),a['bz'],b['bz']);ll=min(float(r['sl']),a['loo'],b['loo'])
            rad=109.076*float(st[tm]['rad'])*math.sqrt(max(0.,np.mean([a['d'],b['d'],float(r['c_dep'])])/1.e6))
            days=float(r['period']);th=float(r['hour'])/(24.*.0756*float(st[tm]['rad'])*float(st[tm]['mass'])**(-1./3.)*days**(1./3.))
            kmin=min(a['n2'],b['n2']);kb=min(a['nb2'],b['nb2']);chi=max(a['chi'],b['chi'])
            quality=bool(zz>=4.7 and ll>=3. and bs>=2. and kmin>=2 and kb>=1 and max(a['rb'],b['rb'])==0 and max(a['dom'],b['dom'])<=.67 and chi<=4. and 0.<rad<=2.5 and .29<th<1.32)
            score=zz+.45*ll+.18*max(-5.,bs)+.25*min(kb,4)+.18*min(kmin,5)-.20*max(0.,chi-1.)
            out.append(dict(**id,ntess=r['ntess'],ntce=r['ntce'],tmagnitude=st[tm]['tmagnitude'],ruwe=st[tm]['ruwe'],ipd=st[tm]['ipd'],quality=int(quality),score=score,zz=zz,bs=bs,ll=ll,kmin=kmin,kb=kb,r_proxy=rad,central_ratio=th,**{'clear_'+k:v for k,v in a.items()},**{'all_'+k:v for k,v in b.items()}))
    out.sort(key=lambda x:-x['score'])
    write('derived/quality.csv.gz',out);write('derived/visits.csv.gz',events)
    for sign in ['1','-1']:
        sel=[x for x in out if x['quality']and x['sign']==sign]
        print(sign,len(sel),len(set(v['tic']for v in sel)),flush=True);seen=set()
        for x in sel:
            if x['tic']in seen:continue
            seen.add(x['tic'])
            print(x['tic'],x['name'],round(float(x['period']),6),x['hour'],round(x['r_proxy'],2),round(x['zz'],2),round(x['ll'],2),x['kmin'],x['kb'],round(x['bs'],2),x['ntess'],x['ntce'],round(float(x['ruwe']),2),flush=True)
            if len(seen)>=18:break
if __name__=='__main__':run()
