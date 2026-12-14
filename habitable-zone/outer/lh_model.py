"""LHS 1903 local discovery-only timing profiles with linear nuisance marginalization."""
from lh_io import P,arrays,read
from collections import defaultdict
from functools import lru_cache
from scipy.ndimage import median_filter
from scipy.signal import find_peaks
from scipy.special import logsumexp,log_ndtr
from scipy.linalg import solve
import csv,io,gzip,numpy as np
CODE='da56b3c319b58408830611f4698dc122956dc6568fe7a7b24bd059cbbf08a831'
def write(p,rows):
    z=io.StringIO(newline='');w=csv.DictWriter(z,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    b=z.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
def mad(t):return np.median(np.abs(t-np.median(t)))*1.4826
def planets():return {r['pl_name'][-1]:{k:float(v) for k,v in r.items()if k.startswith(('pl_','st_'))and k not in ('pl_name','pl_refname') and v}for r in read(P/'nasa.csv')}
PLANETS=planets()
ORBIT={k:r['pl_orbper']for k,r in PLANETS.items()}
T0={k:r['pl_tranmid']-2457000 for k,r in PLANETS.items()}
DUR={k:r['pl_trandur']*60. for k,r in PLANETS.items()}
DEP={k:1e6*r['pl_ratror']**2 for k,r in PLANETS.items()}
LAG=np.arange(-90.,90.01,.5)
def center(k,n):return T0[k]+ORBIT[k]*n
@lru_cache(None)
def occult(k,tess,scaled):
    # Integrate occulted arcs of stellar annuli. Mid-transit impact parameters all exceed k_R.
    b=PLANETS[k]['pl_imppar'];rp=PLANETS[k]['pl_ratror']
    assert b>rp
    u1,u2=(.40,.23)if tess else(.50,.20)
    x=np.linspace(0,1,1501);z=np.sqrt(b*b+((1+rp)**2-b*b)*x*x)[:,None]
    lo=z-rp;hi=np.minimum(z+rp,1.)
    grid,w=np.polynomial.legendre.leggauss(64)
    r=lo+.5*(hi-lo)*(1+grid)
    mu=np.sqrt(np.maximum(1-r*r,0.));I=1-u1*(1-mu)-u2*(1-mu)**2
    alpha=np.arccos(np.clip((r*r+z*z-rp*rp)/(2*r*z),-1.,1.))
    area=(hi-lo).ravel()*np.sum(alpha*I*r*w,axis=1)
    prof=area/(np.pi*(1-u1/3-u2/6)*rp**2)
    t=x*.5*DUR[k]*scaled;tt=np.arange(0.,t[-1]+4,.03);dt=2. if tess else 1.
    return tt,np.mean([np.interp(abs(tt+j*dt),t,prof,right=0.) for j in (-.4,-.2,0,.2,.4)],axis=0)
def shape(t,k,tess,scaled):
    return np.interp(abs(t),*occult(k,tess,scaled),right=0.)
def clean(a,tess,raw=False,low=False):
    if tess:
        ts=a['t'];flux=a['raw'if raw else 'f'];err=flux*0+1;ok=np.isfinite(ts+flux)&(flux>0)
    else:
        ts=a['BJD_TIME']-2457000;flux=a['FLUX'];err=a['FLUXERR']
        ok=(a['EVENT']==0)&(a['STATUS']==0)&np.isfinite(ts+flux+err)&(flux>0)&(err>0)
    t=ts[ok];norm=np.median(flux[ok]);y=(flux[ok]/norm-1)*1e6;e=err[ok]/norm*1e6
    white=max(.6*np.median(e),mad(np.diff(y))*.70710678)
    bad=abs(y-median_filter(y,size=15,mode='reflect'))>8.5*np.maximum(white,e)
    if tess:e[:]=white
    else:e*=white/np.median(e)
    cols=[]
    if not tess:
        roll=np.radians(a['ROLL_ANGLE'][ok])
        vs=[a['BACKGROUND'][ok],*((a['CENTROID_'+x]-a['LOCATION_'+x])[ok]for x in 'XY')]
        for v in vs:
            q=np.isfinite(v);s=mad(v[q])
            if q.mean()>.9 and s>1e-12:bad|=~q|(abs(v-np.median(v[q]))>9*s)
        vs.extend(g(roll*j)for j in range(1,3 if low else 4)for g in(np.sin,np.cos))
        if not low:vs.extend(a[n][ok]for n in ['DARK','SMEARING_LC','CONTA_LC'])
        for v in vs:
            q=np.isfinite(v)
            if q.mean()<.95:continue
            mid=np.median(v[q]);s=mad(v[q])
            if s>1e-12:cols.append(np.clip((np.where(q,v,mid)-mid)/s,-7,7))
    v=np.array(cols).T if cols else np.zeros((len(t),0))
    return t[~bad],y[~bad],e[~bad],v[~bad]
def enumerate_events(t,pad=90):
    events=[]
    for k in 'bcde':
        nmin=int(np.floor((t.min()-T0[k])/ORBIT[k]));nmax=int(np.ceil((t.max()-T0[k])/ORBIT[k]))
        for n in range(nmin,nmax+1):
            if np.any(abs(t-center(k,n))*1440.<.53*DUR[k]+pad):events.append((k,n))
    return events
def project(X,y,q,scale,mean):
    # Unit whitened normals. Independent Gaussian coefficient priors in ppm.
    A=X.T@X+np.diag(1/scale**2)
    xy=X.T@y+mean/scale**2
    xq=X.T@q
    b=solve(A,xy,assume_a='pos',check_finite=False)
    U=-(y-X@b)@q
    W=np.maximum(0.,np.sum(q*q,axis=0)-np.sum(xq*solve(A,xq,assume_a='pos',check_finite=False),axis=0))
    return U,W
def whiten(t,e,F,red,tau):
    if red<1:return F/e[:,None]
    # Innovation filter for stationary exponential GP plus heteroscedastic white noise.
    v=red**2;mu=np.zeros(F.shape[1]);out=np.empty_like(F)
    phi=np.exp(-np.diff(t,prepend=t[0])/tau)
    for j in range(len(t)):
        a=phi[j];v=v*a*a+(1-a*a)*red**2;mu*=a
        den=v+e[j]**2;res=F[j]-mu;out[j]=res/np.sqrt(den)
        mu+=v/den*res;v*=e[j]**2/den
    return out
def profile(data,event,tess,scaled,centers,variant):
    ts,flux,err,v=data;k,n=event;dur=DUR[k];dt=(ts-center(k,n))*1440.
    mask=abs(dt)<max(2.7*dur,180+dur) if tess else np.ones(len(dt),bool)
    if mask.sum()<30:return
    t=dt[mask];y=flux[mask];y=y-np.median(y);e=err[mask];v=v[mask]
    if (abs(t)<.53*dur+40).sum()<5:return
    u=t/max(1.,np.ptp(t));cols=[np.ones(len(t)),u]
    if variant!='low':cols.append(u*u)
    cols.extend(v.T)
    scales=[5000.]*len(cols);means=[0.]*len(cols);near=[];overlap=[]
    for o,m in enumerate_events(ts[mask],90):
        if (o,m)==event:continue
        dz=(center(o,m)-center(k,n))*1440.+centers.get((o,m),0.)
        q=shape(t-dz,o,tess,scaled)
        if q.max()<.05:continue
        cols.append(-q);scales.append(.28*DEP[o]+40);means.append(DEP[o]);near.append(o+str(m))
        if abs(dz)<.52*(dur+DUR[o])+15:overlap.append(o+str(m))
    X=np.array(cols).T;scales=np.array(scales);means=np.array(means)
    q0=shape(t-centers.get(event,0.),k,tess,scaled)
    y0=y+q0*DEP[k];x=X/e[:,None]
    b=solve(x.T@x+np.diag(1/scales**2),x.T@(y0/e)+means/scales**2,assume_a='pos')
    r=y0-X@b;white=mad(np.diff(r))*.70710678
    e=np.clip(white/np.median(e),.9,1.8)*e
    idx=np.floor((t-t[0])/20).astype(int);count=np.bincount(idx)
    ok=count>=4
    rms20=mad(np.bincount(idx,weights=r)[ok]/count[ok]) if ok.sum()>5 else 0.
    ex20=np.median(np.sqrt(np.bincount(idx,weights=e*e)[ok])/count[ok])if ok.any()else np.median(e)
    red=max(80.,np.sqrt(max(0.,rms20**2-ex20**2)))* (1.6 if variant=='red'else 1.)
    q=shape(t[:,None]-LAG,k,tess,scaled)
    F=whiten(t,e,np.column_stack((y,X,q)),red,20.)
    d=1+X.shape[1];U,W=project(F[:,1:d],F[:,0],F[:,d:],scales,means)
    # Determine coverage at nominal ingress and egress, including gaps.
    a=(1+int(tess));cov=[a*np.sum(abs(t-z)<12)/24 for z in(-.46*dur,0.,.46*dur)]
    meta=dict(rows=len(t),near=' '.join(near),overlap=' '.join(overlap),white=np.median(e),red=red,
              ingress=cov[0],central=cov[1],egress=cov[2],exposure=a*np.sum(abs(t)<.5*dur)/dur)
    return U,W,meta
def evaluate(U,W,k):
    prior=DEP[k];s=.25*prior+55.;c=W+s**-2;A=prior/s**2
    norm=-.5*(prior/s)**2-.5*np.log1p(W*s*s)
    ls=.5*(U+A)**2/c+norm;neg=.5*(U-A)**2/c+norm
    # Keep each sign on the correct half-line. Otherwise, e.g., a strong
    # dimming can service the opposite sign through a tiny prior tail.
    ls+=log_ndtr((U+A)/np.sqrt(c))-log_ndtr(prior/s)
    neg+=log_ndtr((A-U)/np.sqrt(c))-log_ndtr(prior/s)
    j=ls.argmax();p=np.exp(ls-logsumexp(ls));mu=p@LAG
    qt=np.interp([.025,.16,.5,.84,.975],np.cumsum(p),LAG)+.25
    return dict(lag=LAG[j],mean=mu,sd=np.sqrt(p@(LAG-mu)**2),lo95=qt[0],lo=qt[1],median=qt[2],hi=qt[3],hi95=qt[4],
        p_edge=p[abs(LAG)>80].sum(),ll=ls[j],lnbf=logsumexp(ls)-np.log(len(LAG)),inverse=neg.max(),inverse_lag=LAG[neg.argmax()],
        inverse_lnbf=logsumexp(neg)-np.log(len(LAG)),depth=(U[j]+A)/c[j],error=c[j]**-.5,
        z=U[j]/np.sqrt(max(1e-15,W[j])),z0=U[len(LAG)//2]/np.sqrt(max(1e-15,W[len(LAG)//2]))),ls,neg
VARIANTS=['main','other','short','long','red','low']
def run():
    sources=list(arrays(CODE));out=[];stats=[];profiles=[]
    for variant in VARIANTS:
        aperture='rinf' if variant=='other' else 'default'
        scaled={'short':.94,'long':1.06}.get(variant,1.)
        blocks=defaultdict(list)
        for r,a in sources:
            tess=r['kind']=='2min'
            if not tess and r['kind']!=aperture:continue
            data=clean(a,tess,raw=variant=='other',low=variant=='low')
            for event in enumerate_events(data[0]):
                if np.sum(np.abs(data[0]-center(*event))*1440.<.53*DUR[event[0]]+40)<5:continue
                blocks[event].append((data,tess,r['key']))
        centers={}
        for it in range(3):
            changes={}
            for event,obs in sorted(blocks.items()):
                k,n=event;results=[];keys=[];inst=[]
                for data,tess,key in obs:
                    res=profile(data,event,tess,scaled,centers,variant)
                    if res is None:continue
                    U,W,meta=res
                    if it==2:
                        stats.append(dict(variant=variant,planet=k,n=n,key=key,**meta,**evaluate(U,W,k)[0]))
                    keys.append(key);inst.append('T'if tess else 'C');results.append(res)
                if not results:continue
                U=sum(x[0]for x in results);W=sum(x[1]for x in results)
                res,ls,neg=evaluate(U,W,k)
                if res['lnbf']>4 and res['sd']<20 and abs(res['mean'])<60:changes[event]=res['median']
                if it!=2:continue
                meta=[x[2]for x in results]
                row=dict(variant=variant,planet=k,n=n,source=''.join(inst),visits=' '.join(keys),
                       bjd=center(k,n)+2457000.,overlap=' '.join(x['overlap']for x in meta).strip(),
                       ingress=sum(x['ingress']for x in meta),egress=sum(x['egress']for x in meta),
                       exposure=sum(x['exposure']for x in meta),**res)
                row['basic']=int(row['lnbf']>=6 and row['sd']<=15 and row['p_edge']<.01
                        and row['lnbf']-row['inverse_lnbf']>6 and row['exposure']>=.29)
                row['strong']=int(row['basic'] and row['sd']<=8 and row['lnbf']>=10 and
                        row['lo95']>-70 and row['hi95']<70 and row['ingress']>.3 and row['egress']>.3 and not row['overlap'])
                out.append(row)
                if variant in ('main','other'):
                    profiles.append(dict(variant=variant,planet=k,n=n,
                        ll=' '.join('%.7g'%x for x in ls),llneg=' '.join('%.7g'%x for x in neg)))
            centers=changes
        print(variant,len(blocks),len(centers),flush=True)
    write(P/'events.csv',out);write(P/'singles.csv',stats);write(P/'profiles.csv.gz',profiles)
if __name__=='__main__':run()
