"""Retrospective occultation coverage tests on the three existing raw K2 stamps.

This is a conditional geometry calculation on retained binary simulations.
It does not alter a frozen search, rerun TRICERATOPS or certify an FPP.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
from numba import njit
from scipy.special import logsumexp
from astropy.io import fits
import epic211_sb_combined as sc

B=sc.B
STAMPS=Path('k2/archive/combined/211904757')
T=2308.5045832513
P=26.671524360371723
E=.02043359821692
CAMPS=(5,16,18)
U=np.array([0.,.5,1.])/24.
DEPTHS=np.array([.01,.03,.06,.1,.2,.35])
PLAN='7f9543ac2f192b8087b1effb5c14596444d857f465447904d9e1c39fd998a2d2'

def digest(p):
    return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()

def off(t,t0,per):
    return np.abs(((t-t0+per/2)%per)-per/2)

def stamps():
    data=[];inj=[];times=[]
    assert digest(B/'SECONDARY.md')==PLAN
    for c in CAMPS:
        p=STAMPS/f'tpf_{c}.fits.gz'
        receipt=json.loads(Path(str(p)+'.json').read_bytes())
        assert p.stat().st_size==receipt['size'] and digest(p)==receipt['sha256']
        with fits.open(p)as h:
            v=h[1].data
            dx=h[1].header
            assert abs(dx['TIMEDEL']-E)<1e-7 and abs(dx['FRAMETIM']*270./86400.-E)<1e-6
            pix=(h[2].data&2)!=0
            t=v['TIME'].astype(float)
            y=v['FLUX'][:,pix].sum(axis=1,dtype='float64')
            ok=(v['QUALITY']==0)&np.isfinite(t)&np.isfinite(y)
            keep=ok&(off(t,T,P)>.6)&(off(t,2308.5064651,26.67147589)>.6)&(off(t,2318.31251,75.66506)>.6)
            f=y[keep];u=t[keep];cad=v['CADENCENO'][keep]
            assert np.all(np.diff(u)>.99*E)and np.median(f)>0
            times.append(u)
            rel=f/np.median(f)-1.
            hi=rel.max();lo=-rel.min()
            m=max(lo,hi)
            # A counterfactual baseline no higher than the largest observed
            # is enough to make 2*m a bound, before a one percentage point margin.
            budgets=dict(raw=max(.03,.01+m),six=max(.06,.01+m),double=max(.03,.01+2*m))
            data.append(dict(campaign=c,sha256=receipt['sha256'],cadences=len(t),valid=ok.sum(),
              unmasked=len(f),tmin=u.min(),tmax=u.max(),median_rate=np.median(f),
              crowding=dx['CROWDSAP'],aperture=pix.sum(),dim=lo,bright=hi,
              dim_cadence=cad[rel.argmin()],bright_cadence=cad[rel.argmax()],
              sd=rel.std(),mad=np.median(abs(rel))*1.4826,**budgets))
            for budget,val in budgets.items():
                for depth in DEPTHS:
                    # Inject separately into each raw exposure with a fixed median,
                    # scaling the aperture count rate, not the readout uncertainty.
                    for s in (1,-1):
                        new=f*(1.-s*depth)/np.median(f)-1.
                        assert np.allclose((rel-new)/(1.+rel),s*depth)
                        inj.append(dict(campaign=c,budget=budget,cut=val,sign=s,depth=depth,
                             n=len(f),above_observed=np.mean(-s*new>m),
                             above_budget=np.mean(-s*new>val),min_signed=np.min(-s*new),
                             max_signed=np.max(-s*new)))
    summary=pd.DataFrame(data)
    summary.to_csv(B/'exposure_budget.csv',index=False)
    pd.DataFrame(inj).to_csv(B/'exposure_injections.csv',index=False)
    return times,summary

def offset(e,w):
    def mean(v):
        Ecc=np.arctan2(np.sqrt((1.-e)*(1.+e))*np.sin(v),e+np.cos(v))
        return Ecc-e*np.sin(Ecc)
    return ((mean(1.5*np.pi-w)-mean(.5*np.pi-w))%(2.*np.pi))/(2.*np.pi)

@njit
def closest(t,x):
    i=np.searchsorted(t,x)
    if i==0:return t[0]-x
    if i==len(t):return x-t[-1]
    return min(x-t[i-1],t[i]-x)

@njit
def worst(t,x,h):
    # Nearest-exposure distance is piecewise linear. Its maxima are
    # endpoints or the midpoints between successive retained timestamps.
    left=x-h;right=x+h
    mx=max(closest(t,left),closest(t,right))
    i=max(1,np.searchsorted(t,left))
    while i<len(t):
        mid=.5*(t[i]+t[i-1])
        if mid>right:break
        if mid>=left:mx=max(mx,.5*(t[i]-t[i-1]))
        i+=1
    return mx

@njit
def coverage(t,centers,period,uncert):
    d=np.full((len(centers),len(uncert)),1.e5)
    for i in range(len(centers)):
        x=centers[i];p=period[i]
        j=int(np.floor((t[0]-x)/p))
        while x+j*p<=t[-1]+1.:
            if x+j*p>=t[0]-1.:
                for l in range(len(uncert)):
                    d[i,l]=min(d[i,l],worst(t,x+j*p,uncert[l]))
            j+=1
    return d

@njit
def common(z,k):
    # Uniform secondary disk fraction hidden by the unit-radius primary.
    if z>=1+k:return 0.
    if z<=abs(1.-k):return min(1.,1./(k*k))
    a=np.arccos(max(-1.,min(1.,(z*z+k*k-1.)/(2.*z*k))))
    b=np.arccos(max(-1.,min(1.,(z*z+1.-k*k)/(2.*z))))
    s=np.sqrt(max(0.,(1+k-z)*(z+1-k)*(z+k-1)*(z+k+1)))
    return max(0.,min(1.,(k*k*a+b-.5*s)/(np.pi*k*k)))

@njit
def lower_bound(k,b,ci,vmax,f,dist):
    # Integrate the lower envelope by layers of nested subintervals.
    # Each disc fraction differential applies whenever |t| <= h.
    out=np.zeros_like(dist)
    for i in range(len(k)):
        ki=k[i];bi=b[i];mu=ci[i];vv=vmax[i]
        if bi>=1.+ki:continue
        upper=1.+ki;prev=0.
        for j in range(1,65):
            z=upper-(upper-bi)*(j/65.)
            block=common(z,ki)
            step=max(0.,block-prev);prev=block
            if step<=0.:continue
            h=(np.sqrt(max(0.,(1.+mu*mu)*z*z-bi*bi))-mu*bi)/((1+mu*mu)*vv)
            for l in range(dist.shape[1]):
                grab=max(0.,min(E,2.*h,h+.5*E-dist[i,l])/E-2./270.)
                out[i,l]+=f[i]*step*grab
    return out

if __name__=='__main__' and sys.argv[1]=='budget':
    t,s=stamps();print(s[['campaign','valid','unmasked','dim','bright','raw','six','double']].to_string(index=False))


def enlarged():
    rows=[];tim=[];diagnostics=[]
    for c in CAMPS:
        with fits.open(STAMPS/f'tpf_{c}.fits.gz')as h:
            x=h[1].data;t=x['TIME'].astype(float)
            ok=(x['QUALITY']==0)&np.isfinite(t)&(off(t,T,P)>.6)&(off(t,2308.5064651,26.67147589)>.6)&(off(t,2318.31251,75.66506)>.6)
            small=(h[2].data&2)!=0
            pix=(h[2].data&1)!=0
            assert not np.any(small&~pix)
            y=x['FLUX'][:,pix].sum(axis=1,dtype='float64')
            s=x['FLUX'][:,small].sum(axis=1,dtype='float64')
            ok&=np.isfinite(y)&np.isfinite(s)
            u=t[ok];tim.append(u)
            ds=s/np.median(s[ok])-1.;dy=y/np.median(y[ok])-1.
            m=max(abs(dy[ok]))
            rows.append(dict(campaign=c,valid=ok.sum(),npix=int(pix.sum()),
                dim=-dy[ok].min(),bright=dy[ok].max(),sd=dy[ok].std(),
                raw=max(.03,.01+m),six=max(.06,.01+m),double=max(.03,.01+2*m)))
            q=np.where(ok)[0][np.argmin(ds[ok])]
            for j in range(max(0,q-4),min(q+5,len(x))):
                diagnostics.append(dict(campaign=c,relative=j-q,cadence=x['CADENCENO'][j],time=t[j],
                    quality=x['QUALITY'][j],small=ds[j],full=dy[j],pos1=x['POS_CORR1'][j],pos2=x['POS_CORR2'][j]))
    pd.DataFrame(diagnostics).to_csv(B/'pointing.csv',index=False)
    b=pd.DataFrame(rows)
    b.to_csv(B/'wide_budget.csv',index=False)
    return tim,b

def path_at_secondary(e,w,k,a,ci,period,dt):
    # Different anomaly expression and exact Kepler propagation, from the
    # superior conjunction rather than the time offset from the primary.
    v=1.5*np.pi-w
    ecc=2*np.arctan2(np.sqrt(1.-e)*np.sin(v/2),np.sqrt(1.+e)*np.cos(v/2))
    m=(ecc-e*np.sin(ecc)+2*np.pi*dt/period+np.pi)%(2*np.pi)-np.pi
    ep=m+.85*e*np.sign(m)
    for _ in range(20):
        de=(ep-e*np.sin(ep)-m)/(1-e*np.cos(ep))
        ep-=de
        if np.max(abs(de))<1.e-12:break
    assert np.max(abs(ep-e*np.sin(ep)-m))<2e-12
    x=a*(np.cos(ep)-e);y=a*np.sqrt(1.-e*e)*np.sin(ep)
    xx=x*np.cos(w)-y*np.sin(w)
    yy=x*np.sin(w)+y*np.cos(w)
    sep=np.hypot(xx,ci*yy)
    return sep,yy

def check_geometry(z,d,bnd):
    # d rows are campaign-major nearest distances at each uncertainty.
    rng=np.random.default_rng(421197)
    ids=np.where(bnd.ravel()>0)[0]
    assert len(ids)>0
    i,j=np.unravel_index(rng.choice(ids,min(len(ids),2500),replace=False),bnd.shape)
    z=z.iloc[i];n=len(z)
    e,w,k,a,ci,p,f=[z[x].to_numpy()[:,None]for x in ('e','w','k','a','ci','period','f')]
    sep,yy=path_at_secondary(e,w,k,a,ci,p,0.)
    np.testing.assert_allclose(sep.ravel(),z.b2,rtol=1e-9,atol=5e-10)
    def mean(v):
        ee=2*np.arctan2(np.sqrt(1-e)*np.sin(v/2.),np.sqrt(1+e)*np.cos(v/2.))
        return ee-e*np.sin(ee)
    np.testing.assert_allclose(offset(e,w),((mean(1.5*np.pi-w)-mean(.5*np.pi-w))/(2*np.pi))%1.,rtol=0,atol=1.e-11)
    slack=[]
    for sign in (1.,-1.):
        dt=sign*d[i,j,None]+E*((np.arange(270)+.5)/270.-.5)
        h,y=path_at_secondary(e,w,k,a,ci,p,dt)
        assert np.max((h<1.+k)&(y>0.))==0
        v=discavg(h,k.ravel())*f.ravel()
        slack.append(v-bnd[i,j])
        assert np.min(v-bnd[i,j])>=-1.e-9
    return dict(n=n,signs=2,min_slack=float(np.min(slack)),median_slack=float(np.median(slack)))

@njit
def discavg(h,k):
    out=np.zeros(len(k))
    for i in range(len(k)):
        for j in range(h.shape[1]):out[i]+=common(h[i,j],k[i])/h.shape[1]
    return out

def limits(z,tim):
    k,e,w,b,a,c,f,p,t=[z[x].to_numpy()for x in ('k','e','w','b2','a','ci','f','period','t0')]
    assert np.min(a*(1-e)-1-k)>-1.e-10 and np.all(k>0)
    assert np.all((c>=0)&(c<1.)) and np.all((f>0)&(f<=.500001))
    np.testing.assert_allclose(b,c*a*(1-e*e)/(1-e*np.sin(w)),atol=1e-8,rtol=1e-8)
    t=t-2454833.+p*offset(e,w)
    d=np.hstack([coverage(x,t,p,U)for x in tim])
    assert np.all(np.diff(d.reshape((-1,3,3)),axis=2)>=-2.e-12)
    vmax=(2.*np.pi/p)*a*np.sqrt((1+e)/(1-e))
    bound=lower_bound(k,b,c,vmax,f,d)
    assert np.all(bound>=0) and np.all(bound<=f[:,None]+1.e-10)
    check=check_geometry(z,d,bound)
    # Independent sampled timing-shift check of the analytic max-min rule.
    r=np.random.default_rng(812393)
    m=0.
    for i in r.choice(len(t),350,replace=False):
        for x in tim:
            ph=t[i]+np.rint((np.median(x)-t[i])/p[i])*p[i]
            xx=ph+np.linspace(-1./24.,1./24.,501)
            idx=np.clip(np.searchsorted(x,xx),1,len(x)-1)
            dist=np.minimum(abs(x[idx]-xx),abs(xx-x[idx-1]))
            val=worst(x,ph,1./24.)
            assert dist.max()<=val+1.e-9 and val<=dist.max()+.000084
            m=max(m,abs(val-dist.max()))
    check['nearest_grid_seconds']=m*86400.
    return bound.reshape((-1,3,3)),check

def counters(bounds,quota):
    # Count campaigns separately, never multiply per-visit or per-reduction rates.
    for k in ['raw','six','double']:
        for f in [.30,.12]:
            for j,hrs in enumerate(U*24.):
                n=np.sum(f*bounds[:,:,j]>quota[k].to_numpy()[None,:],axis=1)
                yield k,f,hrs,n

def summarize(z,allbounds):
    reference=pd.read_csv(B/'orbital_ratios.csv.gz').set_index(['case','astrometry','model','terms'])
    rows=[]
    for case,tp,phot in sc.refs():
        lw=z['lw_'+case].to_numpy()
        yes=np.isfinite(lw)
        ids=z.seed.to_numpy()[yes]
        ix=ids-5728
        assert set(ix)==set(range(8))
        x=lw[yes];a=z[yes]
        spec=['cons_adv_dyn','p3200_dyn_nom','pcool_dyn_nom','pblend_dyn_nom']
        for s,terms in [(v,'both')for v in spec]+[('cons_adv_dyn',q)for q in ('af','rv','half','phot')]:
            al=a.al_weak.to_numpy();rv=a[s].to_numpy()
            delta={'both':al+rv,'af':al,'rv':rv,'phot':np.zeros(len(x)),'half':.5*(al+rv)}[terms]
            xx=x+delta;mx=xx.max()
            w=np.exp(xx-mx)
            def stat(v):
                summ=np.bincount(ix,weights=v,minlength=8)
                with np.errstate(divide='ignore'):
                    pieces=np.log(summ/65536.)+mx
                return sc.odds(pieces,tp)if np.max(summ)>0 else (0.,0.,0.,0.)
            plain=stat(w)
            ref=reference.loc[case,'weak',s,terms]
            np.testing.assert_allclose(plain,[ref.ratio,ref.se,ref.loo_min,ref.loo_max],rtol=3.e-7,atol=2.e-10)
            exp_a=np.bincount(ix,weights=np.exp(x-x.max()),minlength=8)
            pre=np.log(exp_a/65536)+x.max()
            np.testing.assert_allclose(pre,phot,rtol=0.,atol=1.0001e-5)
            for mode,quota,bd in allbounds:
                for kind,f,h,n in counters(bd[yes],quota):
                    # Retain secondary impact and campaign overlap separately.
                    by=np.bincount(n,weights=w,minlength=4)/w.sum()
                    for threshold in (1,2):
                        if threshold==1 and (terms!='both' or s!='cons_adv_dyn'):continue
                        keep=n<threshold
                        v=w*keep
                        post,err,lo,hi=stat(v)
                        retain=v.sum()/w.sum()
                        np.testing.assert_allclose(post/float(plain[0]),retain,rtol=1.e-9,atol=1.e-12)
                        rows.append((case,s,terms,mode,kind,f,h,threshold,plain[0],*by,retain,
                              post,err,lo,hi,v.sum()**2/np.sum(v*v)if v.max()>0 else 0.,
                              .99*post+.01*plain[0],.90*post+.10*plain[0]))
    return pd.DataFrame(rows,columns='case spectra terms aperture rule factor hours min_campaigns before n0 n1 n2 n3 survival ratio se loo_min loo_max ess missed01 missed10'.split())

def run():
    t,s=stamps();tw,sw=enlarged()
    print(sw,flush=True)
    z=sc.samples()
    print('loaded',len(z),flush=True)
    options=[];checks={}
    for name,tim,q in [('mission',t,s),('wide',tw,sw)]:
        b,c=limits(z,tim)
        checks[name]=c
        options.append((name,q,b))
        print(name,c,flush=True)
    result=summarize(z,options)
    assert len(result)==17*2*3*2*3*9 and not result.isna().any(axis=None)
    result.to_csv(B/'secondary_ratios.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    (B/'validation.json').write_text(json.dumps(dict(plan=PLAN,checks=checks,rows=len(result)),indent=2)+'\n')
    print(result.query("aperture=='mission' and rule=='raw' and spectra=='cons_adv_dyn' and terms=='both' and factor==.3 and hours==.5 and min_campaigns==2")[['case','before','survival','ratio','ess']].to_string(index=False))

if __name__=='__main__'and sys.argv[1]=='all':run()
