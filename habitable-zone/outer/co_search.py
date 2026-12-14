"""Screen the five registered science fits and same-photon and stellar sensitivity checks."""
from co_model import *
from scipy.signal import find_peaks
from scipy.stats import chi2
DRAW=4095
def localpeaks(a,p,result,n=6):
    ok=np.ones(len(p),bool);out=[]
    for j in range(n):
        if not np.any(ok):break
        w=int(np.where(ok,result.gain,-np.inf).argmax());peak=p[w]
        out.append(peak);ok&=abs(1./p-1./peak)>.95/np.ptp(a.t)
    return out
def wild(a,z,selected,mode='main',draws=DRAW,seed=4912):
    ans=[];t=a.t;Q=a.Q
    H=np.c_[z.c,z.d];rng=np.random.default_rng(seed)
    m=len(z.p)
    for block in (0,7,30,90):
        group=np.floor((t-min(t))/block)if block else np.arange(len(t))
        _,ix=np.unique(group,return_inverse=True)
        n=int(ix.max()+1);maxima=[]
        # One wild sign for all instruments within a given block, retaining their residual pattern.
        for start in range(0,draws,128):
            count=min(128,draws-start)
            signs=rng.integers(0,2,(count,n))*2.-1.
            y=signs[:,ix]*a.r;y-=y@Q@Q.T
            d=y@H;v=d[:,:m]**2+d[:,m:]**2
            maxima.extend((v.max(axis=1)/np.sum(y*y,axis=1)).tolist())
        for j,period in enumerate(selected):
            w=np.argmin(abs(z.p-period));value=z.fraction[w]
            hits=int(sum(np.array(maxima)>=value-1.e-12));p=(1.+hits)/(1.+draws)
            ans.append(dict(label=a.s.label,model=mode,days=block,groups=n,draws=draws,rank=j+1,P=period,stat=value,threshold95=np.quantile(maxima,.95),hits=hits,
                            p=p,bonf5=min(1.,5*p),primary=int(mode=='main'and j==0 and block==30)))
    return ans
def probes(s,p,peak):
    out=[];X=np.column_stack([(s.era==g)*1. for g in sorted(set(s.era))]+[(s.t-REF)/YR])
    for name in PROXY:
        v=activity(s,name)
        if v is None:continue
        q=(abs(v)>0.)
        # Restrict extra CLS or HARPS zeros due to unavailable proxies, keep true era-median samples.
        ok=np.isfinite(s.act[:,PROXY.index(name)])
        if sum(ok)<25 or np.std(v[ok])<1.e-8:continue
        b=restrict(s,ok);a=build(b,X[ok],v[ok])
        z=point(a,peak)
        rv=fit(s,p,'simple')
        proj=project(rv,v);coef=(proj@rv.r)/np.sqrt((proj@proj)*(rv.r@rv.r))
        out.append(dict(label=s.label,proxy=name,count=sum(ok),rho=coef,**z))
    return out
def season(t,phase=0.):
    # Gap-minimizing origin at longest gap in annual window, from dates alone.
    f=np.sort((t/YR)%1.);x=np.diff(np.r_[f,f[0]+1]);i=x.argmax()
    off=f[i]+x[i]/2.
    return np.floor(t/YR-off).astype(int)
def prediction(s,p,peak,phase,mode='main',exc=-1,justfit=False):
    a=fit(s,p,mode,exc);v=signal(s.t,peak)@np.array([np.cos(phase),np.sin(phase)])
    b,e,z=signed(a,v)
    return dict(A=b,error=e,Z=z,opposite=-z)
def skip(s,p,peak,phase):
    out=[];g=season(s.t)
    for u in sorted(set(g)):
        b=restrict(s,g!=u);fit1=prediction(b,p,peak,phase)
        out.append(dict(label=s.label,P=peak,year=u,dropped=sum(g==u),**fit1))
    return out
def split(s,peak,exc=-1,kind='lead',mode='main'):
    # A conditional phase-consistency diagnostic. Period selection can depend on all training data.
    out=[];g=season(s.t)
    for key,m in [('chronological',s.t<=np.median(s.t)),('season_even',(g%2)==0)]+([('HARPS_to_CLS',np.isin(s.era,['hp','hn']))]if s.join else []):
        if min(sum(m),sum(~m))<30:continue
        train=restrict(s,m);test=restrict(s,~m)
        # The nuisance periods are published constants here, never reoptimized on the unseen half.
        p=CLOCKS[s.id];a=fit(train,p,mode,exc);signal1=point(a,peak)
        check=prediction(test,p,peak,signal1['phase'],mode,exc)
        out.append(dict(label=s.label,kind=kind,P=peak,split=key,train=sum(m),test=sum(~m),train_A=signal1['A'],train_phase=signal1['phase'],train_z=signal1['raw_z'],**check))
    return out
def inject(a,z,p):
    out=[];s=a.s;idx=np.unique(np.linspace(1,len(z.p)-2,6).astype(int))
    for j in idx:
        period=z.p[j]
        for angle in (0.,.5*np.pi):
            v=signal(s.t,period)@np.array([np.cos(angle),np.sin(angle)])
            b,err,z0=signed(a,v)
            for mass in (3.,10.):
                K0=K(mass,period,s.star['mass'])
                for sign in (-1.,1.):
                    y=a.r+sign*K0*project(a,v);w=((y@z.c)**2+(y@z.d)**2);ibest=w.argmax()
                    vv=project(a,v);amp=sign*vv@y/(vv@vv)
                    if not np.isclose(amp,sign*b+K0):raise ValueError('wrong sign')
                    e=np.sqrt((y@y-amp*amp*(vv@vv))/((a.dof-1)*(vv@vv)))
                    out.append(dict(label=s.label,P=period,phase=angle,mass=mass,orientation=sign,K_in=K0,A=amp,error=e,Z=amp/e,peak=z.p[ibest],
                                    local_match=int(abs(1./period-1./z.p[ibest])*np.ptp(s.t)<=.5),increment=amp-sign*b))
    return out
def execute():
    rows=getdata();tops=[];null=[];stress=[];activityrows=[];leave=[];halves=[];injections=[];raw=[];public=[]
    for i,s in enumerate(scientific(rows)):
        p=minimize_clocks(s);a,P=fixed(s,p);z=grid(a,P);sel=localpeaks(a,P,z)
        n=len(P);span=np.ptp(a.t)
        for j,peak in enumerate(sel):
            r=point(a,peak)
            rayleigh=min(abs(1./peak-1./q)*span for q in PROBES[s.id]+[YR])
            tops.append(dict(label=s.label,rank=j+1,nights=len(s.t),span=span,n_grid=n,nuisance=' '.join('%.9f'%x for x in p),scale=a.scale,prior_bins=rayleigh,
                             year_bins=abs(1./peak-1./YR)*span,grid_bonf=min(1.,5.*n*r['p_fixed']),**r))
        print(s.label,'main',np.round(sel[:3],2),flush=True)
        for name,mode in [('main','main'),('annual','annual'),('red','red'),('strong','strong')]:
            b=fit(s,p,mode);q=grid(b,P);local=localpeaks(b,P,q)
            null.extend(wild(b,q,local,name,draws=DRAW if name=='main'else 2047,seed=291798+i))
            if name=='main':
                injections.extend(inject(a,z,p))
                for f,score in zip(P,z.fraction):raw.append(dict(label=s.label,P=f,frac=score))
        for j,peak in enumerate(sel[:3]):
            phase=point(a,peak)['phase']
            activityrows+=probes(s,p,peak)
            leave+=skip(s,p,peak,phase);halves+=split(s,peak)
            for mode in ('main','simple','flat','rich','curve','rotation','annual','published','harmonic','red','strong','DRS','native','lenient','equal_error','fixed_known'):
                alternate=mode in ('DRS','native','lenient','equal_error')
                q=series(rows,s.id,'flat'if mode=='equal_error'else mode,s.join)if alternate else s
                pp=CLOCKS[s.id]if mode=='fixed_known'else p
                b=fit(q,pp,'main'if alternate or mode=='fixed_known'else mode)
                z1=grid(b,P);k=z1.gain.argmax()
                f1=point(b,peak);trial=signal(q.t,peak)@np.array([np.cos(phase),np.sin(phase)]);v= signed(b,trial)
                stress.append(dict(label=s.label,rank=j+1,mode=mode,n=len(b.t),topP=P[k],topA=z1.amp[k],topScore=z1.fraction[k],
                          projection=v[0],sigma=v[1],signed_z=v[2],opposite_z=-v[2],**f1))
        for w in [YR,*PROBES[s.id]]:
            if w in p:continue
            public.append(dict(label=s.label,**point(a,w)))
    for label,tab in [('peaks',tops),('wild',null),('sensitivity',stress),('proxies',activityrows),('deletion',leave),('halves',halves),('injections',injections),('historical',public),('intervals',raw)]:
        write(C/(label+('.csv.gz'if len(tab)>350 else '.csv')),tab)
    for row in null:
        if row['primary']:print(row['label'],round(row['P'],3),row['p'],row['bonf5'])
if __name__=='__main__':execute()
