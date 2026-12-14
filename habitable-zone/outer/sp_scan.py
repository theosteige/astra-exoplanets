"""Full-interval multiple-testing and alias checks on the earlier SPIRou dates."""
from sp_model import *
def split_periods(P,z,t,count=6):
    ok=np.ones(len(P),bool);span=np.ptp(t);out=[]
    for _ in range(count):
        if not ok.any():break
        j=np.where(ok,z.gain,-np.inf).argmax()
        out.append(int(j));ok&=np.abs(1./P-1./P[j])>.95/span
    return out
def nulldraw(a,w,prior,block,draws=8191,seed=613254):
    # Keep each group's residual pattern but flip signs together. Refit all linear nuisance terms per draw.
    q=a.Q;res=a.r;H=np.c_[w.c,w.d];m=len(w.p)
    rng=np.random.default_rng(seed)
    group=np.floor((a.s.night-min(a.s.night))/block).astype(int)
    _,k=np.unique(group,return_inverse=True);ng=k.max()+1
    values=[]
    for i in range(0,draws,128):
        n=min(draws-i,128);x=res*(rng.integers(0,2,(n,ng))*2.-1.)[:,k]
        x=x-x@q@q.T;b=x@H
        norm=np.sum(x*x,axis=1);v=np.max(b[:,:m]**2+b[:,m:]**2,axis=1)/np.maximum(norm,1.e-20)
        values+=v.tolist()
    arr=np.asarray(values);table=[]
    for i,j in enumerate(prior):
        n=int(np.sum(arr>=w.fraction[j]-1.e-12));pp=(1.+n)/(1.+draws)
        table.append(dict(star=a.s.star,rank=i+1,P=w.p[j],days=block,groups=ng,stat=w.fraction[j],draws=draws,exceed=n,p=pp,
                  adjusted=min(1.,5.*pp),max95=np.quantile(arr,.95),max99=np.quantile(arr,.99),passes=int(5.*pp<.05)))
    return table
def alias_family(s,p):
    rot=s.params['rot_stress'];span=np.ptp(s.t);best=[]
    base=[('year',YR),('lunar',29.53059),('lunarsid',27.32166),('day',1.),('sidereal',.9972696)]
    base+=[('rot_h'+str(n),rot/n)for n in range(1,5)]
    for q in read(PUBLIC/'tce_periods.csv'):
        if q['target_name']==s.star:
            base+=[('tce_'+q['period']+'_h'+str(n),num(q['period'])/n)for n in (.5,1.,2.,3.,4.)]
    for label,per in base:
        for y in range(-2,3):
            for d in (-1,0,1):
                f=abs(1./per+y/YR+d/.9972696)
                if f<=0.:continue
                delta=abs(1./p-f)*span
                best.append((delta,label,y,d,1./f))
    a=min(best)
    return dict(nearest=a[1],cycles=a[0],annual_n=a[2],daily_n=a[3],alias_P=a[4])
def diagnostics(s,p):
    out=[]
    for key in PROXIES:
        v=indicator(s,key)
        if v is None:continue
        a=build(s,mode='indicator',y=v);r=peak(a,p)
        out.append(dict(star=s.star,proxy=key,corr=np.corrcoef(v,s.y)[0,1],**r))
    return out
def leaveout(s,p,phi):
    out=[];t=s.t
    for mode,arr in [('night',s.night),('quarter',np.floor((t-t.min())/91.31).astype(int))]:
        for j in np.unique(arr):
            m=arr!=j
            if sum(m)<max(18,.45*len(t)):continue
            a=build(subset(s,m))
            out.append(dict(star=s.star,P=p,drop=mode,index=j,count=sum(~m),**sign(a,p,phi)))
    return out
def halves(s,p):
    out=[]
    for key,m in [('chronological',s.t<=np.median(s.t)),('alternating',np.arange(len(s.t))%2==0)]:
        if min(sum(m),sum(~m))<12:continue
        a=build(subset(s,m));b=build(subset(s,~m))
        r=peak(a,p)
        out.append(dict(star=s.star,P=p,mode=key,ntrain=sum(m),ntest=sum(~m),train=r['K'],trainz=r['nominal'],phase=r['phase'],**sign(b,p,r['phase'])))
    return out
def injections(a,z):
    out=[];s=a.s
    for i in np.unique(np.linspace(2,len(z.p)-3,9).astype(int)):
        v=z.p[i]
        for phase in (0.,np.pi/2):
            h=direction(a.t,v,phase);u=project(a,h)
            prior= signed(a,h)[0]
            for mass in (3.,10.):
                amp=K(mass,v,s.params['mass'])
                for signum in (1.,-1.):
                    new=a.r+u*(amp*signum)
                    y=(new@z.c)**2+(new@z.d)**2;best=z.p[np.argmax(y)]
                    estimated=signum*new@u/(u@u)
                    err=np.linalg.norm(new-signum*estimated*u)/np.sqrt((u@u)*(a.dof-1))
                    if abs(estimated-signum*prior-amp)>1.e-7:raise ValueError('injection')
                    out.append(dict(star=s.star,P=v,phi=phase,mass=mass,orientation=signum,amp=amp,K=estimated,Z=estimated/err,returned=best,
                          within_half_resolution=int(abs(1./best-1./v)*np.ptp(a.t)<=.5)))
    return out
def stress(s,other,P,peaks,z):
    out=[]
    for mode in ('simple','intercept','primary','annual','quadratic','rich','rotation','red','rich_red','long','short',*PIPELINES[1:]):
        t=other.get(mode,s)
        if t is None or len(t.t)<16:continue
        a=build(t,'primary'if mode in PIPELINES else mode)
        q=grid(a,P);top=int(q.gain.argmax())
        for i,j in enumerate(peaks[:3]):
            r=peak(a,P[j]);h=sign(a,P[j],z.phase[j])
            out.append(dict(star=s.star,rank=i+1,mode=mode,nights=len(t.t),jitter=a.jitter,topP=P[top],topK=q.amp[top],topStat=q.fraction[top],**r,**h))
    return out
def test_basis(a,z):
    X=baseline(a.s);y=whiten(a.L,a.y);out=[]
    for j in [0,len(z.p)-1,len(z.p)//2,int(z.gain.argmax())]:
        H=whiten(a.L,np.c_[X,signal(a.t,z.p[j])]);c=np.linalg.lstsq(H,y,rcond=None)[0]
        delta=a.rss-np.linalg.norm(y-H@c)**2
        mismatch=abs(delta-z.gain[j]);db=np.linalg.norm(c[-2:]-[z.bc[j],z.bs[j]])
        if mismatch>1.e-7 or db>1.e-7:raise ValueError('GLS consistency')
        out.append(dict(star=a.s.star,P=z.p[j],gain_err=mismatch,quadrature_err=db))
    return out
def run():
    rows,idx=load();out=defaultdict(list);summary=[]
    for i,name in enumerate(PLAN[:5]):
        other={k:series(rows,idx,name,k)[0]for k in PIPELINES};s=other['primary']
        if s is None or len(s.t)<20:
            print('unusable',name);continue
        a=build(s);P=gridperiods(s);z=grid(a,P);peaks=split_periods(P,z,s.t)
        out['algebra']+=test_basis(a,z)
        for j in range(len(P)):
            out['powergrid'].append(dict(star=name,P=P[j],stat=z.fraction[j]))
        for rank,j in enumerate(peaks):
            x=peak(a,P[j]);k=alias_family(s,P[j])
            out['peaks'].append(dict(star=name,rank=rank+1,n=len(s.t),jitter=a.jitter,scale=a.scale,nfreq=len(P),bonf_all=min(1.,5.*len(P)*x['p_fixed']),**x,**k))
        for block in (1,7,28):
            out['null']+=nulldraw(a,z,peaks,block,seed=67132+i*73+block)
        out['stress']+=stress(s,other,P,peaks,z)
        for j in peaks[:3]:
            out['proxies']+=diagnostics(s,P[j]);out['deletion']+=leaveout(s,P[j],z.phase[j]);out['subsets']+=halves(s,P[j])
        out['injections']+=injections(a,z)
        j=peaks[0];r=peak(a,P[j]);w=next(x for x in out['null']if x['star']==name and x['rank']==1 and x['days']==7)
        print(name,len(s.t),'period K mass proxy, adjusted weekly tail:',np.round([P[j],r['K'],r['msini'],w['adjusted']],5),flush=True)
        summary.append(dict(star=name,P=P[j],K=r['K'],msini=r['msini'],weekly=w['adjusted']))
    for k,entries in out.items():
        if entries:write(SP/(k+'.csv.gz'),entries)
    if summary:write(SP/'results.csv',summary)
if __name__=='__main__':run()
