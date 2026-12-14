"""Preassigned three-host RVBank and CLS discovery model. No UVES measurements."""
from uv_extract import *
from co_model import PROXY,signal,project,grid,build,REF,point,signed,medscatter,restrict
from types import SimpleNamespace
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from functools import lru_cache
YR=365.2568983
CLOCK={'u00':[7.3705,36.059,5094.105],'u02':[3.93060,9.1247,55.661],'u03':[]}
ROT={'u00':[71.99,107.3],'u02':[77.8],'u03':[86.2,371.8]}
PLUS={'u00':[7.3697,7.3709,73.2,3400.,2947.6],'u02':[3.93072,3.93099],'u03':[357.6,393.6]}
PLAN={'u00':('GJ 433 b',7.3709,2454287.,.08,-156.),'u02':('GJ 357 b',3.9306,2459272.6757,0.,0.)}
@lru_cache(None)
def star(k):
    z=next(q for q in chosen()if q['id']==k);alt=hz(num(z['radius']),num(z['mass0']),num(z['teff']))
    return dict(mass=num(z['mass']),inner=num(z['pin']),outer=num(z['pout']),inner_alt=alt[0],outer_alt=alt[-1],star=z['target_name'])
def pack(D,k,mode='main'):
    if k not in SCIENCE:raise ValueError(k)
    out=[];audit=[]
    for bank in DROW:
        select=[r for r in D[bank]if r['id']==k];hp=bank=='rvbank2'
        value='RVel'if not hp else ('RVdrsnzp'if mode=='drs'else 'DRVmlc'if mode=='native'else 'DRVmlcnzp')
        def col(key):return np.array([num(r.get(key))for r in select])
        t=col('BJD');y=col(value);err=col('e_'+value);sn=col('SNRDRS')
        era=np.where(t<FIBRE,'H03','H15')if hp else np.array(['C'+r['Inst']for r in select]);nights=t.astype(int)
        ok=np.isfinite(t+y+err)&(err>0)&(err<=12.)
        if hp:
            if mode!='relaxed':ok&=col('Flag')==0.
            ok&=~np.isfinite(sn)|(sn>=(10. if mode=='relaxed'else 20.))
        proxy=np.array([col(key)for key in PROXY]).T
        for tag in sorted(set(era)):
            m=ok&(era==tag)
            med=float(np.median(y[m]))if m.any()else 0.;d=medscatter(y[m])if m.any()else 0.
            cut=max(20.,10.*d)
            if mode!='relaxed':m&=abs(y-med)<=cut
            nights0=np.unique(nights[m]);fit=len(nights0)>=4
            floor={'H03':1.2,'H15':1.2,'Cj':1.6,'Ck':2.4}[tag]
            audit.append(dict(id=k,mode=mode,bank=bank,era=tag,rows=sum(era==tag),accepted=sum(m),nights=len(nights0),fit=int(fit),median=med,mad=d,cut=cut))
            if not fit:continue
            for night in nights0:
                g=np.flatnonzero(m&(nights==night));w=1./(err[g]**2+.25**2);v=w/w.sum();e=err[g]
                if mode=='flat':v=np.ones(len(g))/len(g)
                q=y[g]-med;rv=v@q
                unc=np.sqrt(floor**2+max(1./sum(w),np.sum(v*(q-rv)**2)*np.dot(v,v)))
                if mode=='flat':unc=floor
                act=[np.nanmedian(p)if np.isfinite(p).any()else np.nan for p in proxy[g].T]
                out.append((v@t[g],rv,unc,tag,len(g),act))
    out.sort(key=lambda x:x[0])
    if len(out)<24:raise ValueError('insufficient discovery nights')
    return SimpleNamespace(id=k,label=k,star=star(k),info=audit,pipe=mode,t=np.array([q[0]for q in out]),y=np.array([q[1]for q in out]),
            err=np.array([q[2]for q in out]),era=np.array([q[3]for q in out]),n=np.array([q[4]for q in out]),act=np.array([q[5]for q in out]))
def indicator(s,key):
    v=s.act[:,PROXY.index(key)];x=np.zeros(len(v));ok=np.zeros(len(v),bool)
    for g in np.unique(s.era):
        m=(s.era==g)&np.isfinite(v)
        if sum(m)<8 or sum(m)<.60*sum(s.era==g):continue
        d=medscatter(v[m]);d=d if d>1.e-9 else np.std(v[m])
        if not d>1.e-9:continue
        ok|=m;x[m]=np.clip((v[m]-np.median(v[m]))/d,-5.,5.)
    return x,ok
def design(s,mode='main',omit=None):
    cols=[(s.era==e)*1. for e in np.unique(s.era)]
    a=(s.t-np.mean(s.t))/YR;cols.append(a)
    if mode=='quad':cols.append(a*a)
    stamps=[w for w in CLOCK[s.id]if w!=omit]
    if mode!='pure':stamps+=ROT[s.id]
    if mode=='year':stamps+=[YR,YR/2.]
    if mode=='harmonics':stamps+=[q/2. for q in CLOCK[s.id]+ROT[s.id] if q<250.]
    for q in stamps:cols.append(signal(s.t,q))
    if mode=='activity':
        for key in ('Halpha','dLW','BERV','SVal'):
            v,ok=indicator(s,key)
            if sum(ok)>=10:cols.append(v)
    return np.column_stack(cols)
def model(s,mode='main',omit=None):
    return build(s,design(s,mode,omit))
def periods(s):
    p=s.star;f0=1./max(p['outer'],p['outer_alt']);f1=1./min(p['inner'],p['inner_alt'])
    return 1./np.linspace(f0,f1,max(320,int(np.ceil(24.*np.ptp(s.t)*(f1-f0))))+1)
def peak(a,p):
    z=grid(a,[p]);r=point(a,p)
    d=r['phase'];v=signal(a.t,p)@np.array([np.cos(d),np.sin(d)])
    k,e,t=signed(a,v)
    return dict(**r,signed_z=t,inverted_z=-t)
def sign(a,p,d):
    h=signal(a.t,p)@np.array([np.cos(d),np.sin(d)])
    k,e,t=signed(a,h);inv=signed(a,-h)[2]
    if abs(t+inv)>1.e-9:raise ValueError('sign')
    return dict(K=k,se=e,z=t,inverse=inv)
def signature(k,t):
    name,p,epoch,e,w=PLAN[k];m=2*np.pi*(t-epoch)/p
    if k=='u02':return -np.sin(m)
    x=m.copy();w=np.deg2rad(w)
    for _ in range(8):x-=(x-e*np.sin(x)-m)/(1.-e*np.cos(x))
    v=np.arctan2(np.sqrt(1.-e*e)*np.sin(x),np.cos(x)-e)
    return np.cos(w+v)+e*np.cos(w)
def aliases(s,p):
    span=np.ptp(s.t);a=[];ids=s.id
    for tag,data in [('planet',CLOCK[ids]),('activity',ROT[ids]),('other',PLUS[ids]),('window',[YR,YR/2,29.53059,27.32166])]:
        for v in data:
            for n in ([.5,1.,2.,3.,4.]if tag!='window'else[1.]):
                for year in range(-2,3):
                    for day in [-1.,0.,1.]:
                        f=abs(n/v+year/YR+day/.9972696)
                        if f<1.e-7:continue
                        df=abs(1./p-f)
                        tol=max(1.2/span,.002*f)
                        if tag=='activity'and day==year==0:tol=max(tol,.08*f)
                        a.append((df/tol,df*span,tag,v,n,year,day,1./f))
    val,cyc,tag,base,n,year,day,per=min(a)
    return dict(alias_class=tag,alias_base=base,harm=n,annual=year,daily=day,alias_p=per,cycles=cyc,widths=val,veto=int(val<1.))
def instfit(s,p,phase):
    # Shared ephemeris and common known clocks, separate zero points. Fit two quadratures for each instrument.
    a=model(s);H=signal(s.t,p);hp=np.char.startswith(s.era,'H')
    joint=project(a,np.c_[H*hp[:,None],H*(~hp)[:,None]])
    rank=np.linalg.matrix_rank(joint);counts=[sum(hp),sum(~hp)]
    if min(counts)<8 or rank<4:
        return [dict(id=s.id,P=p,instrument=title,n=counts[i],amp=np.nan,phase=np.nan,shift_cycles=np.nan,projected=np.nan,
            se=np.nan,positive_z=np.nan,inverse_z=np.nan,difference_chi2=np.nan,difference_p=np.nan)for i,title in enumerate(('HARPS','HIRES'))]
    theta=np.linalg.lstsq(joint,a.r,rcond=None)[0].reshape(2,2)
    residual=a.r-joint@theta.ravel();sc=max(1.,np.dot(residual,residual)/(a.dof-4))
    cov=np.linalg.inv(joint.T@joint)*sc
    C=np.c_[np.eye(2),-np.eye(2)];delta=C@theta.ravel()
    chisq=float(delta@np.linalg.solve(C@cov@C.T,delta))
    u=np.array([np.cos(phase),np.sin(phase)]);ans=[]
    for i,title in enumerate(('HARPS','HIRES')):
        w=theta[i];sig=np.sqrt(u@cov[2*i:2*i+2,2*i:2*i+2]@u)
        d=np.arctan2(w[1],w[0]);shift=((d-phase)/(2*np.pi)+.5)%1.-.5
        ans.append(dict(id=s.id,P=p,instrument=title,n=counts[i],amp=np.linalg.norm(w),phase=d,shift_cycles=shift,projected=w@u,
            se=sig,positive_z=(w@u)/sig,inverse_z=-(w@u)/sig,difference_chi2=chisq,difference_p=chi2.sf(chisq,2)))
    return ans
