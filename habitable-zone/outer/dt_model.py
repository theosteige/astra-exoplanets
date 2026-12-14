"""Discovery-only optical GLS model for one defined nuisance and target family."""
from dt_release import *
from scipy.linalg import solve_triangular
from scipy.stats import f as fisher
ARM=['DR1','HIk','HIj'];TRACK=['DR1','joint']
ZP=2458000.;YEAR=365.2568983;SID=1.0027379093;LUN=29.530588853;MASS=.24969
BANDS=(13.39100663983649,66.41210338528747)
COMMON=(15.778339674705675,57.16560605136711)
AUX={'DR1':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split(),'HIk':['SVal','cts'],'HIj':['SVal','cts']}
PIPE=['primary','raw','all','equal','zero_flag']
def mad(a):return 1.4826*np.median(abs(a-np.median(a)))
def nightly(data):
    stats=[];frames={};nightlist=[]
    for name in ARM:
        vis=name=='DR1';raw=data['carm']if vis else [z for z in data['cls']if z['Inst']==name[-1]]
        for pipe in PIPE:
            bad=Counter();obs=[]
            for v in raw:
                t=num(v['bjd'if vis else'BJD'])
                k=('rv'if pipe=='raw'else'a_rv')if vis else'RVel'
                y=num(v[k]);err=num(v[('err_'if vis else'e_')+k])
                if not np.isfinite(t+y+err)or err<=0:bad['invalid']+=1;continue
                if pipe=='zero_flag'and vis and v['spec_flag']not in ('0','0.0','False',''):bad['flag']+=1;continue
                if pipe!='all'and err>12.:bad['err']+=1;continue
                obs.append((int(t-2400000.5),t,y,max(err,.25),[num(v[z])for z in AUX[name]]))
            if len(obs)<8:
                if pipe=='primary':raise ValueError('insufficient finite data')
                continue
            y=np.array([q[2]for q in obs]);tol=max(25.,6*mad(y));med=np.median(y)
            good=[q for q in obs if abs(q[2]-med)<=tol or pipe=='all'];bad['outlier']=len(obs)-len(good)
            rows=[]
            for n in sorted({q[0]for q in good}):
                sub=[q for q in good if q[0]==n];t,y,e=np.array([q[1:4]for q in sub]).T
                w=1/e**2;w/=w.sum()
                if pipe=='equal':w[:]=1./len(w)
                value=y@w;err=np.sqrt(max(1./sum(e**-2),(y-value)**2@w*(w@w))+(.45 if vis else 1.1)**2)
                def center(a):return np.nanmedian(a)if np.isfinite(a).any()else np.nan
                v={k:center(a)for k,a in zip(AUX[name],np.array([q[4]for q in sub]).T)}
                rows.append(dict(arm=name,pipe=pipe,night=n,n=len(sub),bjd=t@w,rv=value,err=err,**{k:v.get(k,np.nan)for k in AUX['DR1']+AUX['HIj']}))
            if len(rows)<8 and pipe!='primary':continue
            t,y,e=np.array([[z[k]for z in rows]for k in ('bjd','rv','err')]);y0=np.median(y)
            stats.append(dict(arm=name,pipe=pipe,n_total=len(raw),retained=len(good),nights=len(rows),medianRV=y0,mederr=np.median(e),scatter=mad(y),rejects=json.dumps(dict(bad),sort_keys=True)))
            acts={k:np.array([z[k]for z in rows])for k in AUX[name]};nightlist+=rows
            frames[name,pipe]=NS(t=t,y=y-y0,e=e,name=name,act=acts)
    return frames,stats,nightlist
def group(d,track,pipe='primary'):
    return [d[k,pipe]for k in (ARM if track=='joint'else['DR1'])]
def cut(v,b):
    return NS(t=v.t[b],y=v.y[b],e=v.e[b],name=v.name,act={k:z[b]for k,z in v.act.items()})
def base(v,mode):
    t=v.t;q=(t-t.mean())/np.ptp(t);x=[np.ones(len(t))]
    if mode!='constant':x.append(q)
    if mode not in ['line','constant','control']:
        p={'slow':483.,'fast':451.,'cold':520.,'warm':405.}.get(mode,CYCLE)
        x.extend(wave(t,p).T)
    if mode=='ecc':x.extend(wave(t,CYCLE/2).T)
    if mode=='year':x.extend(wave(t,YEAR).T)
    if mode=='quad':x.append(q*q)
    if mode=='seasons'and v.name=='DR1':
        a=np.floor((t-ZP)/365.25)
        x.extend((a==s).astype(float)for s in np.unique(a)[1:])
    proxies={'activity':['ccf_bis','dlw','halpha','SVal'],'water':['berv','drift'],'chrom':['ccf_fwhm','nad1','nad2']}.get(mode,[])
    for k in proxies:
        a=v.act.get(k)
        if a is None or np.isfinite(a).sum()<.75*len(t)or np.nanstd(a)<1.e-10:continue
        x.append(np.nan_to_num(np.clip((a-np.nanmedian(a))/np.nanstd(a),-4,4)))
    return np.column_stack(x)
def model(arms,mode='base'):
    matrices=[];W=[];y=[];t=[];jitter=[];units=[]
    for v in arms:
        X=base(v,mode);j=1.8 if v.name=='DR1'else 3.5
        if mode=='low':j*=.5
        if mode=='adaptive':j=np.sqrt(max((.65*j)**2,mad(v.y-X@np.linalg.lstsq(X,v.y,rcond=None)[0])**2-np.median(v.e**2)))
        C=np.diag(v.e**2+j*j)
        if mode in ('red7','red30','red90'):
            C+=j**2*np.exp(-abs(v.t[:,None]-v.t[None,:])/float(mode[3:]))
        w=solve_triangular(np.linalg.cholesky(C),np.eye(len(v.t)),lower=True)
        W.append(w);matrices.append(w@X);y.extend(v.y);t.extend(v.t);jitter.append(j);units.extend([v.name]*len(v.t))
    return solve(np.asarray(t),np.asarray(y),block_diag(*W),block_diag(*matrices),mode,units,jitter)
def solve(t,y,W,X,mode,units,jitter):
    u,d,_=np.linalg.svd(X,full_matrices=False);q=u[:,d>d.max()*1.e-10]
    M=np.eye(len(t))-q@q.T;A=M@W;r=A@y;dof=len(t)-q.shape[1]
    if dof<4:raise ValueError('rank')
    return NS(t=t,y=y,W=W,X=X,M=M,A=A,r=r,dof=dof,n=len(t),mode=mode,units=units,jitter=jitter)
def add(a,basis):
    return solve(a.t,a.y,a.W,np.column_stack([a.X,a.W@basis]),a.mode,a.units,a.jitter)
def coef(a,p):
    w=a.A@wave(a.t,p)
    C=np.linalg.inv(w.T@w);b=C@w.T@a.r;amp=np.linalg.norm(b);v=b/max(amp,1.e-10)
    eps=a.r-w@b;gain=np.sum((w@b)**2);sigma=eps@eps/(a.dof-2)
    err=np.sqrt(sigma*(v@C@v));q=np.sqrt(gain/sigma);unit=K(1.,p,MASS)
    return dict(P=p,Q=q,amp=amp,error=err,msini=amp/unit,merr=err/unit,phase=np.arctan2(b[1],b[0])/(2*np.pi)%1,cos=b[0],sin=b[1],pfixed=fisher.sf(q*q/2,2,a.dof-2),white=np.sqrt(sigma))
def direction(a,pk,negative=False):
    w=wave(a.t,pk['P'])@np.array([pk['cos'],pk['sin']])/pk['amp']
    if negative:w=-w
    h=a.A@w;g=(h@a.r)/(h@h);resid=a.r-h*g
    sig=np.sqrt((resid@resid)/(a.dof-1)/(h@h))
    return g,sig,g/sig
def transfer(a,pk):
    k,se,z=direction(a,pk);rev=direction(a,pk,True)[2]
    if abs(rev+z)>1.e-8:raise ValueError('sign asymmetry')
    return dict(kdir=k,sdir=se,z=z,reversed=rev)
def frequencies(a):
    lo,hi=BANDS;spacing=(1/lo-1/hi)*12*np.ptp(a.t)
    return np.linspace(1/hi,1/lo,int(np.ceil(spacing))+1)
def grid(a,f):
    phase=2*np.pi*(a.t[:,None]-ZP)*f
    u,v=a.A@np.cos(phase),a.A@np.sin(phase)
    u/=np.linalg.norm(u,axis=0);v-=u*(u*v).sum(axis=0);v/=np.linalg.norm(v,axis=0)
    return NS(a=a,f=f,L=u.T,R=v.T)
def score(g,y=None):
    u=g.a.r if y is None else y;gain=(g.L@u)**2+(g.R@u)**2
    return np.sqrt((g.a.dof-2)*gain/np.maximum(1e-14,(u*u).sum(axis=0)-gain))
def trial(frames,k):
    a=model(group(frames,k));return grid(a,frequencies(a))
