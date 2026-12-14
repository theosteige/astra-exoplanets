"""Discovery GLS with a common reflex vector, independent spectrograph nuisance terms and robust night bins."""
from op_release import *
from types import SimpleNamespace as NS
from scipy.stats import f as fisher,theilslopes
from scipy.linalg import block_diag,solve_triangular
EPOCH=2459000.;MASS=.3899;Y=365.2568983;B=12.9394;C=2946.;P3=215.;ROT=56.15
ZP={'S':1.6,'J':2.1,'A':2.2,'N':.75,'V':1.4}
IND={'S':['zpoint','FWHM','BIS','IHa','logRHK'],'J':['SVal','cts'],'A':['SVal','cts'],'N':['ccflines','driftval','airmass','diff','extsnr'],'V':['dlw','ccf_fwhm','ccf_bis','halpha','berv','nad1','nad2','drift']}
TRACKS={'union':'SJAVN','additional':'SJA'}
BAND=(25.770384450860426,105.98154623894898)
COMMON=(25.78650854,103.13287304)
def K(m,p):return .08946*m*(p/Y)**(-1./3.)*MASS**(-2./3.)
def mad(x):return 1.4826*np.median(np.abs(x-np.median(x)))
def wave(t,p):
    a=(t-EPOCH)*(2.*np.pi/p);return np.c_[np.cos(a),np.sin(a)]
def load(code,second):
    q=authorized(code,second)
    data={}
    for t in q['new_D']:
        proof(t,code,second);data[t['id']]=read(OBS/(t['id']+'.csv.gz'))
    if len(q['reserve_only'])!=70:raise ValueError('ND allocation')
    # Only GJ 411's closed-discovery adapter records. No access to genuine held-out observations.
    use=[x for x in read(REUSE)if x['star']=='GJ 411'and x['mode']=='primary']
    for i,n in [('N',30),('V',252)]:
        spent={night(float(x['jd']),i).item()for x in prior()if x['role']=='D'and x['inst']==i}
        rows=[x for x in use if x['inst']==i]
        if len(rows)!=n or len(set(night(num(x['bjd']),i).item()for x in rows)&spent)!=n:raise ValueError('ND role')
    data['spent']=use
    return data
def build(k,t,y,e,v):
    return NS(k=k,t=np.array(t),y=np.array(y)-np.median(y),e=np.array(e),act={a:np.array(b)for a,b in v.items()})
def take(a,mask):
    return build(a.k,a.t[mask],a.y[mask],a.e[mask],{k:v[mask]for k,v in a.act.items()})
def reduce(data):
    store={};logs=[];quals=[]
    for k in 'SJAVN':
        if k in 'VN':raw=[x for x in data['spent']if x['inst']==k]
        elif k=='S':raw=data['sophie']
        else:raw=[x for x in data['cls']if x['Inst']=={'J':'j','A':'apf'}[k]]
        for method in ['normal','equal','loose','tight','flat']:
            bynight=defaultdict(list);items=[];bad=Counter()
            for x in raw:
                if k in 'VN':t,y,e=[num(x[z])for z in ['bjd','rv','err']]
                elif k=='S':t=num(x['BJD']);y=1000*num(x['RV']);e=1000*num(x['e_RV'])
                else:t=num(x['BJD']);y=num(x['RVel']);e=num(x['e_RVel'])
                act=[num(x[z])for z in IND[k]]
                if not np.isfinite(y+t+e)or e<=0 or (k=='S'and not np.isfinite(act[0])):bad['invalid']+=1;continue
                if k not in 'VN'and e>{'loose':30.,'tight':6.}.get(method,12.):bad['sigma']+=1;continue
                items.append([t,y,max(e,.15),*act])
            if not items:raise ValueError('no valid data '+k)
            a=np.asarray(items);t=a[:,0];x=(t-t.mean())/Y
            y=a[:,1].copy()
            if k=='S':y-=a[:,3]
            y-=theilslopes(y,x).slope*x
            lim=max(15.,6.*mad(y))if method!='tight'else max(9.,4.*mad(y))
            for row,h in zip(a,y):
                if k not in 'VN'and method!='loose'and abs(h-np.median(y))>lim:bad['tail']+=1;continue
                bynight[night(row[0],k).item()].append(row)
            m=[]
            for n,q in sorted(bynight.items()):
                h=np.asarray(q);w=h[:,2]**-2;w=w/w.sum()if method!='equal'else np.full(len(q),1./len(q))
                mean=w@h[:,1];tn=w@h[:,0]
                if k in 'VN':e=h[0,2];assert len(q)==1
                else:
                    e=np.sqrt(max(np.sum((w*h[:,2])**2),np.sum(w*(h[:,1]-mean)**2)*(w@w))+.50**2)
                values=[np.nanmedian(v)if np.isfinite(v).any()else np.nan for v in h[:,3:].T]
                if method=='normal':logs.append(dict(inst=k,night=n,n=len(q),t=tn,y=mean,e=e,aux=json.dumps(dict(zip(IND[k],[float(v)if np.isfinite(v)else None for v in values])),sort_keys=True)))
                m.append([tn,mean,e,*values])
            if len(m)<20:raise ValueError('too few '+k)
            t,y,e,*z=np.array(m).T
            if method=='flat':e[:]=np.median(e)
            quals.append(dict(inst=k,method=method,n=len(raw),retained=sum(map(len,bynight.values())),nights=len(t),median_error=float(np.median(e)),reject=json.dumps(dict(bad),sort_keys=True)))
            store[k,method]=build(k,t,y,e,dict(zip(IND[k],z)))
    return store,logs,quals
def arms(store,key,method='normal'):
    return [store[k,method]for k in TRACKS.get(key,key)]
def vec(a):
    if np.isfinite(a).sum()<.65*len(a)or np.nanstd(a)<1.e-9:return None
    u=a-np.nanmedian(a)
    return np.nan_to_num(np.clip(u/max(mad(a[np.isfinite(a)]),.1*np.nanstd(a)),-5.,5.))
def base(v,mode):
    t=v.t;x=(t-t.mean())/np.ptp(t);z=[np.ones_like(t),x]
    clocks=[B,ROT,ROT/2.]
    if len(t)>55:clocks+=[C,P3]
    if mode=='b':clocks.remove(B)
    if mode=='free':clocks=[B]
    if mode=='rot48':clocks=[48.,24.,B]+([C,P3]if len(t)>55 else[])
    if mode=='rot55':clocks=[55.32,27.66,B]+([C,P3]if len(t)>55 else[])
    if mode=='alternative':clocks=[12.9381,55.32,27.66]+([2801.,215.0]if len(t)>55 else[])
    if mode in ('rich','red30','harmonics')and len(t)>55:clocks.extend([C/2.,B/2.,P3/2.,9.869,48.,Y])
    if mode in ('rich','quadratic','red30'):z.append(x*x)
    if mode=='seasonal':
        clocks.append(Y)
        if len(t)>55:
            s=np.floor((t-2457450.)/Y)
            for yr in sorted(set(s)):
                if np.sum(s==yr)>=12:z.append((s==yr).astype(float))
    for p in clocks:z.extend(wave(t,p).T)
    names=[]
    if v.k=='S'and mode not in ('omit','fixed'):names.append('zpoint')
    if mode in ('activity','rich','red30'):
        names+=IND[v.k][1:]if v.k=='S'else IND[v.k]
    for name in names:
        w=vec(v.act[name])
        if w is not None:z.append(w)
    return np.column_stack(z)
def prepare(ls,mode='base'):
    ws=[];x=[];t=[];y=[];labels=[];jitters=[]
    for v in ls:
        H=base(v,mode);t.extend(v.t);w=v.y.copy()
        if v.k=='S'and mode=='fixed':w-=v.act['zpoint']-np.median(v.act['zpoint'])
        y.extend(w);labels.extend([v.k]*len(w));j=ZP[v.k]
        if mode=='low':j*=.5
        if mode=='adaptive':j=np.sqrt(max((.6*j)**2,mad(w-H@np.linalg.lstsq(H,w,rcond=1.e-10)[0])**2-np.median(v.e**2)))
        C0=np.diag(v.e**2+j*j);jitters.append(j)
        if mode in ('red7','red30','red90','qp'):
            dt=abs(v.t[:,None]-v.t[None,:])
            if mode=='qp':C0+=j*j*np.exp(-.5*(dt/120.)**2-.8*np.sin(np.pi*dt/ROT)**2)
            else:C0+=j*j*np.exp(-dt/float(mode[3:]))
        W=solve_triangular(np.linalg.cholesky(C0),np.eye(len(w)),lower=True)
        x.append(W@H);ws.append(W)
    return solve(np.array(t),np.array(y),block_diag(*ws),block_diag(*x),mode,np.asarray(labels),jitters)
def solve(t,y,W,X,mode,unit,jitters):
    u,d,_=np.linalg.svd(X,full_matrices=False);q=u[:,d>d.max()*1.e-10]
    M=np.eye(len(t))-q@q.T;A=M@W;r=A@y;nu=len(t)-q.shape[1]
    if nu<5:raise ValueError('rank')
    return NS(t=t,y=y,W=W,X=X,mode=mode,unit=unit,j=jitters,q=q,M=M,A=A,r=r,nu=nu,n=len(t))
def condition(a,H):return solve(a.t,a.y,a.W,np.column_stack([a.X,a.W@H]),a.mode,a.unit,a.j)
def coef(a,p):
    z=a.A@wave(a.t,p);G=z.T@z
    inv=np.linalg.pinv(G,rcond=1.e-10);b=inv@z.T@a.r;norm=np.linalg.norm(b);u=b/max(norm,1.e-12)
    x=z@b;gain=x@x;s2=(a.r-x)@(a.r-x)/(a.nu-2);se=np.sqrt(max(0.,s2*(u@inv@u)));q=np.sqrt(gain/s2)
    return dict(P=p,Q=q,K=norm,se=se,m=norm/K(1.,p),merr=se/K(1.,p),phase=np.arctan2(b[1],b[0])/(2.*np.pi)%1.,cos=b[0],sin=b[1],fixed=fisher.sf(q*q/2,2,a.nu-2),noise=np.sqrt(s2))
def direction(a,p,u):
    w=a.A@(wave(a.t,p)@u);k=w@a.r/(w@w);e=np.sqrt((a.r-k*w)@(a.r-k*w)/((a.nu-1)*(w@w)))
    return k,e,k/e
def unit(pk):return np.array([pk['cos'],pk['sin']])/max(pk['K'],1.e-12)
def project(a,pk):
    u=unit(pk);k,e,z=direction(a,pk['P'],u);neg=direction(a,pk['P'],-u)[2]
    if abs(z+neg)>1.e-8:raise ValueError('sign')
    return dict(k=k,e=e,z=z,reverse=neg)
def geometry(a,f):
    angle=2.*np.pi*(a.t[:,None]-EPOCH)*f
    x=a.A@np.cos(angle);y=a.A@np.sin(angle);x/=np.linalg.norm(x,axis=0)
    y-=x*np.sum(y*x,axis=0);y/=np.linalg.norm(y,axis=0)
    return NS(a=a,f=f,L=x.T,R=y.T)
def grid(a):
    f=np.linspace(1./BAND[1],1./BAND[0],1+int(np.ceil((1./BAND[0]-1./BAND[1])*12.*np.ptp(a.t))))
    return geometry(a,f)
def score(g,z=None):
    a=g.a;r=a.r if z is None else z
    gain=(g.L@r)**2+(g.R@r)**2
    return np.sqrt((a.nu-2.)*gain/np.maximum(1.e-12,np.sum(r*r,axis=0)-gain))
