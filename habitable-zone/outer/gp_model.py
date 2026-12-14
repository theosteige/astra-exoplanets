"""Five-arm GJ 849 discovery model. Only previously allocated exact D measurements."""
from gp_release import *
from gp_power import amp,PLO,PHI
from op_model import NS,solve,condition,coef as rawcoef,direction,unit,project,geometry,score,build,take,mad,wave,vec,EPOCH,Y
from scipy.linalg import solve_triangular,block_diag
ROT=40.45
ACTIVE=(39.767065,30.5554683,35.46572651)
PRIORS={'archive':[(1940.,2453873.,.050,23.,23.210),(5750.,2458970.,.099,-36.,19.640)],
        'paper':[(1925.31,2453906.,.029,111.,24.850),(5990.,2453120.,.092,143.,18.810)]}
# t0 in these NEA solutions is the epoch at inferior conjunction, not time of periastron.
IND={'V':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split(),
     **{k:'SVal cts'.split()for k in 'KJ'},
     **{k:'CRX dLW Halpha NaD1 NaD2 FWHMDRS Contrast BIS SNRDRS BERV NZPmlc RHKp'.split()for k in 'HQ'}}
JITTER=dict(H=1.6,Q=1.5,K=3.,J=2.1,V=1.9)
TRACKS={'union':'HQVKJ','precision':'HQV'}
def orbital(t,term):
    P,Tc,e,omega,K=term;w=np.deg2rad(omega)
    u=(np.pi/2.-w)
    E0=2.*np.arctan2(np.sqrt(1.-e)*np.sin(u/2.),np.sqrt(1.+e)*np.cos(u/2.))
    M=E0-e*np.sin(E0)+2.*np.pi*(np.asarray(t)-Tc)/P
    E=M.copy()
    for _ in range(9):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    nu=2.*np.arctan2(np.sqrt(1.+e)*np.sin(E/2.),np.sqrt(1.-e)*np.cos(E/2.))
    return np.cos(nu+w)+e*np.cos(w)
def row(x,k,pipe):
    if k=='V':
        key='rv'if pipe=='native'else'a_rv'
        return num(x['bjd']),num(x[key]),num(x['err_'+key])
    key='RVel'if k in 'KJ'else {'native':'DRVmlc','drs':'RVdrsnzp'}.get(pipe,'DRVmlcnzp')
    return num(x['BJD']),num(x[key]),num(x['e_'+key])
def reduce(data):
    out={};quality=[];logs=[]
    for k in 'HQVKJ':
        if k in 'KJ':raw=[x for x in data['CLS']if x['Inst']==k.lower()]
        elif k=='V':raw=data['VIS']
        else:raw=[x for x in data['Bank']if (num(x['BJD'])>=2457173.)==(k=='Q')]
        for pipe in ('normal','native','drs','tight','loose','flat'):
            valid=[];bad=Counter()
            for r in raw:
                t,y,e=row(r,k,pipe)
                if not np.isfinite(t+y+e)or e<=0:bad['invalid']+=1;continue
                if e>{'tight':7.,'loose':30.}.get(pipe,12.):bad['error']+=1;continue
                if k in 'HQ'and pipe!='loose'and (num(r['Flag'])!=0. or num(r['SNRDRS'],99.)<(25. if pipe=='tight'else 12.)):bad['quality']+=1;continue
                if k=='V'and pipe=='tight'and str(r['spec_flag'])not in ('0','0.0','False',''):bad['quality']+=1;continue
                valid.append([t,y,max(e,.15),*[num(r[z])for z in IND[k]]])
            nights=defaultdict(list)
            if valid:
                y=np.array([x[1]for x in valid]);mu=np.median(y);cap=max(100.,9.*mad(y))
                for r in valid:
                    if pipe!='loose'and abs(r[1]-mu)>cap:bad['tail']+=1;continue
                    nights[int(night(r[0],k))].append(r)
            m=[]
            for n,grp in sorted(nights.items()):
                a=np.asarray(grp);w=a[:,2]**-2;w=w/w.sum()if pipe!='flat'else np.full(len(grp),1./len(grp))
                t,y=w@a[:,0],w@a[:,1]
                e=np.sqrt(max(np.sum((w*a[:,2])**2),np.sum(w*(a[:,1]-y)**2)*(w@w))+.4**2)
                z=[np.nanmedian(x)if np.isfinite(x).any()else np.nan for x in a[:,3:].T]
                if pipe=='normal':logs.append(dict(arm=k,night=n,n=len(grp),t=t,y=y,e=e,aux=json.dumps(dict(zip(IND[k],[float(x)if np.isfinite(x)else None for x in z])),sort_keys=True)))
                m.append([t,y,e,*z])
            if len(m)<10:
                if pipe=='normal':raise ValueError('insufficient '+k)
                quality.append(dict(arm=k,pipe=pipe,n=len(raw),retained=sum(map(len,nights.values())),nights=len(m),mederr=np.nan,mad=np.nan,reject=json.dumps(dict(bad),sort_keys=True)));continue
            t,y,e,*z=np.asarray(m).T
            if pipe=='flat':e[:]=np.median(e)
            quality.append(dict(arm=k,pipe=pipe,n=len(raw),retained=sum(map(len,nights.values())),nights=len(m),mederr=float(np.median(e)),mad=mad(y),reject=json.dumps(dict(bad),sort_keys=True)))
            out[k,pipe]=build(k,t,y,e,dict(zip(IND[k],z)))
    return out,logs,quality
def arms(store,track,pipe='normal'):
    return [store[k,pipe]for k in TRACKS.get(track,track)if (k,pipe)in store]
def matrix(ls,mode):
    t=np.concatenate([v.t for v in ls]);labels=np.concatenate([np.repeat(v.k,len(v.t))for v in ls])
    x=(t-np.mean(t))/np.ptp(t);span=np.ptp(t)
    X=[(labels==v.k)*1. for v in ls]
    P=PRIORS['paper'if mode in ('published','published_free')else 'archive']
    if mode!='trendless':X.append(x)
    if mode in ('drift','activity','full','secular'):X.extend(x**i for i in [2,3])
    if mode in ('drift','full','secular'):
        X.extend(x*(labels==v.k)for v in ls)
    for i,term in enumerate(P):
        if mode=='skip'+str(i):continue
        p=term[0]
        if mode in ('published','conjunction'):X.append(orbital(t,term));continue
        if span<.5*p:
            X.extend((x**2,x**3));continue
        X.extend(wave(t,p).T);X.extend(wave(t,p/2.).T)
        if mode!='stationary':X.extend((wave(t,p)*x[:,None]).T)
        if mode in ('full','secular'):X.extend(wave(t,p/3.).T)
    rot=ACTIVE[0]if mode=='altrot'else ROT
    if mode!='free':
        for p in (rot,rot/2.):
            if mode in ('byarm','full'):X.extend((labels==v.k)*f for v in ls for f in wave(t,p).T)
            else:X.extend(wave(t,p).T)
    if mode in ('prior','full'):
        for p in ACTIVE:X.extend(wave(t,p).T)
    if mode in ('season','full'):
        X.extend(wave(t,Y).T)
        q=np.floor((t-2457500.)/Y)
        for n in sorted(set(q)):
            if np.sum(q==n)>=8:X.append((q==n)*1.)
    if mode in ('activity','full','red30'):
        for v in ls:
            keys={'V':['halpha','dlw','berv'],'H':['Halpha','dLW','BIS','BERV'],'Q':['Halpha','dLW','BIS','BERV'],'K':['SVal'],'J':['SVal']}[v.k]
            for name in keys:
                a=vec(v.act[name])
                if a is None:continue
                z=np.zeros(len(t));z[labels==v.k]=a;X.append(z)
    return t,labels,np.column_stack(X)
def prepare(ls,mode='base'):
    t,k,X=matrix(ls,mode);weights=[];floors=[];y=np.concatenate([v.y for v in ls])
    r=y-X@np.linalg.lstsq(X,y,rcond=1.e-10)[0]
    for v in ls:
        j=JITTER[v.k]
        if mode=='adaptive':j=np.sqrt(max((.5*j)**2,mad(r[k==v.k])**2-np.median(v.e**2)))
        if mode=='low':j*=.5
        floors.append(j)
        C=np.diag(v.e*v.e+j*j)
        if mode in ('red7','red30','red90','qp'):
            lag=np.abs(v.t[:,None]-v.t)
            if mode=='qp':C+=j*j*np.exp(-.5*(lag/100.)**2-.9*np.sin(np.pi*lag/ROT)**2)
            else:C+=j*j*np.exp(-lag/float(mode[3:]))
        weights.append(solve_triangular(np.linalg.cholesky(C),np.eye(len(v.t)),lower=True))
    W=block_diag(*weights)
    return solve(t,y,W,W@X,mode,k,floors)
def coef(a,p):
    row=rawcoef(a,p)
    row.update(m=row['K']/amp(p,1.),merr=row['se']/amp(p,1.),m45=row['K']/amp(p,1.,.45))
    return row
def grid(a):
    f=np.linspace(1./PHI,1./PLO,1+int(np.ceil((1./PLO-1./PHI)*12.*np.ptp(a.t))))
    return geometry(a,f)

