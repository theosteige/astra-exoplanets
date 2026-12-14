"""GJ 649 only. Spectrograph offsets, giant orbit, activity and sensitivity variants."""
from gg_release import *
from gp_model import orbital
from op_model import solve,condition,coef as rawcoef,direction,unit,project,geometry,score,build,take,mad,wave,vec
from scipy.linalg import solve_triangular,block_diag
from scipy.optimize import minimize_scalar
THETA={'earlier':(604.8,2454832.,.17,-13.,10.30),'later':(600.1,2459045.4,.083,3.,9.71)}
DISPUTED=4.4762;OLD=[40.38285825357945,133.89546414926627,339.12575726325156]
TRACKS={'union':'HVKJ','precision':'HV'}
IND={'V':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split(),'H':'CaII Halpha NaI HeI'.split(),'K':['SVal','cts'],'J':['SVal','cts']}
JITTER=dict(H=1.6,V=2.,J=2.1,K=3.)
LON=dict(H=-17.88,V=-2.55,K=-155.48,J=-155.48)
def row(r,k,method):
    if k=='H':return num(r['BJD'])+2400000.,num(r['RV']),num(r['e_RV'])
    if k=='V':
        v='rv'if method=='native'else'a_rv'
        return num(r['bjd']),num(r[v]),num(r['err_'+v])
    return num(r['BJD']),num(r['RVel']),num(r['e_RVel'])
def reduce(data):
    out={};quality=[];logs=[]
    for k in 'HVKJ':
        raw=(data['gaps'if k=='H'else'vis']if k in 'HV'else [x for x in data['cls']if x['Inst']==k.lower()])
        for method in ('normal','native','loose','tight','flat'):
            valid=[];bad=Counter()
            for r in raw:
                t,y,e=row(r,k,method)
                if not np.isfinite(t+y+e)or e<=0:bad['invalid']+=1;continue
                if e>{'tight':7.,'loose':30.}.get(method,12.):bad['error']+=1;continue
                if k=='V'and method=='tight'and str(r['spec_flag'])not in ('0','0.0','False',''):bad['quality']+=1;continue
                valid.append([t,y,max(e,.15),*[num(r[z])for z in IND[k]]])
            nights=defaultdict(list)
            if valid:
                y=np.array([x[1]for x in valid]);mu=np.median(y);cap=max(35.,7.*mad(y))
                for x in valid:
                    if method!='loose'and abs(x[1]-mu)>cap:bad['tail']+=1;continue
                    nights[int(np.floor(x[0]+LON[k]/360.))].append(x)
            m=[]
            for n,group in sorted(nights.items()):
                a=np.asarray(group);w=a[:,2]**-2;w=w/w.sum()if method!='flat'else np.full(len(group),1./len(group))
                t,y=w@a[:,0],w@a[:,1]
                e=np.sqrt(max(np.sum((w*a[:,2])**2),np.sum(w*(a[:,1]-y)**2)*(w@w))+.40**2)
                z=[np.nanmedian(x)if np.isfinite(x).any()else np.nan for x in a[:,3:].T]
                if method=='normal':logs.append(dict(arm=k,local=n,n=len(group),t=t,y=y,e=e,aux=json.dumps(dict(zip(IND[k],[float(x)if np.isfinite(x)else None for x in z])),sort_keys=True)))
                m.append([t,y,e,*z])
            if len(m)<5:
                if method=='normal':raise ValueError('insufficient '+k)
                quality.append(dict(arm=k,method=method,n=len(raw),retained=sum(map(len,nights.values())),nights=len(m),mederr=np.nan,mad=np.nan,reject=json.dumps(dict(bad),sort_keys=True)));continue
            t,y,e,*z=np.asarray(m).T
            if method=='flat':e[:]=np.median(e)
            quality.append(dict(arm=k,method=method,n=len(raw),retained=sum(map(len,nights.values())),nights=len(m),mederr=float(np.median(e)),mad=mad(y),reject=json.dumps(dict(bad),sort_keys=True)))
            out[k,method]=build(k,t,y,e,dict(zip(IND[k],z)))
    return out,logs,quality
def arms(store,name,method='normal'):
    return [store[k,method]for k in TRACKS.get(name,name)if (k,method)in store]
def matrix(ls,mode):
    t=np.concatenate([v.t for v in ls]);labels=np.concatenate([np.repeat(v.k,len(v.t))for v in ls])
    x=(t-np.mean(t))/np.ptp(t);span=np.ptp(t);X=[1.*(labels==v.k)for v in ls]
    if mode!='trendless'and span>1050.:X.append(x)
    if mode in ('drift','full','quadratic'):X.extend(x**i for i in [2,3])
    if mode in ('drift','full'):X.extend(x*(labels==v.k)for v in ls)
    per={'later':600.1,'johnson':598.3}.get(mode,B)
    if mode!='omit':
        if mode in ('fixed_early','fixed_late'):X.append(orbital(t,THETA['earlier'if mode=='fixed_early'else'later']))
        elif span<.5*per:X.extend([x,x*x])
        else:
            X.extend(wave(t,per).T)
            if mode!='circular':X.extend(wave(t,per/2.).T)
            if span>=2.2*per and mode!='stationary':X.extend((wave(t,per)*x[:,None]).T)
            if mode in ('drift','full'):X.extend(wave(t,per/3.).T)
    if mode in ('activity','season','full','red30','split'):
        X.append(((labels=='H')&(t>2458460.)).astype(float))
    rot=23.8 if mode=='altrot'else ROT
    if mode!='free':
        for p in (rot,rot/2.):
            if mode in ('byarm','full','split'):
                for v in ls:
                    if len(v.t)>=20:X.extend((labels==v.k)*f for f in wave(t,p).T)
                if mode=='split':X.extend(((labels=='H')&(t>2458460.))*f for f in wave(t,p).T)
            else:X.extend(wave(t,p).T)
    if mode in ('prior','full','doubt'):X.extend(wave(t,DISPUTED).T)
    if mode in ('prior','full'):
        for p in (23.8,23.8/2.,*OLD):X.extend(wave(t,p).T)
    if mode in ('season','full'):X.extend(wave(t,YEAR).T)
    if mode in ('activity','full','red30','indicators'):
        for v in ls:
            keys=IND[v.k]if mode=='indicators'else {'V':['halpha','dlw','berv'],'H':['CaII','Halpha','NaI','HeI'],'K':['SVal'],'J':['SVal']}[v.k]
            for name in keys:
                a=vec(v.act[name])
                if a is None:continue
                z=np.zeros(len(t));z[labels==v.k]=a;X.append(z)
    return t,labels,np.column_stack(X)
def prepare(ls,mode='base'):
    t,k,X=matrix(ls,mode)
    y=np.concatenate([v.y for v in ls]);weights=[];floors=[]
    r=y-X@np.linalg.lstsq(X,y,rcond=1.e-10)[0]
    for v in ls:
        j=JITTER[v.k]
        if mode=='adaptive':j=np.sqrt(max((.5*j)**2,mad(r[k==v.k])**2-np.median(v.e**2)))
        if mode=='low':j*=.5
        floors.append(j)
        C=np.diag(v.e*v.e+j*j)
        if mode in ('red7','red30','red90','qp'):
            lag=np.abs(v.t[:,None]-v.t)
            if mode=='qp':C+=j*j*np.exp(-.5*(lag/80.)**2-1.2*np.sin(np.pi*lag/ROT)**2)
            else:C+=j*j*np.exp(-lag/float(mode[3:]))
        weights.append(solve_triangular(np.linalg.cholesky(C),np.eye(len(v.t)),lower=True))
    W=block_diag(*weights)
    return solve(t,y,W,W@X,mode,k,floors)
def coef(a,p):
    x=rawcoef(a,p);x.update(m=x['K']/unitK(p),merr=x['se']/unitK(p),m499=x['K']/unitK(p,.499))
    return x
def grid(a):
    f=np.linspace(1./PHI,1./PLO,1+int(np.ceil((1./PLO-1./PHI)*12.*np.ptp(a.t))))
    return geometry(a,f)
