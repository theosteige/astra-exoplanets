"""Two separate star models on discovery nights only. Controls use the literature clocks."""
from ro_release import *
from gp_model import orbital
from op_model import NS,solve,condition,coef as rawcoef,direction,unit,project,geometry,score,build,take,mad,wave,vec,EPOCH
from scipy.optimize import minimize_scalar
from scipy.linalg import solve_triangular,block_diag
HD={'b':(6.49164,2460624.06,0.,0.,2.14),'c':(16.8124,2460614.69,0.,0.,2.84),'d':(61.376,2460614.69,0.,0.,1.28)}
GJ={'b':(3771.,2456177.,.227,-76.2,42.60),'c':(241.8,2458478.80,0.,0.,2.95)}
PLANETS={'HD':HD,'GJ':GJ}
ROT={'HD':36.05,'GJ':37.5}
INDEX={'HD':'FWHM BISspan Contrast SMW Ha Na Ca RHK BERV SNCaII'.split(),'GJ':'CaII Halpha NaI HeI'.split()}
ARM={'A':'HARPS03_3.2.5','B':'HARPS15_3.2.5','G':'GJ328'}
JIT={'A':1.5,'B':1.35,'G':1.7}
def label(k):return 'GJ'if k=='G'else'HD'
def reduce(data):
    store={};log=[];qa=[]
    for k,inst in ARM.items():
        h=label(k)
        rows=[r for r in data[h]if r.get('Inst',r.get('Target'))==inst]
        if len(rows)!={'A':124,'B':67,'G':97}[k]:raise ValueError('count')
        for mode in ('normal','tight','loose','equal'):
            drop=Counter();x=[]
            for r in rows:
                t=num(r['BJD'])+2400000.;y=num(r['RV']);e=num(r['e_RV'])
                if not np.isfinite(t+y+e)or e<=0.:drop['bad']+=1;continue
                if e>{'loose':25.,'tight':4.}.get(mode,9.):drop['error']+=1;continue
                x.append([t,y,max(e,.10),*[num(r[q])for q in INDEX[h]]])
            if len(x)<25:raise ValueError('quality '+k)
            x=np.array(sorted(x));v=x[:,1];s=max(7.*mad(v),32.)
            if mode!='loose':
                keep=np.abs(v-np.median(v))<=s
                drop['outlier']+=int(np.sum(~keep));x=x[keep]
            t,y,e,*indices=x.T;obs=np.array([local_night(q,k=='G')for q in t])
            if len(set(obs))!=len(t):raise ValueError('night')
            if mode=='normal':
                for i,n in enumerate(obs):
                    log.append(dict(host=h,arm=k,night=int(n),t=t[i],rv=y[i],err=e[i],aux=json.dumps(dict(zip(INDEX[h],[float(a[i])if np.isfinite(a[i])else None for a in indices])),sort_keys=True)))
            qa.append(dict(arm=k,mode=mode,n=len(rows),nights=len(t),mad=mad(y),error=np.median(e),rejected=json.dumps(dict(drop),sort_keys=True)))
            if mode=='equal':e=np.full_like(e,np.median(e))
            store[k,mode]=build(k,t,y,e,dict(zip(INDEX[h],indices)))
    return store,log,qa
def listarms(store,h,mode='normal'):
    return [store[k,mode]for k in ('AB' if h=='HD'else 'G')]
def selected(ls,choice):
    return [take(v,mask)for v,mask in zip(ls,choice)if np.count_nonzero(mask)>=12]
def features(h,ls,mode='base',omit=''):
    t=np.concatenate([v.t for v in ls]);k=np.concatenate([np.repeat(v.k,len(v.t))for v in ls])
    X=[(k==v.k).astype(float)for v in ls];x=(t-t.mean())/np.ptp(t)
    alt=mode=='old';drift=mode in ('hard','drift','drift2','activity','annual')
    if h=='HD':
        if mode!='trendless':X.append(x)
        if mode in ('hard','drift','drift2'):X.extend([x*x,x**3])
        if mode=='drift2':X.extend(x*(k==v.k)for v in ls)
        if mode!='no_cycle':X.extend(wave(t,2432. if mode!='cycle'else 2496.).T)
        for name,orbit in HD.items():
            if name==omit:continue
            p={'b':6.4898,'c':16.8191,'d':61.376}[name]if alt else orbit[0]
            X.extend(wave(t,p).T)
            if mode in ('hard','eccentric'):X.extend(wave(t,p/2.).T)
            if mode=='frequency':X.extend((wave(t,p)*x[:,None]).T)
    else:
        if omit!='b':
            if mode in ('physical','physical_slope','hard'):
                X.append(orbital(t,GJ['b']))
                if mode!='physical':X.append(x)
            elif mode=='long':
                X.extend(wave(t,3771.).T);X.extend(wave(t,3771./2.).T)
            else:
                X.extend([x,x*x])
                if mode!='quadratic':X.append(x**3)
                if mode in ('drift','drift2'):X.append(x**4)
        if omit!='c':
            p=243.1 if alt else 241.8
            X.extend(wave(t,p).T)
            if mode in ('hard','eccentric','drift2'):X.extend(wave(t,p/2.).T)
            if mode=='frequency':X.extend((wave(t,p)*x[:,None]).T)
    rot={'slow':{'HD':37.4,'GJ':40.},'fast':{'HD':35.,'GJ':35.},'old':{'HD':35.75461851,'GJ':36.}}.get(mode,ROT)[h]
    if mode!='no_rot':
        for p in (rot,rot/2.):
            if mode=='splitrot'and len(ls)>1:
                for v in ls:X.extend((k==v.k)*g for g in wave(t,p).T)
            else:X.extend(wave(t,p).T)
    if mode in ('activity','annual','hard'):X.extend(wave(t,Y).T)
    if mode in ('cycle','hard')and h=='GJ':X.extend(wave(t,2020.).T)
    if mode in ('prior','hard')and h=='HD':
        for p in [35.75461851,42.87926489,22.02433069,25.04120151]:X.extend(wave(t,p).T)
    if mode=='tworot'and h=='GJ':
        for p in (35.,40.):X.extend(wave(t,p).T)
    if mode in ('proxy','activity','all_indices','hard'):
        fields=INDEX[h]if mode=='all_indices'else {'HD':['SMW','BISspan','FWHM','BERV'],'GJ':['CaII','Halpha','NaI','HeI']}[h]
        for v in ls:
            for field in fields:
                a=vec(v.act[field])
                if a is not None:
                    b=np.zeros(len(t));b[k==v.k]=a;X.append(b)
    return t,k,np.column_stack(X)
def prepare(h,ls,mode='base',omit=''):
    t,k,X=features(h,ls,mode,omit);y=np.concatenate([v.y for v in ls])
    resid=y-X@np.linalg.lstsq(X,y,rcond=1.e-10)[0];W=[];floor=[]
    for v in ls:
        j=JIT[v.k]
        if mode=='low':j*=.5
        if mode=='adaptive':j=np.sqrt(max((.5*j)**2,mad(resid[k==v.k])**2-np.median(v.e**2)))
        floor.append(j);C=np.diag(v.e**2+j*j+.25**2)
        if mode in ('red7','red30','red90','qp'):
            gap=abs(v.t[:,None]-v.t)
            if mode=='qp':C+=j*j*np.exp(-.5*(gap/90.)**2-1.3*np.sin(np.pi*gap/ROT[h])**2)
            else:C+=j*j*np.exp(-gap/float(mode[3:]))
        W.append(solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True))
    W=block_diag(*W);r=solve(t,y,W,W@X,mode,k,floor);r.host=h
    return r
def coef(a,p):
    r=rawcoef(a,p);k=amplitude(a.host,p)
    r.update(m=r['K']/k,merr=r['se']/k)
    return r
def grid(a):
    start,stop=INTERVAL[a.host]
    return geometry(a,np.linspace(1./stop,1./start,1+int(np.ceil(14.*np.ptp(a.t)*(1./start-1./stop)))))
def aligned(a,w):
    x=a.A@w;k=x@a.r/(x@x);e=np.linalg.norm(a.r-x*k)/np.sqrt((a.nu-1)*(x@x));z=k/e
    minus=(-x)@a.r/((x@x)*e)
    if abs(z+minus)>1.e-7:raise ValueError('reverse')
    return dict(k=k,error=e,z=z,reverse=minus)
def controls(store):
    out=[]
    for h,planets in PLANETS.items():
        ls=listarms(store,h)
        for name,orbit in planets.items():
            cases=[('all',ls)]
            if h=='HD':cases.extend([(v.k,[v])for v in ls])
            for tag,subset in cases:
                a=prepare(h,subset,omit=name)
                obs=aligned(a,orbital(a.t,orbit))
                pk=coef(a,orbit[0]);xf=np.nan;xn=np.nan
                if tag in ('A','B'):
                    alt=prepare(h,[v for v in ls if v.k!=tag],omit=name)
                    other=coef(alt,orbit[0]);x=project(a,other);xf=x['z'];xn=x['reverse']
                out.append(dict(host=h,planet=name,tag=tag,n=a.n,period=orbit[0],Klit=orbit[-1],freeQ=pk['Q'],freeK=pk['K'],signed_ratio=obs['k']/orbit[-1],other_era_z=xf,other_era_reverse=xn,**obs))
    ok={}
    for h in PLANETS:
        base={r['planet']:r for r in out if r['host']==h and r['tag']=='all'}
        b=base['b'];c=base['c']
        good_b=b['z']>=4. and b['reverse']<=-4. and .35<b['signed_ratio']<1.8
        if h=='HD':
            transfer=[r for r in out if r['host']==h and r['tag']in ('A','B')and r['planet']in ('b','c')]
            ok[h]=good_b and c['freeQ']>=4. and min(r['other_era_z']for r in transfer)>=1.5 and base['d']['freeQ']>=2.
        else:ok[h]=good_b and c['z']>=2.5 and c['reverse']<=-2.5 and .25<c['signed_ratio']<2.
    return out,ok
