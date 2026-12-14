"""XR weighted nightly models. Discovery only, including activity and cycle alternatives."""
from xr_release import *
from op_model import NS,solve,coef as rawcoef,direction,unit,project,geometry,score,build,take,mad,wave,vec,EPOCH
from ro_model import aligned
from gp_model import orbital
from scipy.optimize import minimize_scalar
from scipy.linalg import solve_triangular
ARM={'164':'KJA','994':'KJH'}
JIT={'K':2.8,'J':1.65,'A':2.05,'H':1.35}
IND={k:['SVal','cts']for k in 'KJA'};IND['H']=HARPS[3:]
# These epochs in the Rosenthal solution are inferior conjunctions.
PLANETS={'164':{'b':(1198.5,2456743.,.065,60.,6.98),'c':(75.817,2455221.1,.096,2.,2.31),'d':(12.4584,2455198.58,.18,-11.,1.42),'e':(41.763,2455256.6,.086,-17.1887,2.06)},
         '994':{'b':(17.0495,2454297.94,.085,35.,7.42),'c':(95.233,None,.063,137.5,2.79)}}
ROT={'164':42.30,'994':43.65}
BANDS=domains()
def amp(h,p):return .08946*(Y/p)**(1./3.)*BANDS[h][2]**(-2./3.)
def parse(r,k):
    if k=='H':
        t=num(r['drs_bjd']);y=1000.*num(r['drs_ccf_rvc']);w=[abs(1000.*num(r['drs_ccf_noise'])),abs(num(r['drs_dvrms']))]
        e=max([x for x in w if np.isfinite(x)and x>0.]or[np.nan])
    else:t,y,e=[num(r[q])for q in ('BJD','RVel','e_RVel')]
    return t,y,e,[num(r[q])for q in IND[k]]
def reduce(data):
    store={};log=[];quality=[]
    for h in ARM:
        for k in ARM[h]:
            raw=data['harps']if k=='H'else[x for x in data['cls'+h]if x['Inst']=={'J':'j','K':'k','A':'apf'}[k]]
            for mode in ('normal','loose','tight','equal','median'):
                bynight=defaultdict(list);values=[];drops=Counter()
                for r in raw:
                    t,y,e,act=parse(r,k)
                    if not np.isfinite(t+y+e)or e<=0. or abs(y)>4.e5:drops['bad']+=1;continue
                    if e>{'tight':5.,'loose':28.}.get(mode,12.):drops['error']+=1;continue
                    values.append([t,y,max(.1,e),*act])
                if len(values)<18:raise ValueError('too few products '+h+k)
                a=np.array(values);loc=np.median(a[:,1]);s=mad(a[:,1])
                cap= max(22.,4.5*s)if mode=='tight'else max(35.,7.*s)
                for row in values:
                    if mode!='loose'and abs(row[1]-loc)>cap:drops['excursion']+=1;continue
                    bynight[night(row[0],k)].append(row)
                out=[]
                for n in sorted(bynight):
                    x=np.array(bynight[n]);w=1./x[:,2]**2
                    def avg(d):
                        keep=np.isfinite(d)
                        if not np.any(keep):return np.nan
                        if mode=='median':return float(np.median(d[keep]))
                        return float(np.average(d[keep],weights=w[keep]))
                    t=avg(x[:,0]);y=avg(x[:,1]);e=1./np.sqrt(np.sum(w))
                    act=[avg(a)for a in x[:,3:].T]
                    if len(x)>1:
                        scatter=np.sqrt(np.average((x[:,1]-y)**2,weights=w)/max(1.,len(x)-1.))
                        e=max(e,scatter)
                    out.append([t,y,e,*act])
                    if mode=='normal':
                        aux={z:float(v)if np.isfinite(v)else None for z,v in zip(IND[k],act)}
                        log.append(dict(host=h,arm=k,night=n,n=len(x),bjd=t,rv=y,err=e,aux=json.dumps(aux,sort_keys=True)))
                if len(out)<18:raise ValueError('too few nights '+h+k)
                t,y,e,*act=np.array(out).T
                quality.append(dict(host=h,arm=k,mode=mode,rows=len(raw),used=sum(map(len,bynight.values())),nights=len(t),err=np.median(e),mad=mad(y),dropped=json.dumps(dict(drops),sort_keys=True)))
                if mode=='equal':e[:]=np.median(e)
                store[h,k,mode]=build(k,t,y,e,dict(zip(IND[k],act)))
    return store,log,quality
def arms(store,h,mode='normal'):return [store[h,k,mode]for k in ARM[h]]
def signals(h,ls,mode,omit):
    t=np.concatenate([v.t for v in ls]);a=np.concatenate([np.repeat(v.k,len(v.t))for v in ls]);x=(t-t.mean())/np.ptp(t)
    cols=[(a==v.k)*1. for v in ls]
    if mode!='no_slope':cols.append(x)
    if mode in ('drift','hard'):cols.extend([x*x,x**3])
    if mode=='arm_drift':
        for v in ls[:-1]:cols.append((a==v.k)*x)
    for key,orbit in PLANETS[h].items():
        if key==omit:continue
        if key=='e'and mode in ('no_e','activity_only'):continue
        p=orbit[0]
        if mode in ('published','hard'):
            p={'164':{'b':1207.,'c':75.74,'d':12.458,'e':41.763},'994':{'b':17.0503,'c':95.233}}[h][key]
        m=wave(t,p)
        if mode=='physical'and orbit[1]is not None:cols.append(orbital(t,orbit))
        else:
            cols.extend(m.T)
            if (h=='164'and key=='b'and mode!='circular')or mode in ('eccentric','hard'):
                cols.extend(wave(t,p/2.).T)
        if mode in ('uncertain','hard')or (h=='164'and key=='b'and mode not in ('physical','circular','published')):
            cols.extend((x[:,None]*m).T)
    if h=='994'and mode!='no_cycle':
        p={'cycle':4970.,'shortcycle':3000.,'hard':4970.}.get(mode,3500.)
        cols.extend(wave(t,p).T)
        if mode in ('eccentric','hard'):cols.extend(wave(t,p/2.).T)
    r={'slow':{'164':44.1,'994':44.8},'fast':{'164':41.6,'994':42.9},'activity_only':{'164':41.76,'994':43.65}}.get(mode,ROT)[h]
    if mode!='no_rot':
        for p in (r,r/2.):
            if mode in ('split_rot','activity_only'):
                for v in ls:cols.extend(u*(a==v.k)for u in wave(t,p).T)
            else:cols.extend(wave(t,p).T)
    if mode in ('annual','hard','activity'):cols.extend(wave(t,Y).T)
    if mode in ('hard','solar'):cols.extend(wave(t,Y/2.).T)
    if mode in ('third','hard')and h=='994':
        for p in (14.7,13.9):cols.extend(wave(t,p).T)
    if mode in ('proxy','full','activity','activity_only','hard'):
        for v in ls:
            fields=IND[v.k]if mode=='full'else(['SVal']if v.k!='H'else['drs_ccf_fwhm','drs_bis_span','drs_berv'])
            for q in fields:
                arr=vec(v.act[q])
                if arr is None:continue
                z=np.zeros(len(t));z[a==v.k]=arr;cols.append(z)
    return t,a,np.column_stack(cols)

def prepare(h,ls,mode='base',omit=''):
    t,a,X=signals(h,ls,mode,omit);y=np.concatenate([v.y for v in ls]);e=np.concatenate([v.e for v in ls])
    raw=y-X@np.linalg.lstsq(X,y,rcond=1.e-10)[0];jitters=[]
    for v in ls:
        j=JIT[v.k]
        if mode=='low':j*=.5
        if mode=='adaptive':j=np.sqrt(max((.5*j)**2,mad(raw[a==v.k])**2-np.median(v.e**2)))
        jitters.append(j)
    J=np.concatenate([np.repeat(j,len(v.t))for v,j in zip(ls,jitters)])
    s2=e*e+J*J+.25**2
    if mode in ('red7','red30','red90','qp','coherent'):
        gap=abs(t[:,None]-t[None,:]);C=np.diag(s2)
        if mode=='qp':C+=1.5**2*np.exp(-.5*(gap/120.)**2-1.4*np.sin(np.pi*gap/ROT[h])**2)
        elif mode=='coherent':C+=.75**2*np.exp(-gap/10.)+.55**2*np.exp(-gap/63.)
        else:C+=1.15**2*np.exp(-gap/float(mode[3:]))
        W=solve_triangular(np.linalg.cholesky(C),np.eye(len(t)),lower=True)
    else:W=np.diag(1./np.sqrt(s2))
    z=solve(t,y,W,W@X,mode,a,jitters);z.host=h
    return z
def coef(a,p):
    r=rawcoef(a,p);k=amp(a.host,p)
    r.update(m=r['K']/k,merr=r['se']/k)
    return r
def grid(a):
    lo,hi,_=BANDS[a.host]
    return geometry(a,np.linspace(1./hi,1./lo,1+int(np.ceil(15.*np.ptp(a.t)*(1./lo-1./hi)))))
def sources(ls,h):
    return {'all':ls,'hires':[v for v in ls if v.k in 'KJ'],'external':[v for v in ls if v.k in 'AH']}
def control(store):
    out=[];ok={}
    for h,orbits in PLANETS.items():
        sets=sources(arms(store,h),h)
        for label,orb in orbits.items():
            for name,ls in sets.items():
                a=prepare(h,ls,'base',label);pk=coef(a,orb[0])
                if orb[1]is None:r=dict(k=np.nan,error=np.nan,z=np.nan,reverse=np.nan)
                else:r=aligned(a,orbital(a.t,orb))
                cross_z=np.nan;cross_reverse=np.nan
                if name!='all':
                    other=prepare(h,sets['hires'if name=='external'else'external'],'base',label)
                    x=project(a,coef(other,orb[0]));cross_z=x['z'];cross_reverse=x['reverse']
                out.append(dict(host=h,planet=label,group=name,period=orb[0],n=a.n,Klit=orb[-1],q=pk['Q'],freeK=pk['K'],signed_ratio=r['k']/orb[-1],cross_z=cross_z,cross_reverse=cross_reverse,**r))
        allr={v['planet']:v for v in out if v['host']==h and v['group']=='all'}
        b=allr['b'];c=allr['c']
        solid=b['z']>=5. and b['reverse']<=-5. and .45<b['signed_ratio']<1.70
        if h=='164':
            ok[h]=solid and c['z']>=3. and min(v['cross_z']for v in out if v['host']==h and v['group']!='all'and v['planet']in ('b','c'))>=1.5 and allr['d']['q']>=2.5
        else:
            ok[h]=solid and c['q']>=2.3 and min(v['cross_z']for v in out if v['host']==h and v['group']!='all'and v['planet']=='b')>=1.5
    return out,ok
