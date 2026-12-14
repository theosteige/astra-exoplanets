"""Full joint frequency-grid nulls and known-planet controls for the exploratory GJ 411 fit."""
from op_model import *
from scipy.optimize import minimize_scalar
from scipy.stats import norm
import jv_fit
SEED=9573501;NDRAW=4095;MAXPTS=12
PRIOR=[('b',[12.9381,12.9382,12.9394,12.946,12.9532,1.08]),('c',[2801.,2946.,3190.]),('other',[9.869,9.9,215.,214.,216.]),('rotation',[48.,55.14,55.32,56.15,56.16]),('past',[79.79512869521648,52.6555265521376]),('observing',[29.530588853,27.32166,365.25])]
def aliases(a,p):
    T=np.ptp(a.t);f=1./p;out=[]
    for group,periods in PRIOR:
        for p0 in periods:
            for h in [.5,1.,2.,3.,4.]:
                for annual in [-2,-1,0,1,2]:
                    for day in [-1.0027379093,-1.,0.,1.,1.0027379093]:
                        f0=abs(h/p0+annual/Y+day)
                        if not 0.<f0 or abs(f-f0)>.005:continue
                        diff=abs(f-f0);delta=max(.75/T,{'rotation':.02,'past':.002,'observing':.005}.get(group,.002)*f0)
                        if diff>3.*delta:continue
                        veto=diff<delta and (group not in ('observing','past')or not(annual or day or h!=1.))
                        r=np.abs(np.mean(np.exp((a.t-EPOCH)*2j*np.pi*(f0-f))))
                        out.append(dict(source=group,P0=p0,h=h,annual=annual,day=day,alias=1./f0,w_ratio=diff/delta,cycles=diff*T,rho=r,hard=int(veto)))
    return sorted(out,key=lambda x:x['w_ratio'])
def refine(g,i,track):
    f,a=g.f,g.a;step=f[1]-f[0]
    q=minimize_scalar(lambda h:-coef(a,1./h)['Q'],bounds=(max(f[0],f[i]-step),min(f[-1],f[i]+step)),method='bounded',options={'xatol':1.e-13})
    pk=coef(a,1./q.x);v=aliases(a,pk['P'])
    return dict(track=track,frequency=f[i],grid=coef(a,1./f[i])['Q'],ngrid=len(f),**pk,veto=' '.join(sorted({x['source']for x in v if x['hard']})),near=len(v))
def peaks(g,name):
    v=score(g);out=[];t=np.ptp(g.a.t)
    for j in np.argsort(v)[::-1]:
        if (j and v[j-1]>v[j])or(j+1<len(v)and v[j+1]>v[j])or any(abs(x['frequency']-g.f[j])*t<.85 for x in out):continue
        p=refine(g,j,name)
        if abs(p['grid']-v[j])>1.e-6:raise ValueError('grid regression')
        p.update(rank=len(out)+1);out.append(p)
        if len(out)==MAXPTS:break
    return out
def controls(store):
    rows=[];old=jv_fit.recurring()
    for name in ['union','additional','VN','N','V','S','J','A']:
        a=prepare(arms(store,name),'b')
        for which,p,tc in [('Hurt',12.9394,2456305.38),('Harada',12.9381,2457702.93),('Rosenthal',12.9382,2455205.2)]:
            # Stellar velocity is positive for recession and falls through conjunction.
            f=(EPOCH-tc)*2*np.pi/p;u=-np.array([np.sin(f),np.cos(f)])
            q=coef(a,p);target=dict(P=p,K=1.,cos=u[0],sin=u[1])
            if np.max(np.abs(wave(a.t,p)@u+np.sin(2*np.pi*(a.t-tc)/p)))>1.e-9:raise ValueError('phase')
            rows.append(dict(name=name,source=which,expected=1.381,**q,**project(a,target)))
    ok=all(x['z']>=3. and x['reversed']<=-3. for x in old if x['P']==38.142)
    ok=ok and len(old)==4 and all(x['z']>=minz and x['reverse']<=-minz for name,minz in [('union',5.),('additional',3.),('VN',3.)]for x in rows if x['name']==name and x['source']=='Hurt')
    return rows,old,ok
def nulls(grids,count=NDRAW):
    # Same per-night random variable across instruments and discovery tracks.
    joint=grids['union'];t=joint.a.t;v=grids['additional']
    if not np.array_equal(t[:v.a.n],v.a.t):raise ValueError('prefix')
    rng=np.random.default_rng(SEED);out=[]
    for name,width in [('white',0),('night',1),('week',7),('month',28),('rotation',56)]:
        labels=np.unique(np.floor((t-EPOCH)/max(width,1)),return_inverse=True)[1]
        for row in range(0,count,96):
            ct=min(96,count-row)
            draws=rng.standard_normal((len(t),ct))if not width else rng.choice([-1.,1.],size=(int(max(labels))+1,ct))[labels]
            z=[]
            for key,g in grids.items():
                a=g.a;h=draws[:a.n]
                if width:h=h*a.r[:,None]
                q=h-a.q@(a.q.T@h)
                z.append(np.max(score(g,q),axis=0))
            for j in range(ct):out.append(dict(noise=name,i=row+j,union=z[0][j],additional=z[1][j],peak=max(x[j]for x in z)))
    return out
def fap(sims,v):
    ans={}
    for name in ('white','night','week','month','rotation'):
        a=[x['peak']for x in sims if x['noise']==name]
        if not a:raise ValueError('simulations')
        ans['p_'+name]=(1+sum(x>=v for x in a))/(1.+len(a))
    p=max(ans.values());return dict(**ans,p_grid=p,p_adjusted=min(1.,4.*p))
def confidence(a,pk):
    # Information for transport to the untouched calendar, no RV or formal errors read there.
    p=pk['P'];u=unit(pk);z=wave(a.t,p);s=z@u
    rhs=(a.t-EPOCH)*2.*np.pi*(-z[:,1]*u[0]+z[:,0]*u[1])*pk['K']
    X=a.A@np.c_[z,rhs];cov=np.linalg.pinv(X.T@X,rcond=1.e-12)*pk['noise']**2
    t=np.asarray([float(r['jd'])for r in prior()if r['role']=='R'])
    keys=[np.ones(len(t)),(t-t.mean())/365.25,*[(t>2400000.5+cut)*1. for cut in (59740.,60130.,60492.)]]
    for c in (B,C,P3,ROT,ROT/2.,9.869,48.,24.,Y,55.32):keys.extend(wave(t,c).T)
    H=np.array(keys).T;f=wave(t,p)@u;m=f-H@np.linalg.lstsq(H,f,rcond=1.e-10)[0]
    h=np.c_[-u[1]*np.ones(len(t))/(2*np.pi*pk['K']),u[0]*np.ones(len(t))/(2*np.pi*pk['K']),-(t-EPOCH)]
    sigma=np.sqrt(np.maximum(0.,np.sum((h@cov)*h,axis=1)))
    return dict(P_sigma=p*p*np.sqrt(max(cov[2,2],0.)),phase_max=max(sigma),phase_median=np.median(sigma),z20=np.linalg.norm(m)*pk['K']/2.,z25=np.linalg.norm(m)*pk['K']/2.5,bins=len(set(np.floor((t%p)/p*8))))
def signals(a,pk):
    p=pk['P'];signal=wave(a.t,p)@unit(pk);y=pk['K']*a.A@signal
    r=[]
    for label in ('positive','negative'):
        u=1. if label=='positive'else -1.
        d=NS(**vars(a));d.r=u*y
        q=project(d,pk)
        r.append(dict(test=label,K=q['k'],expected=u*pk['K']))
    if max(abs(x['K']-x['expected'])for x in r)>1.e-7:raise ValueError('unit test')
    return r
