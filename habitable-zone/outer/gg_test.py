"""Paired noise nulls, phase-aware controls and alias challenges using only GJ 649 D."""
from gg_model import *
NREP=4095
SEED=64983043
GROUPS={'giant':[598.3,600.1,604.8],'disputed':[4.476,4.4762],'rotation':[23.8,24.8,24.89],'history':OLD,'calendar':[29.530588853,27.32166,YEAR]}
def aliases(a,p):
    f=1./p;T=np.ptp(a.t);out=[]
    for group,periods in GROUPS.items():
        for p0 in periods:
            for m in (.5,1.,2.,3.,4.):
                for y in (-2,-1,0,1,2):
                    for d in (-1.,-1.0027379093,0.,1.,1.0027379093)if group=='disputed'else(0.,):
                        f0=abs(m/p0+y/YEAR+d)
                        if f0<=0.:continue
                        gap=abs(f-f0)
                        width=max(.85/T,{'rotation':.02,'calendar':.005}.get(group,.002)*f0)
                        if gap>3.*width:continue
                        W=abs(np.mean(np.exp((a.t-EPOCH)*2j*np.pi*(y/YEAR+d))))
                        hard=gap<=width and (not(y or d)or W>=.20)
                        if group in ('calendar','history'):hard=hard and y==0 and m==1.
                        out.append(dict(origin=group,prior=p0,harmonic=m,year=y,day=d,trial=1./f0,cycles=gap*T,relative=gap/width,window=W,veto=int(hard)))
    return sorted(out,key=lambda v:v['relative'])
def refine(g,i,name):
    f,a=g.f,g.a;step=f[1]-f[0]
    best=minimize_scalar(lambda v:-coef(a,1./v)['Q'],bounds=(max(f[0],f[i]-step),min(f[-1],f[i]+step)),method='bounded',options=dict(xatol=1.e-13))
    v=coef(a,1./best.x);m=aliases(a,v['P'])
    return dict(track=name,frequency=f[i],grid=coef(a,1./f[i])['Q'],ngrid=len(f),**v,near=len(m),veto=' '.join(sorted({x['origin']for x in m if x['veto']})))
def peaks(g,name):
    v=score(g);rows=[];span=np.ptp(g.a.t)
    for j in np.argsort(v)[::-1]:
        if (j and v[j-1]>v[j])or (j+1<len(v)and v[j+1]>v[j])or any(abs(x['frequency']-g.f[j])*span<.90 for x in rows):continue
        x=refine(g,j,name)
        if abs(x['grid']-v[j])>1.e-6:raise ValueError('scan')
        x.update(rank=len(rows)+1);rows.append(x)
        if len(rows)==12:break
    return rows
def project_vector(a,u):
    w=a.A@u;value=w@a.r/(w@w);e=np.linalg.norm(a.r-w*value)/np.sqrt((a.nu-1)*(w@w))
    z=value/e;negative=(-w)@a.r/((w@w)*e)
    if abs(z+negative)>1.e-8:raise ValueError('signed')
    return dict(value=value,error=e,z=z,reversed=negative)
def nulls(grids,n=NREP):
    a=grids['union'].a;t=a.t;rng=np.random.default_rng(SEED);out=[]
    h=grids['precision'].a
    if not np.array_equal(t[:h.n],h.t):raise ValueError('prefix')
    for group,w in [('white',0),('night',1),('week',7),('month',28),('rotation',25),('season',91)]:
        idx=np.unique(np.floor((t-EPOCH)/max(w,1)),return_inverse=True)[1]
        for off in range(0,n,128):
            size=min(128,n-off)
            draws=rng.standard_normal((len(t),size))if w==0 else rng.choice([-1.,1.],size=(int(max(idx))+1,size))[idx]
            y=[]
            for k,g in grids.items():
                b=g.a;z=draws[:b.n]
                if w:z=z*b.r[:,None]
                q=z-b.q@(b.q.T@z)
                y.append(np.max(score(g,q),axis=0))
            for j in range(size):out.append(dict(model=group,i=off+j,union=y[0][j],precision=y[1][j],peak=max(y[0][j],y[1][j])))
    return out
def fap(sim,q):
    v={}
    for label in ['white','night','week','month','rotation','season']:
        y=np.array([z['peak']for z in sim if z['model']==label])
        v['p_'+label]=(1.+np.sum(y>=q))/(1.+len(y))
    return dict(**v,p_adjusted=min(1.,4.*max(v.values())))
def controls(store):
    out=[]
    for label in ('union','precision','H','V','KJ'):
        a=prepare(arms(store,label),'omit')
        for tag,theta in THETA.items():
            form=orbital(a.t,theta);q=project_vector(a,form);k=theta[-1]
            out.append(dict(name=label,model=tag,period=theta[0],Kprior=k,n=a.n,Qfree=coef(a,theta[0])['Q'],expected_z=k/q['error'],ratio=q['value']/k,**q))
    ok=all(v['z']>=bound and v['reversed']<=-bound and .4<v['ratio']<1.65 for name,bound in [('union',5.),('H',3.),('precision',4.)]for v in out if v['name']==name and v['model']=='earlier')
    return out,ok
def coverage(a,pk):
    u=unit(pk);p=pk['P'];z=wave(a.t,p)
    d=(a.t-EPOCH)*2.*np.pi*(-z[:,1]*u[0]+z[:,0]*u[1])*pk['K']
    A=a.A@np.column_stack([z,d])
    cov=np.linalg.pinv(A.T@A,rcond=1.e-12)*pk['noise']**2
    r=[x for x in read(OUT/'hn.csv')if x['role']=='R']
    t=np.array([num(x['t'])for x in r])
    if len(t)!=57:raise ValueError('role')
    H=np.c_[-u[1]*np.ones(len(t))/(2*np.pi*pk['K']),u[0]*np.ones(len(t))/(2*np.pi*pk['K']),-(t-EPOCH)]
    sd=np.sqrt(np.maximum(0.,np.sum((H@cov)*H,axis=1)))
    pred={}
    for role,items in [('R',r),('shield',[x for x in r if int(x['shield'])]),('strict',[x for x in r if int(x['strict'])]),('last',[x for x in r if x['year']=='3'])]:
        m=np.array([num(x['t'])for x in items])
        for hard in ([False,True]if role in ('R','last')else[False]):
            X=calendar_model(m,np.repeat('H',len(m)),role,hard)
            w=wave(m,p)@u;g=w-X@np.linalg.lstsq(X,w,rcond=1.e-10)[0]
            pred[role+('_hard'if hard else'')]=np.linalg.norm(g)*pk['K']/2.
    return dict(perr=p*p*np.sqrt(max(cov[2,2],0.)),phase_max=max(sd),phase_median=np.median(sd),bins=len(set(np.floor((t%p)/p*8))),**pred)
