"""Registered known-control, signed, complex-window and family-wise tests on the D calendar."""
from gp_model import *
from scipy.optimize import minimize_scalar
import jv_fit,op_model
NREP=4095;SEED=109388849
FAMILIES={'b':[1845.,1882.,1890.,1915.,1924.,1925.31,1940.],'c':[5750.,5990.,7068.],
          'rotation':[39.767065,40.45],'history':[30.5554683,35.46572651],
          'calendar':[29.530588853,27.32166,Y]}
def aliases(a,p):
    f=1./p;T=np.ptp(a.t);out=[]
    for group,periods in FAMILIES.items():
        for p0 in periods:
            for m in (.5,1.,2.,3.,4.):
                for y in (-2,-1,0,1,2):
                    f0=abs(m/p0+y/Y)
                    if f0<=0.:continue
                    gap=abs(f-f0)
                    width=max(.85/T,{'rotation':.02,'calendar':.005}.get(group,.002)*f0)
                    if gap>3.*width:continue
                    W=abs(np.mean(np.exp((a.t-EPOCH)*2j*np.pi*y/Y)))
                    hard=gap<=width and (not y or W>=.20)
                    if group in ('calendar','history'):hard=hard and y==0 and m==1.
                    out.append(dict(origin=group,prior=p0,harmonic=m,year=y,trial=1./f0,cycles=gap*T,relative=gap/width,window=W,veto=int(hard)))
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
def giants(store):
    out=[]
    for name in ('union','precision','HQ','KJ','V'):
        for i in (0,1):
            a=prepare(arms(store,name),'skip'+str(i))
            for tag,terms in PRIORS.items():
                v=terms[i];shape=orbital(a.t,v);q=project_vector(a,shape)
                k,p=v[-1],v[0];flt=coef(a,p)
                out.append(dict(name=name,planet='bc'[i],model=tag,period=p,Kprior=k,n=a.n,Qfree=flt['Q'],expected_z=k/q['error'],ratio=q['value']/k,**q))
    return out
def real():
    # Only this already analyzed retrospective GJ 411 table and earlier GJ 687 data.
    rows=read(CONTROL);ls=[]
    for k in 'SJAVN':
        v=[r for r in rows if r['inst']==k];t,y,e=([num(r[key])for r in v]for key in ('t','y','e'))
        aux={key:np.asarray([num(json.loads(r['aux']).get(key))for r in v])for key in op_model.IND[k]}
        ls.append(op_model.build(k,t,y,e,aux))
    r=[]
    for label,l in [('all',ls),('visible',[x for x in ls if x.k=='V']),('hires',[x for x in ls if x.k=='J'])]:
        a=op_model.prepare(l,'b');q=project_vector(a,-np.sin(2.*np.pi*(a.t-2456305.38)/12.9394))
        r.append(dict(star='GJ 411',name=label,P=12.9394,n=a.n,**q))
    s=jv_fit.recurring()
    return r,s
def controls(store,synthetic):
    g=giants(store)
    ok=all(x['z']>=5. and x['reversed']<=-5. and .45<x['ratio']<1.55 for x in g if x['name']=='union'and x['model']=='archive')
    if synthetic:return g,[],[],ok
    b,h=real()
    ok=ok and b[0]['z']>5. and min(x['z']for x in b)>3. and len(h)==4 and min(x['z']for x in h if x['P']==38.142)>3.
    return g,b,h,ok
def nulls(grids,n=NREP):
    a=grids['union'].a;t=a.t;rng=np.random.default_rng(SEED);out=[]
    h=grids['precision'].a
    if not np.array_equal(t[:h.n],h.t):raise ValueError('prefix')
    for group,w in [('white',0),('night',1),('week',7),('month',28),('rotation',40),('season',91)]:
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
def coverage(a,pk):
    u=unit(pk);p=pk['P'];z=wave(a.t,p)
    d=(a.t-EPOCH)*2.*np.pi*(-z[:,1]*u[0]+z[:,0]*u[1])*pk['K']
    A=a.A@np.column_stack([z,d])
    cov=np.linalg.pinv(A.T@A,rcond=1.e-12)*pk['noise']**2
    t=np.array([num(r['jd'])for r in read(CAL/'records.csv.gz')if r['role']=='R'])
    if len(t)!=45:raise ValueError('reserve')
    H=np.c_[-u[1]*np.ones(len(t))/(2*np.pi*pk['K']),u[0]*np.ones(len(t))/(2*np.pi*pk['K']),-(t-EPOCH)]
    sd=np.sqrt(np.maximum(0.,np.sum((H@cov)*H,axis=1)))
    x=(t-t.mean())/np.ptp(t);w=wave(t,p)@u
    X=np.c_[np.ones(len(t)),x,x*x,wave(t,ROT),wave(t,ROT/2.)]
    Y0=np.c_[X,x**3,wave(t,ACTIVE[1]),wave(t,ACTIVE[2])]
    norm=lambda h:np.linalg.norm(w-h@np.linalg.lstsq(h,w,rcond=1.e-10)[0])*pk['K']
    return dict(perr=p*p*np.sqrt(max(cov[2,2],0.)),phase_max=max(sd),phase_median=np.median(sd),z20=norm(X)/2.,z30=norm(X)/3.,z20_hard=norm(Y0)/2.,bins=len(set(np.floor((t%p)/p*8))))
