"""External forecast scoring at fixed discovery-derived phase and frequency."""
from wx_transport import *
from scipy.stats import t as Student
from types import SimpleNamespace
NMC=65535
def nightly(values,k,mode='nominal'):
    rows=[r for r in values if r['id']==k];q=[]
    for v in rows:
        t,y,e=num(v['BJD']),num(v['RV']),num(v['e_RV'])
        if not np.isfinite(t):raise ValueError('time')
        if np.isfinite(y+e) and e>0.:q.append((int(t),t,y,e))
    if not q:raise ValueError('unusable')
    n,t,y,e=np.array(q).T;out=[]
    for night in sorted(set(n)):
        m=n==night;w=1./(e[m]**2+1.);v=w/sum(w);y0=y[m]
        if mode=='equal':v=np.ones(len(y0))/len(y0)
        z=np.dot(v,y0);dt=max(1./sum(w),np.dot(v,(y0-z)**2)*np.dot(v,v))
        floor={'low':1.5,'high':4.}.get(mode,2.5)
        err=1. if mode=='equal'else np.sqrt(dt+floor**2)
        out.append((night,np.dot(t[m],v),z,err,sum(m)))
    n,t,y,e,c=np.array(out).T
    return SimpleNamespace(n=n,t=t,y=y,e=e,count=c,k=k,mode=mode)
def fit(data,k,mode='nominal',drop=None,extra=None):
    d=nightly(data,k,mode);m=(np.ones(len(d.n),bool)if drop is None else ~np.isin(d.n,drop))
    if sum(m)<16:raise ValueError('too few nights')
    t=d.t[m];e=d.e[m];w=d.y[m]/e
    H=X(t,k,mode);H=H if extra is None else np.c_[H,extra(t)]
    B=H/e[:,None];u,g,_=np.linalg.svd(B,full_matrices=False);Q=u[:,g>g.max()*1.e-10]
    r=w-Q@(Q.T@w);dof=len(t)-len(Q.T)-1
    if dof<8:raise ValueError('insufficient rank')
    return SimpleNamespace(n=d.n[m],t=t,e=e,Q=Q,r=r,dof=dof,mode=mode,k=k,values=d.y[m])
def latent(a,x):
    w=x/a.e if np.ndim(x)==1 else x/a.e[:,None]
    return w-a.Q@(a.Q.T@w)
def score(a,h):
    x=latent(a,h);g=x@x;v=a.r@x/g;r=a.r-x*v
    scale=max(1.,np.sqrt(r@r/a.dof))
    se=scale/np.sqrt(g);z=v/se
    return dict(n=len(x),dof=a.dof,K=v,se=se,z=z,negative_z=-z,p_t=Student.sf(z,a.dof),scale=scale,rss0=a.r@a.r,rss1=r@r)
def permute(a,h,days,seed,draws):
    s=score(a,h);x=latent(a,h);g=x@x
    labels=np.floor((a.n-a.n.min())/days)
    _,j=np.unique(labels,return_inverse=True);n=j.max()+1;gen=np.random.default_rng(seed)
    hc=a.r/np.sqrt(np.maximum(.05,1.-np.sum(a.Q**2,axis=1)))
    zp=[];zm=[]
    for lo in range(0,draws,256):
        m=min(draws-lo,256);sample=hc*(gen.integers(0,2,(m,n))*2.-1.)[:,j]
        r=sample-sample@a.Q@a.Q.T;v=r@x/g;r-=v[:,None]*x[None,:]
        scales=np.maximum(1.,np.sqrt(np.sum(r*r,axis=1)/a.dof))
        z=v*np.sqrt(g)/scales;zp+=z.tolist()
    zp=np.array(zp);p=(1+sum(zp>=s['z']-1.e-9))/(1+draws);pm=(1+sum(-zp>=-s['z']-1.e-9))/(1+draws)
    return dict(block=days,groups=n,nmc=draws,p=p,negative_p=pm,z95=np.percentile(zp,95),z99=np.percentile(zp,99))
def pernight(a,b,model):
    q=nightly(a,model['id']);out=[]
    for j,t in enumerate(q.t):
        f=wave(t,model['P'],model['phase_ref'])
        out.append(dict(test=b,night=int(q.n[j]),bjd=t,count=int(q.count[j]),mean=q.y[j],se=q.e[j],unit=f,prediction=model['K']*f))
    return out
def alternative(a,p,phi):
    w=latent(a,signal(a.t,p));r=np.linalg.lstsq(w,a.r,rcond=None)[0];phase=np.arctan2(r[1],r[0])
    return dict(free_amplitude=np.linalg.norm(r),free_phase=phase,change=((phase-phi)/(2.*np.pi)+.5)%1.-.5)
def analyze(data,tiny=False):
    models=raw(W/'models.json');out=defaultdict(list)
    if [q['test']for q in models]!=list(FORMS):raise ValueError('model key')
    for i,r in enumerate(models):
        k,p,phi,tag=r['id'],r['P'],r['phase_ref'],r['test'];a=fit(data,k)
        h=wave(a.t,p,phi);s=score(a,h)
        if not np.isclose(s['z'],-score(a,-h)['z']):raise ValueError('sign')
        blocks=[]
        for days in (1,7,30):
            x=permute(a,h,days,100173+100*i+days,255 if tiny else NMC);blocks.append(x)
            out['null'].append(dict(test=tag,**x))
        out['nightly'].extend(pernight(data,tag,r))
        shifted=[]
        for j in range(256):
            f=score(a,wave(a.t,p,phi+2*np.pi*j/256.))
            shifted.append(f['z']);out['shifts'].append(dict(test=tag,step=j,cycles=j/256.,z=f['z']))
        rank=sum(x>=s['z']-1.e-10 for x in shifted)
        if not np.isclose(shifted[128],-s['z']):raise ValueError('reversed')
        candidates=[]
        variants=['nominal','offset','line','equal','low','high','minus90s','plus90s']
        if k==WOLF:variants+=['activity','strong','other','annual','month']
        else:variants+=['published']
        for test in variants:
            alt=None
            if test=='other':
                m=models[1-i];alt=lambda t:wave(t,m['P'],m['phase_ref'])
            if test=='annual':alt=lambda t:signal(t,YR)
            if test=='month':alt=lambda t:np.column_stack([signal(t,x)for x in [27.32166,29.53059]])
            g=fit(data,k,mode=test,extra=alt);t=g.t+{'minus90s':-90.,'plus90s':90.}.get(test,0.)/86400.
            h0=signature(k,t)if test=='published'else wave(t,p,phi)
            state=score(g,h0);out['stress'].append(dict(test=tag,variant=test,**state))
            if test!='published':candidates.append(state['z'])
        drop=[]
        for mode,g in [('night',a.n),('year',np.floor((a.n-a.n.min())/YR))]:
            for q in np.unique(g):
                m=g==q
                if sum(~m)<16:continue
                af=fit(data,k,drop=a.n[m]);delta=score(af,wave(af.t,p,phi));drop.append(delta['z'])
                out['influence'].append(dict(test=tag,group=mode,group_id=q,excluded=sum(m),**delta))
        if not drop:raise ValueError('no omissions')
        best=max(s['p_t'],blocks[1]['p']);adjust=min(1.,6.*best)
        check_k=abs(s['K']-r['K'])<=3.*np.hypot(s['se'],r['formal_err_K'])
        ok=bool(s['z']>=2. and best<.05)if k==CAL else bool(s['z']>=3. and adjust<.05 and check_k and min(candidates)>0. and min(drop)>0. and blocks[2]['p']<.10)
        out['tests'].append(dict(test=tag,P=p,expected_K=r['K'],**s,**alternative(a,p,phi),shift_rank=rank,
            p_week=blocks[1]['p'],p_month=blocks[-1]['p'],adjusted6=adjust,stress_min=min(candidates),drop_min=min(drop),consistent=int(check_k),criteria=int(ok)))
    ctrl=out['tests'][2]['criteria']
    for x in out['tests']:x['control_pass']=ctrl;x['advanced']=int(x['criteria']and ctrl and x['test']!='control-433b')
    return out
def synthetic():
    if FZ.exists():raise FileExistsError
    sel=keyset();tests=raw(W/'models.json');rng=np.random.default_rng(414581);results=[]
    for i,m in enumerate(tests[:2]):
        for sign0 in (1,-1):
            data=[]
            for (k,idx),z in sorted(sel.items()):
                x=m if k==WOLF else tests[2];y=11.+8.*wave(z['bjd'],x['P'],x['phase_ref'])*(sign0 if k==WOLF else 1)+rng.normal(0,1.5)
                data.append(dict(id=k,recno=idx,BJD=z['bjd'],RV=y,e_RV=2.))
            out=analyze(data,True);can=out['tests'][i];ctrl=out['tests'][2]
            if can['z']*sign0<5. or ctrl['z']<5. or np.sign(can['z'])!=sign0:raise ValueError('synthetic')
            results.append(dict(signal=can['test'],direction=sign0,z=can['z'],control=ctrl['z'],rows=len(data)))
    jwrite(W/'artificial.json',dict(utc=now(),data='ARTIFICIAL ONLY',script=dig(Path(__file__)),tests=results));print(results)
def evaluate(code,out):
    if out.exists()or not out.resolve().is_relative_to(Path.cwd()):raise FileExistsError
    a=replay(code,'science');tables=analyze(a);out.mkdir()
    for k,rows in tables.items():write(out/(k+'.csv.gz'),rows)
    for r in tables['tests']:print(r['test'],r['K'],r['se'],r['z'],r['p_week'],r['adjusted6'],r['advanced'])
if __name__=='__main__':
    import sys
    if sys.argv[1]=='synthetic':synthetic()
    else:evaluate(sys.argv[1],W/'results')
