"""Gl 725 A optical-primary discovery only. The old SPIRou nights carry no ranking weight."""
from qa_model import *
NBOOT=16383
SEED=7252026
FAMILY=20
GP='gp97 gp103 gp109 gp_short gp_long'.split()
MODES='primary quadratic constant floor rms indicators binary rot full year low high second residual'.split()+GP
def grid(ls,p):
    v=[]
    for a in ls:
        dt=(a.t[:,None]-EPOCH)*(2*np.pi/np.asarray(p)[None,:])
        full=np.stack([np.sin(dt),np.cos(dt)],axis=2).reshape(len(a.t),-1)
        v.append(resid(a,full))
    v=np.vstack(v)
    y=np.hstack([a.z for a in ls]);u=v[:,::2];w=v[:,1::2]
    c=u/np.sqrt(np.sum(u*u,axis=0))
    d=w-c*np.sum(c*w,axis=0)
    if np.min(np.sum(d*d,axis=0))<1.e-10:raise ValueError('rank')
    d/=np.sqrt(np.sum(d*d,axis=0))
    score=np.hypot(y@c,y@d)
    return SimpleNamespace(ls=ls,p=p,c=c,d=d,z=y,Q=score)
def calibrated(g,k,m):
    rng=np.random.default_rng(SEED+k)
    n=len(g.z);t=np.hstack([a.t for a in g.ls])
    starts=np.cumsum([0]+[len(a.t)for a in g.ls])
    z=np.hstack([a.z/np.sqrt(np.maximum(.15,1.-np.sum(a.q**2,axis=1)))for a in g.ls])
    ident=np.unique(np.floor((t-min(t))/max(k,1)),return_inverse=True)[1]
    maximum=[]
    for j in range(0,m,256):
        r=min(256,m-j)
        if k==0:
            y=np.zeros((r,n))
            for l,h in zip(starts[:-1],starts[1:]):y[:,l:h]=rng.permuted(np.broadcast_to(z[l:h],(r,h-l)),axis=1)
        elif k<0:y=rng.standard_normal((r,n))
        else:y=z[None,:]*(2.*rng.integers(0,2,(r,max(ident)+1))-1.)[:,ident]
        maximum.extend(np.sqrt(np.max((y@g.c)**2+(y@g.d)**2,axis=1)))
    mx=np.array(maximum)
    p=(1+np.sum(mx>=max(g.Q)))/(m+1.)
    return dict(mode=g.ls[0].mode,block=k,n=m,Q=max(g.Q),grid_P=g.p[np.argmax(g.Q)],critical=np.quantile(mx,1.-.01/FAMILY),q99=np.quantile(mx,.99),
                max_null=max(mx),raw=p,family=min(p*FAMILY,1.))
def aliases(p,span):
    items=[]
    for name,period,harm in [('A_b',PB,3),('B_c',P2,3),('B_b',P3,4),('old_SOPHIE',OLDPEAK,1),('DR1_1',62.15630645116872,1),('DR1_2',38.424486556444705,1),
                              ('rotation',103.1,5),('B_rotation',105.1,5),('lunar',29.530588,1),('sidereal_month',27.32166,1)]:
        for h in range(1,harm+1):
            for y in range(-2,3):
                for d in [0.,1.,-1.,1.0027379,-1.0027379]:
                    f=abs(h/period+d+y/365.25)
                    if f<=0.:continue
                    separation=abs(f-1./p)*span
                    independent=span/816.8733 if name=='old_SOPHIE'else 1.
                    if name=='B_c':independent=max(independent,2*.17*span/P2**2)
                    block=name in ('A_b','B_b','B_c','old_SOPHIE')or d==0. and y==0 and name!='B_rotation'
                    items.append(dict(label=name,period=period,harmonic=h,annual=y,day=d,apparent=1./f,delta=separation,width=independent,
                                      veto=int(block and separation<=independent)))
    return sorted(items,key=lambda r:r['delta'])
def maxima(g,span):
    p=g.p;df=abs(1./p[0]-1./p[1]);hits=[]
    for j in np.argsort(-g.Q):
        f=1./p[j]
        if any(abs(f-1./r['period'])*span<1. for r in hits):continue
        best=minimize_scalar(lambda x:-estimate(g.ls,1./x)['Q'],method='bounded',bounds=(max(1./POUT,f-df),min(1./PIN,f+df)),options={'xatol':1.e-13})
        z=estimate(g.ls,1./best.x);alt=aliases(z['period'],span)
        hits.append(dict(rank=len(hits)+1,**z,grid_Q=g.Q[j],alias=alt[0]['label'],delta=alt[0]['delta'],block=int(any(a['veto']for a in alt))))
        if len(hits)==12:break
    return hits
def stability(ls,anchor,pgrid):
    out=[];p=anchor['period']
    for mode in MODES:
        group=[model(a.s,mode)for a in ls]
        q=estimate(group,p);g=grid(group,pgrid);j=np.argmax(g.Q)
        out.append(dict(mode=mode,peak_P=g.p[j],peak_Q=g.Q[j],shift=(q['phase']-anchor['phase']+.5)%1.-.5,**q))
    return out
def influence(ls,top):
    p=top['period'];rows=[];half=[];activity=[]
    for j,a in enumerate(ls):
        for i,t in enumerate(a.t):
            b=model(cut(a.s,np.arange(len(a.t))!=i));z=estimate(ls[:j]+[b]+ls[j+1:],p)
            rows.append(dict(inst=a.s.name,bjd=t,Q=z['Q'],K=z['K'],shift=(z['phase']-top['phase']+.5)%1.-.5))
        for k,part in enumerate(np.array_split(np.arange(len(a.t)),2)):
            b=model(cut(a.s,part));half.append(dict(inst=a.s.name,part=k,n=len(b.t),**vector([b],p,direction(top))))
        for key,v in a.s.act.items():
            ok=np.isfinite(v);n=ok.sum()
            if n<20 or np.nanstd(v)<1.e-10:continue
            s=cut(a.s,ok);s.y=(v[ok]-np.nanmedian(v))/np.nanstd(v);s.err=np.zeros(n)
            s.name='diag';b=model(s)
            activity.append(dict(inst=a.s.name,field=key,n=n,Q=estimate([b],p)['Q'],**vector([b],p,direction(top))))
    return rows,half,activity
def injected(g,span):
    f=np.linspace(1./POUT,1./PIN,15)[1:-1];trials=[]
    for x in f:
        p=1./x;v=np.vstack([mat(b,p)for b in g.ls])
        for ang in np.arange(8)*np.pi/8.:
            w=v@np.array([np.cos(ang),np.sin(ang)])
            for mass in [1.,3.,5.,10.]:
                for sign in (-1,1):trials.append((x,mass,sign,w*mass*strength(p)*sign))
    data=np.vstack([s[-1]for s in trials])+g.z
    power=(data@g.c)**2+(data@g.d)**2
    ix=np.argmax(power,axis=1)
    q=np.sqrt(power[np.arange(len(ix)),ix])
    hit=np.abs(1./g.p[ix]-np.array([s[0]for s in trials]))*span<.5
    rows=[]
    for mass in [1.,3.,5.,10.]:
        for sign in [-1,1]:
            sel=np.array([s[1]==mass and s[2]==sign for s in trials])
            rows.append(dict(mass=mass,sign=sign,N=sum(sel),frequency=sum(hit&sel),Q6=sum(hit&sel&(q>=6.)),median_Q=np.median(q[sel])))
    return rows
def experiment(stars,n=NBOOT):
    optical=[stars[k,'primary']for k in ['SO','DR1']]
    aux=stars.get(('IR','primary'));ls=[model(a)for a in optical]
    span=np.ptp(np.hstack([a.t for a in ls]))
    frequency=np.linspace(1./POUT,1./PIN,1+math.ceil((1./PIN-1./POUT)*20.*span))
    pgrid=1./frequency;g=grid(ls,pgrid)
    peaks=maxima(g,span);top=peaks[0];p=top['period']
    controls,known=positive_control(optical,aux);old=recurring()
    transfer_rows=[transfer(a,ls[:i]+ls[i+1:],p)for i,a in enumerate(ls)]
    null=[calibrated(g,k,n)for k in [-1,0,7,28,54]]
    red=grid([model(a,'gp103')for a in optical],pgrid)
    null.append(calibrated(red,-1,n))
    stress=stability(ls,top,pgrid);rem,halves,act=influence(ls,top)
    extra=[]
    for pipe in ['primary','raw','ccf','equal']:
        arm=stars.get(('IR',pipe))
        if arm is None:continue
        m=model(arm);x=estimate(ls+[m],p);d=transfer(m,ls,p)
        extra.append(dict(pipe=pipe,combined_Q=x['Q'],combined_K=x['K'],**d))
    if aux is not None:
        _,s,h=influence([model(aux)],estimate([model(aux)],p))
        act.extend(h)
    alias=aliases(p,span)
    alternatives=[]
    for k in [1.,1.0027379,1./29.530588,1./365.25,2./365.25]:
        for sign in [-1,1]:
            f=abs(1./p+sign*k)
            if f>0:alternatives.append(dict(mode='shifted',shift=sign*k,**estimate(ls,1./f)))
    for key,r in [('old_SOPHIE',OLDPEAK),('B_b',P3),('B_c',P2),('stellar',103.1),('harmonic',51.55),('nearby_DR1',62.15630645116872)]:
        alternatives.append(dict(mode=key,shift=0,**estimate(ls,r)))
    if ('DR1','raw')in stars:
        alternatives.append(dict(mode='raw_DR1',shift=0,**estimate(ls[:1]+[model(stars['DR1','raw'])],p)))
    rules=dict(support=min(len(a.t)for a in ls)>=40 and len(extra)>=1 and extra[0]['pipe']=='primary' and extra[0]['n']>=40,
               positive=controls[0]['Q']>=3. and controls[0]['z']>=2. and min(r['z']for r in old)>=3.,
               threshold=top['grid_Q']>=6. and max(r['family']for r in null)<.01,
               gp=abs(1./red.p[np.argmax(red.Q)]-1./p)*span<.75,
               physical=PIN<p<POUT and top['msini']<=10.,
               aliases=not top['block']and max(r['Q']for r in alternatives if r['mode']=='shifted')<top['Q'],
               phase=min(r['z']for r in transfer_rows)>=1.8 and min(r['z']for r in halves)>-1.5,
               infrared=bool(extra)and extra[0]['z']>0.,
               stability=min(r['Q']for r in rem)>=.80*top['Q'] and min(r['Q']for r in stress)>=.60*top['Q']and max(abs(r['shift'])for r in stress)<.18,
               proxies=max((r['Q']for r in act),default=0.)<4.)
    return dict(peaks=peaks,transfer=transfer_rows,checkIR=extra,controls=controls,control_transfer=known,control687=old,
            null=null,stress=stress,omit=rem,halves=halves,proxies=act,aliases=alias[:28],alternative=alternatives,injections=injected(g,span),
            outcome=[dict(nfreq=len(pgrid),span=span,nnull=n,family=FAMILY,**{k:int(v)for k,v in rules.items()},advance=int(all(rules.values())))])
def run(code):
    stars,stats=dataset(code);result=experiment(stars);folder=QA/'results';folder.mkdir(exist_ok=True)
    result['quality']=stats
    for name,r in result.items():
        if not r:raise ValueError('empty output '+name)
        p=folder/(name+'.csv')
        if not p.is_file():write(p,r)
        elif read(p)!=[{k:str(y)for k,y in v.items()}for v in r]:raise ValueError('replay '+name)
    print(result['peaks'][0]);print(result['outcome'][0]);print(result['controls'][0])
if __name__=='__main__':run(sys.argv[1])
