"""Frozen timing tests with simultaneous-color clustering and injected nulls."""
from tt_ground_parse import *
from types import SimpleNamespace as NS
from functools import lru_cache
from scipy.special import logsumexp
from tt_curves import robust
KEYS=('sin0','line','catalog')
STRESS={'regular':{},'quadratic':dict(order=2),'narrow':dict(width=.9),'wide':dict(width=1.1),'depth':dict(scatter=.5),'tight':dict(error=.5),'loose':dict(error=2.)}
@lru_cache(None)
def clocks():
    d=defaultdict(dict)
    for r in gzrows(G/'predictions.csv.gz'):d[r['id'],int(r['n'])][r['model']]=(float(r['offset_min']),float(r['sigma_min']))
    return json.loads((G/'parameters.json').read_bytes()),d
def stage(r,t,f,m):
    pars,epochs=clocks();i=r['id'];p=pars[i];best=p['models'][p['primary']]
    n=round((np.median(t)-p['t0'])/p['period']);base=p['t0']+n*p['period']
    x=1440.*(t-base);w=best['fwhm_min'];h=best['ingress_min'];d=best['depth_ppm']
    if (i,n)not in epochs or min(abs(x))>w*1.5:raise ValueError('outside forecast window')
    centers=epochs[i,n];span=.5*(w+h)
    loc=np.array([centers[k][0]for k in KEYS]);lo,hi=min(loc)-span,max(loc)+span
    take=(x>lo-210.)&(x<hi+210.);x=x[take];y=f[take]
    if len(x)<8:raise ValueError('short local segment')
    # Outcomes are not used in the geometry checks.
    a=x[x<=lo];b=x[x>=hi];sides=[len(z)>=5 and np.ptp(z)>=20. for z in [a,b]]
    edges=np.array([sum(abs(x-u-v)<max(10.,.6*h))for u in loc for v in [-.5*w,.5*w]])
    full=bool(sum(sides)==2 and len(x)>=40 and min(edges)>=3)
    conflict=False
    if i=='TT064':
        for o in read(V/'objects.csv'):
            if o['id']not in ['TT063','TT065']:continue
            z=float(o['epoch_bjd']);per=float(o['period']);q=(z+round((base-z)/per)*per-base)*1440.
            dur=30.*float(o['hours'])+15.
            if q+dur>=x[0] and q-dur<=x[-1]:conflict=True
    diag=dict(id=i,fid=r['fid'],n=n,site=r['site'],band=r['filter'],base=base,full=int(full),pre=int(sides[0]),post=int(sides[1]),left_points=len(a),right_points=len(b),min_edge=int(min(edges)),conflict=int(conflict),start_min=x[0],end_min=x[-1],points=len(x),unique=0,primary=0)
    return NS(x=x,y=y,n=n,i=i,site=r['site'],band=r['filter'],fid=r['fid'],w=w,h=h,d=d,primary=p['primary'],centers=centers,meta=m,diag=diag)
def choose(blocks):
    groups=defaultdict(list)
    for b in blocks:groups[b.i,b.n,b.site,b.band].append(b)
    for values in groups.values():
        def rank(b):
            return (b.meta['unambiguous'],b.diag['full'],b.meta['raw_table'],np.ptp(b.x),len(b.x),-int(b.fid))
        b=max(values,key=rank)
        b.diag['unique']=1;b.diag['primary']=int(b.diag['full']and b.meta['unambiguous']and not b.diag['conflict'])
    for b in blocks:
        b.use=bool(b.diag['primary'])
def make(x,center,w,h):
    return np.clip(.5+(.5*w-abs(x-center))/h,0.,1.)
def noise(x,y):
    u=np.diff(y);ok=np.diff(x)<max(3*np.median(np.diff(x)),3.)
    sig=max(1.,robust(u[ok])/np.sqrt(2.)if sum(ok)>=6 else robust(y))
    vals=[sig]
    for size in (10.,20.):
        groups=np.floor(x/size).astype(int);med=[np.mean(y[groups==g])*np.sqrt(sum(groups==g))for g in np.unique(groups)if sum(groups==g)>=2]
        if len(med)>=6:vals.append(robust(np.array(med)))
    return sig,max(vals)
def prepare_ground(b,order=1,width=1.,scatter=.25,error=1.):
    x=b.x;y=b.y
    # Sign symmetric clipping relative to sliding five-point median.
    f=np.median(np.stack([np.roll(y,i)for i in [-2,-1,0,1,2]]),axis=0)
    q=max(7.*robust(np.diff(y))/np.sqrt(2.),1.75*b.d)
    keep=abs(y-f)<q;keep[:2]=True;keep[-2:]=True
    x=x[keep];y=y[keep]
    X=np.column_stack([(x/100.)**k for k in range(order+1)])
    Q=np.linalg.qr(X,mode='reduced')[0]
    project=lambda a:a-(a@Q)@Q.T
    center=np.mean([make(x,b.centers[k][0],b.w,b.h)for k in KEYS],axis=0)
    white,err=noise(x,project(y+b.d*center))
    res=project(y)
    return NS(x=x,y=y,white=white,err=err,project=project,r=res,b=b,scatter=scatter,width=width,error=error,removed=len(keep)-sum(keep))
def kernel(a,keys):
    b=a.b
    # Gaussian integral at fixed half-standard-deviation steps from -5 to 5.
    # Refine to 1/4 sigma to resolve the sharpest control ingress.
    z=np.arange(-5.,5.01,.25);lw=-.5*z*z;lw-=logsumexp(lw)
    centers=np.stack([b.centers[k][0]+a.error*b.centers[k][1]*z for k in keys])
    q=make(a.x,centers.reshape(-1,1),a.width*b.w,b.h)
    D=a.project(q);w=np.sum(D*D,axis=1)/a.err**2
    return NS(keys=list(keys),D=D,lw=lw,v=1./(b.d*a.scatter)**2,w=w,dep=b.d,a=a)
def integrated(k,u,sgn=1):
    # Log likelihood ratios against a projected baseline. Constant-depth Gaussian
    # priors are integrated analytically, discrete weights marginalize center time.
    v=k.v;d=k.dep*sgn;w=k.w[:,None];mu=v*d;score=.5*((u+mu)**2/(w+v)-mu*d-np.log1p(w/v))
    ns=len(k.keys);val=score.reshape(ns,len(k.lw),-1)
    return logsumexp(val+k.lw[None,:,None],axis=1)
def evaluate(b,name):
    a=prepare_ground(b,**STRESS[name]);k=kernel(a,list(b.centers)if name=='regular'else KEYS)
    u=-(k.D@a.r)[:,None]/a.err**2
    v=integrated(k,u)[:,0];z=integrated(k,u,-1)[:,0]
    return [dict(id=b.i,fid=b.fid,n=b.n,primary=int(b.use),site=b.site,band=b.band,variant=name,key=key,score=score,bright=plus,red=a.err,white=a.white,removed=a.removed)for key,score,plus in zip(k.keys,v,z)]
def cluster(rows):
    ag=defaultdict(lambda:defaultdict(list))
    for r in rows:
        if r['primary']:ag[r['id'],r['n'],r['variant'],r['key']][r['site']].append((r['score'],r['bright']))
    out=[]
    for (i,n,v,k),sites in ag.items():
        a,b=np.mean([np.mean(ls,axis=0)for ls in sites.values()],axis=0)
        out.append(dict(id=i,n=n,variant=v,key=k,sites=len(sites),series=sum(map(len,sites.values())),score=a,bright=b))
    return out
def metrics(epochs,i,v):
    keys=clocks()[0][i];primary=keys['primary'];rows=[r for r in epochs if r['variant']==v and r['id']==i]
    ns=sorted({r['n']for r in rows});grp={(r['n'],r['key']):r for r in rows}
    def get(key,field='score'):
        return np.array([grp[n,key][field]for n in ns])
    x=get(primary);y=get(primary,'bright')
    alt=np.stack([get('line'),get('catalog')])
    gain=x.sum()-np.max(alt.sum(axis=1));loo=[x.sum()-x[j]-np.max(alt.sum(axis=1)-alt[:,j])for j in range(len(ns))]
    return dict(id=i,variant=v,cycles=len(ns),transits=int(sum((x>=4.5)&(x-y>=4.5))),primary=primary,flat=float(x.sum()),reversal=float(np.sum(x-y)),sine_vs_line=float(np.sum(get('sin0')-get('line'))),delta=float(gain),min_loo=float(min(loo))if len(ns)>1 else 0.)
def draws(blocks,i,draws=4095):
    # Rademacher signs shared at absolute cycle-relative times across all sites,
    # preserving simultaneous cameras and color channels. Fixed 20-min blocks.
    valid=[b for b in blocks if b.use and b.i==i]
    if not valid:return []
    epochs=sorted({b.n for b in valid});primary=valid[0].primary
    rng=np.random.default_rng(45262026+int(i[2:]));out=[]
    for imposed,sign in [('line',1),('catalog',1),(primary,1),(primary,-1)]:
        totals=np.zeros((3,draws));flats=np.zeros(draws);rev=np.zeros(draws)
        for n in epochs:
            groups=defaultdict(list);group=[b for b in valid if b.n==n]
            ticks=np.unique(np.concatenate([np.floor(b.x/20.).astype(int)for b in group]))
            signs=2.*rng.integers(2,size=(len(ticks),draws),dtype=np.int8)-1.
            for b in group:
                a=prepare_ground(b);k=kernel(a,KEYS)
                ix=np.searchsorted(ticks,np.floor(a.x/20.).astype(int))
                true=-sign*b.d*make(a.x,b.centers[imposed][0],b.w,b.h)
                # Null-constrained residuals at the same times, with a common
                # nominal primary signal removed for paired injection checks.
                fit=imposed if imposed in ('line','catalog')and i=='TT088'else primary
                e=a.project(a.y+b.d*make(a.x,b.centers[fit][0],b.w,b.h))
                J=np.zeros((len(e),len(ticks)));J[np.arange(len(e)),ix]=e
                u=-((k.D@true)[:,None]+(k.D@J)@signs)/a.err**2
                A=integrated(k,u);B=integrated(k,u,-1)
                pi=KEYS.index(primary);groups[b.site].append(np.vstack([A,A[pi]-B[pi]]))
            val=np.mean([np.mean(g,axis=0)for g in groups.values()],axis=0)
            totals+=val[:3];flats+=val[KEYS.index(primary)];rev+=val[3]
        delta=totals[0]-np.maximum(totals[1],totals[2])
        out.append(dict(id=i,imposed=imposed,sign=sign,delta=delta,flat=flats,reversal=rev))
    return out
def summarize(blocks,draw_count=4095):
    choose(blocks)
    table=[r for b in blocks for v in (STRESS if b.use else ['regular'])for r in evaluate(b,v)]
    epochs=cluster(table);summary=[metrics(epochs,i,v)for i in IDS for v in STRESS]
    results=[];all_arrays={}
    for i in IDS:
        obs=next(v for v in summary if v['id']==i and v['variant']=='regular')
        for ix,r in enumerate(draws(blocks,i,draw_count)):
            delta=r['delta'];gain=r['reversal']
            for x in ('delta','flat','reversal'):all_arrays[f'{i}_{ix}_{x}']=r[x]
            results.append(dict(id=i,case=ix,imposed=r['imposed'],sign=r['sign'],draws=len(delta),exceed=int(sum(delta>=obs['delta'])),tail=float((1+sum(delta>=obs['delta']))/(len(delta)+1)),q99=np.quantile(delta,.99),median=np.median(delta),gain10=np.mean(delta>=10.),transits=np.mean((r['flat']>=4.5)&(gain>=4.5)),correct_sign=np.mean(gain*r['sign']>0.)))
    main=[m for m in summary if m['variant']=='regular'];v=next(m for m in main if m['id']=='TT088')
    controls=all(r['flat']>=4.5 and r['reversal']>=4.5 for r in main if r['id']!='TT088')
    tails=[r['tail']for r in results if r['id']=='TT088'and r['case']<2]
    decisions=dict(covered=v['cycles']>=2,events=v['transits']>=2,strong=v['delta']>=10.,loo=v['min_loo']>0.,
        stress=all(r['delta']>0. for r in summary if r['id']=='TT088'),controls=controls,
        randomization=len(tails)==2 and max(tails)<.01 and draw_count>=4095)
    decisions['timing_trigger']=all(decisions.values())
    return table,epochs,summary,results,all_arrays,decisions
