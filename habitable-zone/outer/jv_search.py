"""D-only family-wide signed residual tests and phase transfer. No test-arm reader."""
from jv_fit import *
from scipy.optimize import minimize_scalar
NBOOT=8191
FAMILY=17
SEED=1151436
MODES='primary quad rot p125 p117 ecc hpf fixed activity season'.split()
def refine(ls,f,lo,hi):
    # Keep the one preselected maximum. No re-ranking after local refinement.
    ans=minimize_scalar(lambda x:-estimate(ls,1./x)['Q'],method='bounded',bounds=(max(1./POUT,lo),min(1./PIN,hi)),options={'xatol':1.e-13})
    return estimate(ls,1./ans.x)
def sample(ls):
    t=np.hstack([s.t for s in ls]);span=np.ptp(t)
    f=np.linspace(1./POUT,1./PIN,1+math.ceil((1./PIN-1./POUT)*12.*span))
    return grid(ls,1./f),span,f
def peaks(g,f,span):
    extrema=[]
    for i in np.argsort(-g.sig):
        if any(abs(f[i]-v['grid_f'])*span<1. for v in extrema):continue
        sjan=1./365.25
        fit=refine(g.ls,f[i],f[i]-(f[1]-f[0]),f[i]+(f[1]-f[0]))
        fit.update(rank=len(extrema)+1,grid_f=f[i],grid_Q=g.sig[i])
        extrema.append(fit)
        if len(extrema)==12:break
    return extrema
def nulls(g,count=NBOOT):
    # Whitened null residuals, leverage adjustment and span-wide common blocks.
    z=np.hstack([s.z/np.sqrt(np.clip(1.-np.sum(s.q*s.q,axis=1),.15,1.))for s in g.ls])
    t=np.hstack([s.t for s in g.ls]);out=[]
    rng=np.random.default_rng(SEED)
    for w in (0,7,28):
        vals=[]
        starts=np.cumsum([0]+[len(a.t)for a in g.ls]);pos=np.unique(np.floor((t-t.min())/max(w,1)),return_inverse=True)[1]
        for i in range(0,count,192):
            n=min(192,count-i)
            if w:
                x=z[None,:]*(rng.integers(0,2,size=(n,pos.max()+1))*2.-1.)[:,pos]
            else:
                x=np.empty((n,len(t)))
                for a,b in zip(starts[:-1],starts[1:]):
                    v=np.broadcast_to(z[a:b],(n,b-a))
                    x[:,a:b]=rng.permuted(v,axis=1)
            # Reprojection against the null is implicit in the orthogonal trigonometric grid.
            vals.extend(np.sqrt(np.max((x@g.c)**2+(x@g.d)**2,axis=1)))
        vals=np.array(vals);p=(1+np.count_nonzero(vals>=np.max(g.sig)))/(len(vals)+1)
        out.append(dict(block_days=w,N=len(vals),Q=np.max(g.sig),P99=np.quantile(vals,.99),P999=np.quantile(vals,.999),maximum=vals.max(),p=p,family=min(1.,p*FAMILY)))
    return out
def alias(p,span):
    tests=[]
    for name,base in [('rotation117',117.6),('rotation125',125.),('rotation140',140.),('long',PLANET),('radio',RADIO),
                      ('moon',29.530588),('sidereal_month',27.32166),('short_QR',28.62993),('sampling',365.25)]:
        for k in range(1,7 if name.startswith('rotation')else 4 if name in ['long','radio']else 2):
            for y in range(-2,3):
                for day in [0.,1.,1.0027379,-1.,-1.0027379]:
                    f=abs(k/base+day+y/365.25)
                    if f<=0:continue
                    tests.append(dict(name=name,P0=base,harmonic=k,year_alias=y,day_alias=day,P_alias=1./f,dF_T=abs(f-1./p)*span))
    for x in tests:
        x['direct']=int(x['name']!='short_QR' and x['year_alias']==0 and x['day_alias']==0. and (not x['name'].startswith('rotation') or x['harmonic']<=4))
    return sorted(tests,key=lambda x:x['dF_T'])
def shared(ls,ref):
    p=ref['P'];d=vec(ref);rows=[]
    for i,a in enumerate(ls):
        q=estimate([a],p);other=ls[:i]+ls[i+1:];m=estimate(other,p)
        pred=projection(a,p,vec(m))
        u=projection(a,p,d)
        rows.append(dict(inst=a.s.name,n=len(a.t),jitter=a.j,Q=q['Q'],K=q['K'],Kerr=q['Kerr'],phi=q['phi'],direction_z=u['z'],outside_Q=m['Q'],
                         learn_phi=m['phi'],phase_diff=(q['phi']-m['phi']+.5)%1.-.5,**pred))
    return rows
def diagnostics(ls,ref):
    p=ref['P'];d=vec(ref);rows=[];season=[]
    for a in ls:
        s=a.s
        for key,v in s.act.items():
            keep=np.isfinite(v)
            if sum(keep)<15 or np.nanstd(v)<1.e-10:continue
            q=clipped(s,keep);q.y=(v[keep]-np.median(v[keep]))/np.std(v[keep]);q.e=np.zeros(len(q.t));q.name='DIAGNOSTIC'
            w=arm(q)
            r=estimate([w],p)
            rows.append(dict(inst=s.name,diagnostic=key,N=sum(keep),Q=r['Q'],**projection(w,p,d)))
        for segment,b in enumerate(np.array_split(np.arange(len(s.t)),2)):
            if len(b)<8:continue
            w=arm(clipped(s,b))
            season.append(dict(inst=s.name,part=segment,n=len(b),tmin=min(w.t),tmax=max(w.t),**projection(w,p,d)))
    return rows,season
def stress(tables,ref):
    rows=[];p=ref['P']
    for key in MODES+['ccf','rawIR','rawDR','minus','equal']:
        mode=key if key in MODES else 'primary'
        ir={'ccf':'ccf','minus':'minus','equal':'equal','rawIR':'raw'}.get(key,'primary')
        dr={'rawDR':'raw','equal':'equal'}.get(key,'primary')
        if ('IR',ir)not in tables or ('DR1',dr)not in tables:continue
        ls=[arm(packed(tables[x,u]),mode)for x,u in [('DR1',dr),('HN','equal'if key=='equal'else 'primary'),('IR',ir)]]
        q=estimate(ls,p)
        rows.append(dict(mode=key,phase_change=(q['phi']-ref['phi']+.5)%1.-.5,IRz=projection(ls[2],p,vec(ref))['z'],**q))
    return rows
def influence(ls,ref):
    rows=[];p=ref['P'];v=vec(ref)
    for j,a in enumerate(ls):
        for i in range(len(a.t)):
            b=arm(clipped(a.s,np.arange(len(a.t))!=i))
            q=estimate(ls[:j]+[b]+ls[j+1:],p)
            rows.append(dict(inst=a.s.name,excluded_bjd=a.t[i],phase_change=(q['phi']-ref['phi']+.5)%1.-.5,Q=q['Q'],K=q['K']))
    return rows
def injections(g,span,null):
    freq=np.linspace(1./POUT,1./PIN,13)[1:-1]
    results=[]
    for f in freq:
        p=1./f
        w=np.vstack([basis(x,[p])for x in g.ls])
        for phi in np.arange(8)/16.:
            r=w@np.array([np.cos(2*np.pi*phi),np.sin(2*np.pi*phi)])
            for sign in (-1.,1.):
                for mass in [1.,3.,5.,10.]:
                    v=(sign*mass*unitK(p))*r
                    results.append((p,phi,sign,mass,v))
    z=np.stack([x[-1]for x in results])+g.z
    trial=(z@g.c)**2+(z@g.d)**2
    k=np.argmax(trial,axis=1);q=np.sqrt(trial[np.arange(len(z)),k]);out=[]
    for m in [1.,3.,5.,10.]:
        for s in (-1.,1.):
            pick=np.array([v[2]==s and v[3]==m for v in results])
            real=np.array([v[0]for v in results]);good=abs(1./g.p[k]-1./real)*span<=.5
            out.append(dict(mass=m,sign=int(s),N=sum(pick),frequency_hits=sum(good&pick),Q6_hits=sum(good&pick&(q>=6.)),strong_hits=sum(good&pick&(q>=max(x['maximum']for x in null))),median_grid_Q=np.median(q[pick])))
    return out
def scan(tables,N=NBOOT):
    ls=[arm(packed(tables[k,'primary']))for k in ['DR1','HN','IR']]
    g,span,f=sample(ls)
    maxima=peaks(g,f,span);top=maxima[0];p=top['P']
    null=nulls(g,N)
    cross=shared(ls,top);act,season=diagnostics(ls,top);tests=stress(tables,top)
    leave=influence(ls,top);alternatives=alias(p,span)
    positive=[]
    for name,pipe in tables:
        if name=='ctrl':positive.extend(dict(reduction=pipe,**x)for x in controls(packed(tables[name,pipe])))
    old=recurring()
    # A direct overlap is ineligible. A weaker alias requires all three independent signs.
    direct=min(x['dF_T']for x in alternatives if x['direct'])
    weaker=alternatives[0]['dF_T']<=1.
    window=[]
    for a in ls:
        t=a.t-EPOCH
        for k,base in [('candidate',1./p),('year',1./365.25),('day',1.),('moon',1./29.530588),('rotation',1./140.)]:
            ph=np.mod(t*base,1.)
            window.append(dict(inst=a.s.name,feature=k,freq=base,amplitude=abs(np.exp(2j*np.pi*ph).mean()),max_phase_gap=max(np.diff(np.r_[np.sort(ph),np.min(ph)+1.]))))
    preexisting=[]
    for mode in ['long','primary']:
        a=[arm(x.s,mode)for x in ls]
        for pp in ([389.7, 117.6,125.,140.] if mode=='long' else [2.018,28.62993,117.6,125.,140.,70.,29.530588]):
            preexisting.append(dict(mode=mode,**estimate(a,pp)))
    for u in np.unique(np.ravel([[abs(1./p+x),abs(1./p-x)] for x in [1.,1.0027379,1./365.25,2./365.25,1./29.530588]])):
        if u>0:preexisting.append(dict(mode='alias',**estimate(ls,1./u)))
    c=positive[0];narrow=next(x for x in tests if x['mode']=='rot')
    rules=dict(N=min(x['n']for x in cross)>=24 and cross[2]['n']>=40 and c['n']>=14,
               known436=c['z']>=2.5 and 5.<c['amplitude']<32.,known687=min(a['z']for a in old)>=3.,
               peak=top['grid_Q']>=6.,family=max(z['family']for z in null)<.01,
               hz=PIN<p<POUT and top['msini']<=10.,influence=min(x['Q']for x in leave)>=.80*top['Q'],
               transfer=sum(z['z']>2. for z in cross)>=2 and min(z['z']for z in cross)>-1.,
               season=min(z['z']for z in season)>-2.5,
               stability=min(z['Q']for z in tests if z['mode']in MODES)>=.70*top['Q']and max(abs(z['phase_change'])for z in tests if z['mode']in MODES)<=.15,
               diagnostics=max((z['Q']for z in act),default=0.)<4.,
               direct=direct>1.,alias=(not weaker or (min(z['z']for z in cross)>1.5 and narrow['Q']>.85*top['Q'])),
               competitors=max(x['Q']for x in preexisting if x['mode']=='alias')<top['Q'])
    adv=all(rules.values())
    return dict(peaks=maxima,controls=positive,transfer=cross,control687=old,alternatives=alternatives[:24],diagnostics=act,window=window,competitors=preexisting,
                segments=season,stress=tests,influence=leave,null=null,eligibility=[dict(span=span,frequencies=len(f),boot=N,family_hosts=FAMILY,**{k:int(v)for k,v in rules.items()},advance=int(adv))],
                injections=injections(g,span,null))
def process(code):
    data=opened(code);tables,stats=nightly(data);res=scan(tables)
    out=JV/'D_results';out.mkdir(exist_ok=True)
    for k,r in dict(summary=stats,**res).items():
        f=out/(k+'.csv')
        if not f.exists():write(f,r)
        elif read(f)!=[{a:str(v)for a,v in b.items()}for b in r]:raise ValueError('replay '+k)
    print(res['peaks'][0]);print(res['eligibility'][0]);print('Control',res['controls'][0])
if __name__=='__main__':
    process(sys.argv[1])
