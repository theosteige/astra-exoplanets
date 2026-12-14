"""Leave-facility, activity, alias, temporal-coherence and red-noise challenges in D only."""
from op_test import *
def rivals(a,pk):
    q=[];f=1./pk['P'];swap=1./np.ptp(a.t)
    options=[('D%d/Y%d'%(d,y),abs(f+d*1.0027379093+y/Y))for d in (-1,0,1)for y in (-2,-1,0,1,2)if d or y]
    options.extend([('h%.2f'%u,f*u)for u in (.5,2.)])
    options.extend([('month',1./29.53058885),('sidereal-month',1./27.32166),('year',1./365.25)])
    for y in (52.65552655,79.79512870,55.13087,55.32,48.,59.73639,26.8638,36.3359,40.6203):
        options.append(('past-%.4f'%y,1./y))
    for label,x in options:
        if x<.0005 or abs(f-x)<.9*swap:continue
        values=[coef(a,1./ff)for ff in x+np.linspace(-.45,.45,11)*swap]
        best=max(values,key=lambda r:r['Q']);P=best['P']
        t1=wave(a.t,P);z=a.A@t1
        u=a.A@(wave(a.t,pk['P'])@unit(pk))
        q0=np.linalg.qr(z,mode='reduced')[0];rho=np.linalg.norm(q0.T@u)/np.linalg.norm(u)
        v=u-q0@(q0.T@u);r=a.r-q0@(q0.T@a.r);beta=v@r/(v@v)
        sig=np.sqrt((r-v*beta)@(r-v*beta)/((a.nu-3)*(v@v)))
        q.append(dict(competitor=label,P2=P,Q2=best['Q'],dQ2=pk['Q']**2-best['Q']**2,rho=rho,unique=beta/sig))
    return q
def activity(v,p):
    t=v.t;x=(t-t.mean())/np.ptp(t)
    G=np.column_stack([np.ones_like(x),x,*wave(t,ROT).T,*wave(t,ROT/2.).T])
    if len(t)>60:G=np.column_stack([G,*wave(t,Y).T])
    q=np.linalg.qr(G,mode='reduced')[0]
    w=wave(t,p);w=w-q@(q.T@w);z=np.linalg.qr(w,mode='reduced')[0]
    out=[]
    for name,value in v.act.items():
        a=vec(value)
        if a is None:continue
        r=a-q@(q.T@a);gain=np.sum((r@z)**2)
        frac=gain/max(r@r,1.e-10);Q=np.sqrt((len(t)-G.shape[1]-2)*frac/max(1.e-10,1.-frac))
        ry=v.y-q@(q.T@v.y);corr=r@ry/max(np.linalg.norm(r)*np.linalg.norm(ry),1.e-10)
        out.append(dict(inst=v.k,name=name,P=p,coverage=np.mean(np.isfinite(value)),Q=Q,corr=corr))
    return out
def challenged(a,pk,name):
    fit=coef(a,pk['P'])
    return dict(mode=name,n=a.n,**fit,**project(a,pk))
def compare(store,key,pk,basefit):
    p=pk['P'];r=[]
    for mode in ['base','low','adaptive','rot48','rot55','alternative','rich','harmonics','activity','quadratic','seasonal','fixed','omit','red7','red30','red90','qp']:
        tag=key,mode
        if tag not in basefit:basefit[tag]=prepare(arms(store,key),mode)
        r.append(challenged(basefit[tag],pk,mode))
    for pipe in ['equal','loose','tight','flat']:
        tag=key,pipe
        if tag not in basefit:basefit[tag]=prepare(arms(store,key,pipe))
        r.append(challenged(basefit[tag],pk,pipe))
    return r
def splits(store,pk,cache):
    p=pk['P'];out=[];als=arms(store,'union')
    def aux(name,ls):
        if name not in cache:cache[name]=prepare(ls)
        return cache[name]
    for v in als:
        a=aux(v.k,[v]);subset=aux('-'+v.k,[u for u in als if u.k!=v.k]);q=coef(subset,p)
        z=project(a,q)
        out.append(dict(role='facility',test=v.k,other_Q=q['Q'],other_z=project(subset,pk)['z'],**challenged(a,pk,'direct'),cross_z=z['z'],cross_flip=z['reverse']))
    for first,second in [('SJA','VN'),('VN','SJA')]:
        a=aux(first,arms(store,first));sub=aux(second,arms(store,second));q=coef(sub,p);z=project(a,q)
        out.append(dict(role='pool',test=first,other_Q=q['Q'],other_z=project(sub,pk)['z'],**challenged(a,pk,'direct'),cross_z=z['z'],cross_flip=z['reverse']))
    if 'halves'not in cache:
        t0=np.median(np.concatenate([v.t for v in als]));halves=[]
        for side in [False,True]:
            ls=[take(v,(v.t>t0)==side)for v in als if np.sum((v.t>t0)==side)>=26]
            halves.append(prepare(ls))
        cache['halves']=halves
    for i,name in enumerate(('early','late')):
        a=cache['halves'][i];sub=cache['halves'][1-i];q=coef(sub,p);z=project(a,q)
        out.append(dict(role='time',test=name,other_Q=q['Q'],other_z=project(sub,pk)['z'],**challenged(a,pk,'direct'),cross_z=z['z'],cross_flip=z['reverse']))
    return out
def independent_seasons(a,pk):
    w=a.A@(wave(a.t,pk['P'])@unit(pk));r=a.r
    labels=np.floor((a.t-2457450.)/Y).astype(int);out=[]
    for k in sorted(set(labels)):
        m=labels==k
        out.append(dict(season=k,n=np.sum(m),score=w[m]@r[m]/np.linalg.norm(w),weight=w[m]@w[m]/(w@w),drop_z=w[~m]@r[~m]/np.linalg.norm(w[~m])/pk['noise']))
    return out
def judge(pk,pr,clock,st,sp,act,rv,year,ok):
    hard=[x for x in st if x['mode']in ['adaptive','rot48','rot55','alternative','activity','red7','red30','red90','qp','rich','fixed','seasonal','tight','equal']]
    solo=[x for x in sp if x['role']=='facility'];pool=[x for x in sp if x['role']=='pool'];split=[x for x in sp if x['role']=='time']
    gates=dict(control=ok,zone=COMMON[0]<pk['P']<COMMON[1],mass=0<pk['m']<=10.,prior=not pk['veto'],signal=pk['Q']>=5.8,
        grid_p=pr['p_adjusted']<.01,profile=min(x['z']for x in hard)>=3. and min(x['k']for x in hard)>.40*pk['K'],
        instruments=sum(x['cross_z']>=2. for x in solo)>=2 and min(x['z']for x in solo)>-1.5 and min(x['other_z']for x in solo)>=3.,
        pools=min(x['cross_z']for x in pool)>=1.75,times=min(x['cross_z']for x in split)>=1.5,
        years=min(x['drop_z']for x in year)>=3.,alias=all(x['dQ2']>4. and x['unique']>=3. for x in rv if x['rho']>.40 or x['Q2']>4.5),
        activity=not any(x['Q']>=4. and abs(x['corr'])>=.25 for x in act),
        test=clock['z20']>=3. and clock['phase_max']<.15 and clock['bins']>=5)
    return dict(**pk,**pr,**clock,pass_all=int(all(gates.values())),failure=' '.join(k for k,v in gates.items()if not v))
def screen(store,count=NDRAW):
    b,old,ok=controls(store);grids={tag:grid(prepare(arms(store,tag)))for tag in TRACKS}
    table=defaultdict(list);table['planet_b']=b;table['control_g687']=old
    sim=nulls(grids,count);table['nulls']=sim;cache={};fits={}
    for tag,g in grids.items():
        best=peaks(g,tag);table['peaks']+=best
        for pk in best:
            for v in aliases(g.a,pk['P']):table['aliases'].append(dict(track=tag,rank=pk['rank'],P=pk['P'],**v))
        for pk in [v for v in best if v['rank']<=2 or v in [x for x in best if not x['veto']][:4]]:
            key=dict(track=tag,rank=pk['rank'],trial_period=pk['P'])
            pr=fap(sim,pk['grid']);clock=confidence(g.a,pk)
            st=compare(store,tag,pk,fits);sp=splits(store,pk,cache);rv=rivals(g.a,pk);year=independent_seasons(g.a,pk)
            act=[x for v in arms(store,'union')for x in activity(v,pk['P'])]
            for name,q in [('stress',st),('transfer',sp),('rivals',rv),('seasons',year),('indicators',act)]:table[name]+=[dict(**key,**x)for x in q]
            table['verdict'].append(judge(pk,pr,clock,st,sp,act,rv,year,ok))
    return table
