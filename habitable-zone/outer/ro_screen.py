"""Frozen stress tests, signed transfers and promotion rule for the RO discovery arms."""
from ro_test import *
def fixed(a,pk,label):
    return dict(mode=label,n=a.n,**coef(a,pk['P']),**project(a,pk))
def stress(store,h,pk,cache):
    ls=listarms(store,h)
    modes=['base','proxy','activity','all_indices','low','adaptive','drift','annual','slow','fast','old','hard','no_rot','frequency','eccentric','red7','red30','red90','qp']
    modes+=['no_cycle','cycle','prior','trendless','drift2','splitrot']if h=='HD'else['quadratic','long','physical','physical_slope','tworot','drift2']
    out=[]
    for mode in modes:
        if mode not in cache:cache[mode]=prepare(h,ls,mode)
        out.append(fixed(cache[mode],pk,mode))
    for pipe in ('tight','loose','equal'):
        if pipe not in cache:cache[pipe]=prepare(h,listarms(store,h,pipe))
        out.append(fixed(cache[pipe],pk,pipe))
    return out
def subsets(store,h,pk,cache):
    ls=listarms(store,h);out=[]
    def add(name,v,opp,role):
        if name not in cache:cache[name]=prepare(h,v)
        a=cache[name]
        if opp:
            if '-'+name not in cache:cache['-'+name]=prepare(h,opp)
            b=cache['-'+name];other=coef(b,pk['P']);pred=project(a,other)
            z=pred['z'];flip=pred['reverse'];oppN=b.n
        else:z=flip=np.nan;oppN=0
        out.append(dict(tag=name,role=role,**fixed(a,pk,'base'),cross_z=z,cross_reverse=flip,other_n=oppN))
    if h=='HD':
        for v in ls:add(v.k,[v],[other for other in ls if other.k!=v.k],'era')
    else:
        v,=ls;D=[r for r in mk()if r['host']=='GJ'and r['role']=='D'];withheld=[r['time']for r in D if r['omit_GG_GP']]
        clean=np.array([nearest(t,withheld)>.02 for t in v.t])
        add('without-GP-GG',[take(v,clean)],None,'calendar')
    if h=='HD':
        concat=np.concatenate([v.t for v in ls])
        borders=np.sort(concat);borders=borders[1:][np.diff(borders)>90.]
    else:borders=np.array([2458400.,2458800.])
    for i in range(len(borders)+1):
        yes=[np.searchsorted(borders,v.t,side='right')==i for v in ls]
        if not any(np.any(k)for k in yes):continue
        other=selected(ls,[~k for k in yes])
        if sum(len(v.t)for v in other)<24:continue
        add('drop-'+str(i),other,None,'drop-season')
    return out
def indicators(store,h,pk):
    out=[]
    for v in listarms(store,h):
        a=prepare(h,[v]);z=np.linalg.qr(a.A@wave(v.t,pk['P']),mode='reduced')[0]
        for key,y in v.act.items():
            w=vec(y)
            if w is None:continue
            r=a.A@w;gain=np.sum((z.T@r)**2)
            stat=np.sqrt(gain*(a.nu-2)/max(r@r-gain,1.e-12))
            c=r@a.r/(np.linalg.norm(r)*np.linalg.norm(a.r))
            out.append(dict(arm=v.k,variable=key,n=a.n,finite=np.mean(np.isfinite(y)),corr=c,Q=stat))
    return out
def evaluate_one(pk,family,power,alt,checks,act,other,ok):
    h=pk['host']
    strong=['proxy','activity','slow','fast','annual','adaptive','frequency','eccentric','red7','red30','red90','qp','tight']
    strong+=['cycle','drift','splitrot']if h=='HD'else['physical_slope','drift','quadratic']
    st=[v for v in alt if v['mode']in strong];y=[v for v in checks if v['role']=='drop-season']
    if h=='HD':
        v=[x for x in checks if x['role']=='era']
        coherence=len(v)==2 and min(x['cross_z']for x in v)>=1.75 and min(x['z']for x in v)>=1.75
    else:
        e,=[x for x in checks if x['role']=='calendar']
        coherence=e['z']>=1.65 and e['k']>=.35*pk['K']
    coarse=h=='HD'or(family['exact_rotation']<=.012 and family['exact_season']<=.0625)
    conditions=dict(known=ok,coarse=coarse,prior=not pk['veto'],mass=0.<pk['m']<=10.,signal=pk['Q']>=5.30,family=family['p_adjusted']<.01,
        robust=min(z['z']for z in st)>=2.75 and min(z['k']for z in st)>.38*pk['K'],
        coherence=coherence,season=len(y)>=3 and min(x['z']for x in y)>2.3,
        alternatives=all(x['gain']>=4. and x['conditional']>=2.8 for x in other if x['rho']>.40 or x['Qother']>=4.5),
        activity=len(act)>1 and not any(x['Q']>=4. and abs(x['corr'])>.25 for x in act),
        coverage=power['R']>=3.25 and power['refit']>=2. and power['phase_max']<.15 and power['bins']>=5)
    return dict(**pk,**family,**power,pass_all=int(all(conditions.values())),failure=' '.join(k for k,v in conditions.items()if not v))
def screen(store,n=NREP):
    out=defaultdict(list);out['controls'],ok=controls(store)
    for h in PLANETS:
        ls=listarms(store,h)
        g={mode:grid(prepare(h,ls,mode))for mode in TRACKS}
        null=nulls(g,n);out['nulls']+=null;exact=discrete(g);out['discrete']+=exact
        ca={};cb={}
        for mode,item in g.items():
            a=item.a;best=peaks(item);out['peaks']+=best
            for pk in best:
                for reason in aliases(a,pk['P']):out['aliases'].append(dict(host=h,track=mode,rank=pk['rank'],P=pk['P'],**reason))
            # Four trial ranks per track, prioritizing the two largest even if previously vetoed.
            review=(best[:2]+[r for r in best[2:]if not r['veto']])[:4]
            for pk in review:
                lead=dict(host=h,track=mode,rank=pk['rank'],test_period=pk['P'])
                p=fap(null,pk['grid'],exact);geo=coverage(a,pk)
                alt=stress(store,h,pk,ca);leave=subsets(store,h,pk,cb);act=indicators(store,h,pk)
                rivals=contenders(a,pk)
                for nm,rows in [('stress',alt),('transfer',leave),('activity',act),('rivals',rivals)]:
                    out[nm]+=[dict(**lead,**r)for r in rows]
                out['verdict'].append(evaluate_one(pk,p,geo,alt,leave,act,rivals,ok[h]))
    return out
