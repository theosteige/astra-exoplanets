"""Process and challenge the selected D-only peaks on both stars."""
from xr_test import *
from functools import lru_cache
def fitted(a,pk,label):
    return dict(model=label,n=a.n,**coef(a,pk['P']),**project(a,pk))
def stress(store,h,pk,cache):
    out=[];ls=arms(store,h)
    tests='base proxy full published physical uncertainty low adaptive drift arm_drift annual solar no_rot slow fast split_rot hard eccentric activity no_slope red7 red30 red90 qp coherent'.split()
    tests+=['no_e','activity_only','circular']if h=='164'else['no_cycle','cycle','shortcycle','third']
    for name in tests:
        if name not in cache:cache[name]=prepare(h,ls,'uncertain'if name=='uncertainty'else name)
        out.append(fitted(cache[name],pk,name))
    for name in ('equal','tight','loose','median'):
        if name not in cache:cache[name]=prepare(h,arms(store,h,name))
        out.append(fitted(cache[name],pk,name))
    return out
def transfer(store,h,pk,cache):
    out=[];ls=arms(store,h);parts=sources(ls,h)
    def add(label,subset,other,role):
        if label not in cache:cache[label]=prepare(h,subset)
        a=cache[label]
        if other:
            if '-'+label not in cache:cache['-'+label]=prepare(h,other)
            u=cache['-'+label];fit=project(a,coef(u,pk['P']))
            cross_z=fit['z'];cross_reverse=fit['reverse']
        else:cross_z=np.nan;cross_reverse=np.nan
        out.append(dict(tag=label,role=role,**fitted(a,pk,'base'),cross_z=cross_z,cross_reverse=cross_reverse))
    for name in ('hires','external'):
        add(name,parts[name],parts['external'if name=='hires'else'hires'],'instrument')
    for i,v in enumerate(ls):
        add(v.k,[v],[s for s in ls if s.k!=v.k],'era')
    add('modern',[v for v in ls if v.k!='K'],None,'modern')
    t=np.sort(np.concatenate([v.t for v in ls]));starts=t[1:][np.diff(t)>90.]
    for i in range(len(starts)+1):
        masks=[np.searchsorted(starts,v.t,side='right')!=i for v in ls]
        if all(np.all(z)for z in masks):continue
        retained=[take(v,m)for m,v in zip(masks,ls)if np.count_nonzero(m)>=12]
        if sum(len(v.t)for v in retained)<32:continue
        add('minus'+str(i),retained,None,'without season')
    return out
def indicators(store,h,pk):
    out=[];ls=arms(store,h)
    for v in ls:
        a=prepare(h,[v]);g=a.A@wave(v.t,pk['P']);Q=np.linalg.qr(g,mode='reduced')[0]
        for key,y in v.act.items():
            z=vec(y)
            if z is None:continue
            r=a.A@z;gain=np.sum((Q.T@r)**2);den=np.linalg.norm(r)*np.linalg.norm(a.r)
            if den<=1.e-10:continue
            corr=r@a.r/den;stat=np.sqrt(max(0.,gain*(a.nu-2)/max(r@r-gain,1.e-12)))
            out.append(dict(arm=v.k,variable=key,n=a.n,finite=np.mean(np.isfinite(y)),Q=stat,corr=corr))
    return out
def decision(pk,stats,power,variants,split,act,others,controls):
    h=pk['host']
    required='base proxy adaptive annual published eccentric uncertainty drift slow fast tight red7 red30 red90 qp coherent'.split()
    required+=['no_e','activity_only']if h=='164'else['cycle','shortcycle','third']
    tests=[v for v in variants if v['model']in required]
    if len(tests)!=len(required):raise ValueError('stress coverage')
    inst=[q for q in split if q['role']=='instrument'];season=[q for q in split if q['role']=='without season']
    modern,=[q for q in split if q['role']=='modern']
    h1,h2=sorted(inst,key=lambda q:q['tag'])
    # HIRES and APF or HARPS differ greatly in cadence. Require positive bidirectional transfer.
    instruments=h1['cross_z']>=(1.4 if h=='164'else .75)and h2['cross_z']>=1.4 and min(q['z']for q in inst)>1.
    calendar=(power['R']>=3.25 and power['R_refit']>=2.2 and power['R_red']>=1.8 and power['R_bins']>=5 and power['sigma_phase']<.15)
    check=dict(controls=controls,prior=not pk['veto'],mass=0.<pk['m']<=10.,signal=pk['Q']>=5.30,family=stats['adjusted']<.01,
        stress=min(v['z']for v in tests)>=2.75 and min(v['k']for v in tests)>.35*pk['K'],
        transfer=instruments and modern['z']>=3.,season=len(season)>=4 and min(v['z']for v in season)>2.3,
        alternatives=all(v['conditional']>=2.8 and v['gain']>=4. for v in others if v['rho']>.40 or v['Qother']>=4.5),
        activity=len(act)>=2 and not any(v['Q']>=4. and abs(v['corr'])>.25 for v in act),calendar=calendar)
    return dict(**pk,**stats,**power,strict_prior=int(not(pk['veto']or pk['internal'])),pass_strict=int(all(check.values())and not pk['internal']),pass_all=int(all(check.values())),failure=' '.join(k for k,v in check.items()if not v))
def screen(store,cal,n=NREP):
    out=defaultdict(list);out['controls'],ok=control(store)
    for h in ARM:
        gs={name:grid(prepare(h,arms(store,h),name))for name in TRACKS}
        null=nulls(gs,n);out['nulls']+=null
        tables={k:np.array([r['maximum']for r in null if r['model']==k])for k in TAGS}
        ca={};cb={}
        for name,g in gs.items():
            best=peaks(g);out['peaks']+=best
            for pk in best:
                alias=aliases(g.a,pk['P'])
                for item in alias:out['aliases'].append(dict(host=h,track=name,rank=pk['rank'],test_period=pk['P'],**item))
            review=(best[:2]+[r for r in best[2:]if not r['veto']])[:4]
            for pk in review:
                geo=coverage(g.a,pk,cal);stats=fap(tables,pk['grid'])
                alt=stress(store,h,pk,ca);split=transfer(store,h,pk,cb)
                activity=indicators(store,h,pk);adversary=rivals(g.a,pk)
                for tag,rows in [('stress',alt),('transfer',split),('activity',activity),('rivals',adversary)]:
                    out[tag]+=[dict(host=h,track=name,rank=pk['rank'],test_period=pk['P'],**x)for x in rows]
                out['verdict'].append(decision(pk,stats,geo,alt,split,activity,adversary,ok[h]))
    return out
