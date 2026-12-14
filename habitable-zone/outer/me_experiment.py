"""Evaluate the prospectively sealed family, both signs and four controls."""
from me_tess import *
from me_filter import *
from collections import defaultdict
def group(rows,k='tic'):
    d=defaultdict(list)
    for r in rows:d[r[k]].append(r)
    return d
def rank(score,null):
    return (1.+np.count_nonzero(null>=score))/(len(null)+1.)
def report(r,events,score,empirical,family,tests):
    prior=r['role']=='retrospective'
    main=[v for v in events if v['phase']==0.]
    half=[v for v in events if v['phase']==.5]
    u=combine(main);ss=combine(main,'s');offset=combine(half)
    if u['n']>=2 and u['n2']>=2 and u['dominance']<=.80:
        if not math.isclose(max(0.,u['z']),score,abs_tol=1.e-6):raise ValueError(('permutation identity',r['which']))
    elif score!=0.:raise ValueError(('edge inconsistency',r['which']))
    per_family=rank(score,family)if not prior else 1.
    adjusted=min(1.,tests*empirical)
    rel=u['depth']/float(r['depth_ppm'])
    ok=(u['z']>=7. and u['n3']>=2 and u['dominance']<=.8 and u['loo']>=2.8 and ss['z']>=4. and .40<=rel<=1.75 and u['chi']<=4. and abs(offset['z'])<4. and abs(u['odd_z'])<4. and u['worst']>-4.)
    if prior:status='calibration recovered' if u['n']>=1 and u['z']>=7. and ss['z']>=4. else 'calibration missed'
    elif u['n']<2:status='insufficient'
    elif ok and adjusted<=.01 and per_family<=.01:status='repeat'if int(r['sign'])==1 else'mirror repeat'
    else:status='failed'
    return dict(which=r['which'],tic=r['tic'],obj=r['obj'],role=r['role'],sign=r['sign'],status=status,period=r['period'],radius_proxy=r['r_proxy'],scheduled=len(main),precise=sum(v['precise']for v in main),depth_ratio=rel,half_n=offset['n'],half_z=offset['z'],sap_z=ss['z'],sap_depth=ss['depth'],raw_p=empirical,bonf_p=adjusted,family_p=per_family,eligible=int(ok),statistic=score,**u)
def trial(code):
    lock,files=verify(code)
    forecast=getcsv('derived/forecast.csv')
    byid=group(forecast);data=group(files)
    if set(byid)!=set(data):raise ValueError('incomplete observations')
    tests=sum(r['role']=='prospective'for r in forecast)
    if tests!=166:raise ValueError('family size')
    events=[];saved={};maxs=np.zeros(NROT)
    for t,rs in byid.items():
        use=rs[0]['role']=='prospective'
        if any(r['role']!=rs[0]['role']for r in rs+data[t]):raise ValueError('role conflict')
        a={r['which']:accum(1+NROT if use else 1)for r in rs}
        for req in data[t]:
            m,x=read(req);b=setup(*x)
            if b is None:raise ValueError('no usable observations')
            ev=segment(b,m,rs,a,permute=use)
            events.extend(ev)
        for k,item in a.items():
            scores=outcome(item)
            if use:
                np.maximum(maxs,scores[1:],out=maxs)
                saved[k]=(scores[0],rank(scores[0],scores[1:]))
            else:saved[k]=(scores[0],1.)
        print(t,rs[0]['role'],len(rs),len(data[t]),len(events),flush=True)
    indexed=group(events,'which')
    out=[]
    for r in forecast:
        k=r['which'];val,empirical=saved[k]
        out.append(report(r,indexed[k],val,empirical,maxs,tests))
    write('test/outcomes.csv',out);write('test/events.csv.gz',events)
    put(TR/'family.f8.gz',gzip.compress(maxs.astype('<f8').tobytes(),mtime=0))
    print('statuses',Counter((x['sign'],x['status'])for x in out),flush=True)
    for mode in ['prospective','retrospective']:
        for x in sorted([x for x in out if x['role']==mode],key=lambda r:-r['z'])[:10]:
            print(x['which'],x['tic'],x['status'],x['sign'],round(float(x['period']),6),x['n'],x['n3'],round(x['z'],2),round(x['sap_z'],2),round(x['depth_ratio'],2),x['bonf_p'],x['family_p'],flush=True)
if __name__=='__main__':trial(sys.argv[1])
