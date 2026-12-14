"""Discovery-only scoring with fixed real controls and paired signed sensitivity checks."""
from uf_search import *

def fixed(vs,p,c,h,r,s=1):
    return controls([bank(v,h)for v in vs],p,c,r,s)

def phase_agreement(row,vs,p,c,h):
    period=row['period'];epoch=row['t0']
    if abs((period-p)/p)>.005:return False
    for v in vs:
        for t in [v['t'][0],v['t'][-1]]:
            event=c+p*round((t-c)/p)
            if abs((event-epoch+.5*period)%period-.5*period)>h:return False
    return True

def sensitivity(vs,pars,tic):
    r,m,lo,hi=pars
    tests=[]
    for radius,pow0,phi in [(1.6,.18,.21),(2.35,.18,.21),(2.35,.41,.59)]:
        p=lo*(hi/lo)**pow0;c=vs[0]['t'][0]+p*phi
        h=.8*1.8149*r*(p/m)**(1./3.)/24.
        depth=(radius/RATIO/r)**2
        for s in [1,-1]:
            add=[]
            for v in vs:
                u=((v['t']-c+.5*p)%p-.5*p)/h
                y=v['y']-s*depth*integrated(u,v['dt']/h)[:,None]
                add.append(dict(v,y=y))
            t=fixed(add,p,c,h,r,s)
            tests.append(dict(tic=tic,sign=s,injected=radius,power=pow0,hours=24*h,**t,recovery=not t['failed']))
    return tests

def run(code,folder,out):
    records=load(code,folder)
    if out.exists()or not out.resolve().is_relative_to(Path.cwd()):raise ValueError('fresh output')
    out.mkdir(parents=True)
    index=json.loads((Q/'controls.json').read_bytes())['retrospective']
    targets=read(Q/'roster.csv')
    plan={int(q['tic']):tuple(num(q[k])for k in ('radius','mass','inner','outer'))for q in targets}
    positive=[];cf=[];cv=[];obs=[];by_tic={};skips=[]
    for tic in list(CTRL)+list(plan):
        vs=[]
        for x,A,z in records.get(tic,[]):
            v=prep(x,A)
            printed_tic=num(z['properties']['tic_header'],0.)
            if printed_tic>0 and int(printed_tic)!=tic:v=None
            obs.append(dict(tic=tic,sector=int(x['sector']),role=x['role'],tic_header=z['properties']['tic_header'],
                       count=len(v['t'])if v else 0,ap_hour_ppm=v['noise'][0]*1.e6*np.sqrt(v['dt']*24.)if v else '',
                       psf_hour_ppm=v['noise'][1]*1.e6*np.sqrt(v['dt']*24.)if v else '',hash=z['sha256']))
            if v:vs.append(v)
        if len(vs)==len(CTRL.get(tic,PLAN.get(tic,())[:2])):by_tic[tic]=vs
        else:skips.append(tic)
    write(out/'observations.csv',obs)
    for ref in index:
        tic=int(ref['tic'])
        if tic not in by_tic:continue
        vs=by_tic[tic];p,c,h,r=ref['P'],ref['E'],ref['hours']/24.,float(ref['star']['rad'])
        t=fixed(vs,p,c,h,r)
        results,vol=study(vs,4.,27.,r)
        truth=[q for q in results if q['sign']==1 and phase_agreement(q,vs,p,c,h)]
        ok=bool(t['n']>=3 and t['z']>=5 and t['z_psf']>=2)
        row=dict(tic=tic,control=ref['name'],fixed=t,inverted=-t['z'],gate=ok,blind_max=(results[0]['z']if results else None),matched=len(truth),blind_z=(truth[0]['z']if truth else None))
        positive.append(row);cf.extend(dict(tic=tic,**q)for q in results);cv.extend(dict(tic=tic,**q)for q in vol)
        print('control',tic,round(t['z'],4),round(t['z_psf'],4),t['n'],ok,len(truth),flush=True)
    ok=bool(len(positive)==2 and any(t['gate']for t in positive))
    jwrite(out/'control.json',dict(rows=positive,grid=cv,peaks=cf))
    fits=[];volume=[];injections=[]
    for tic,pars in plan.items():
        if tic not in by_tic:continue
        r,m,lo,hi=pars;vs=by_tic[tic]
        a,v=study(vs,lo,hi,r)
        fits.extend(dict(tic=tic,**q)for q in a)
        volume.extend(dict(tic=tic,**q)for q in v)
        injections.extend(sensitivity(vs,pars,tic))
        print('discovery',tic,len(a),sum(q['examined']for q in v),round(a[0]['z'],4)if a else None,flush=True)
    if not volume or not fits:raise ValueError('unusable')
    trial=sum(t['bound']for t in volume)
    bright=family(fits,trial)
    for t in fits:t['promote']=bool(t['qualified'] and ok)
    fits.sort(key=lambda t:-t['z'])
    write(out/'trials.csv',volume);write(out/'peaks.csv.gz',fits);write(out/'injections.csv',injections)
    def best(s):
        return next(({k:t[k]for k in ['tic','period','t0','hours','z','z_psf','positive','drop','radius','failed']}for t in fits if t['sign']==s),None)
    z=dict(allocation=code,skips=skips,calibration=ok,examined=sum(t['examined']for t in volume),signed_grid=trial,
           retained=len(fits),best_dip=best(1),best_bright=best(-1),eligible_bright=bright,
           promotions=[r for r in fits if r['promote']],injections=[dict(radius=r,sign=s,passages=sum(x['recovery']for x in injections if x['injected']==r and x['sign']==s),total=sum(1 for x in injections if x['injected']==r and x['sign']==s))for r in (1.6,2.35)for s in (1,-1)])
    jwrite(out/'summary.json',z);print(json.dumps(z)[:1800])
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Supply discovery release digest')
    run(sys.argv[1],DATA,Q/'screen')
