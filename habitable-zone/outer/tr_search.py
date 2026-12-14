"""Reproducible signed discovery screen on the sealed TRAPPIST-S subset only."""
from tr_plan import *
def inject(t0,h,Y,plan):
    base=num(plan['hour']);width=num(plan['width']);Rstar=num(plan['R']);out=[]
    # Fixed-location sensitivity only. The phase, width and sign are known for the injections.
    for rp in [1.0,1.6,2.5]:
        for sign in [1,-1]:
            B=Y.copy()
            if len(h):
                sig=sign*trap((h-base)/width)*(rp*SCALE/Rstar)**2
                B[:,1]-=sig;B[:,3]-=sig
            rows,_=search(t0,h,B,Rstar,centers=np.array([base]),widths=[width])
            z=rows[0]if rows else {}
            out.append(dict(number=plan['number'],day=plan['day'],hour=base,width=width,radius=rp,sign=sign,
                    selected_sign=z.get('sign',0),score=z.get('score',np.nan),valid=z.get('eligible',0),rp=z.get('rp',np.nan),
                    recovered=int(z.get('eligible',0)and z['sign']==sign and z['score']>=6. and abs(z['rp']-rp)<=.35*rp)))
    return out
def controls(scope,t,A):
    nu=scope['number'];t0,h,Y=binning(t,A)
    return dict(number=nu,day=int(t0),measurements=len(t),used_bins=len(h),used_clean=int(np.isfinite(Y[:,3]).sum()),
              duration_hr=round(np.ptp(h),6)if len(h)else 0.),t0,h,Y
def run(code,outdir):
    if not outdir.resolve().is_relative_to(Path.cwd()):raise ValueError('location')
    outdir.mkdir(parents=True,exist_ok=True)
    labels={int(q['number']):q for q in read(R/'scope.csv')}
    plans={int(p['number']):p for p in read(R/'injections.csv')}
    nightly=[];top=[];inj=[];nmodel=0
    for i,data in verified(code):
        q=labels[i];t=np.array([num(z['Time'])for z in data])
        A=np.array([[num(z[k])for k in ALL_FIELDS[4:]]for z in data])
        for night in np.unique(np.floor(t)):
            sel=np.floor(t)==night
            m,t0,h,Y=controls(q,t[sel],A[sel])
            z,N=search(t0,h,Y,num(q['R']));nmodel+=N
            shortlist=peaks(z,N);nightly.append(dict(**m,tries=N,fitted=len(z),eligible=sum(v['eligible']*v['physical']for v in z)))
            top.extend(dict(number=i,day=int(t0),**r)for r in shortlist)
            if str(int(t0))==plans[i]['day']:inj.extend(inject(t0,h,Y,plans[i]))
        print('D',i,'cumulative',len(nightly),nmodel,len(inj),flush=True)
    if len(nightly)!=100 or len(inj)!=54:raise ValueError('scope')
    Ntest=2*nmodel
    for v in top:
        z=v['score']if v['kind']=='vetted'else v['dual']
        v.update(trial_bound_ideal=min(1.,Ntest*float(ndtr(-z))))
    vet=[r for r in top if r['kind']=='vetted']
    opposite=max([r['score']for r in vet if r['sign']==-1]or[0.])
    for v in top:
        v['trigger']=int(v['kind']=='vetted'and v['sign']==1 and v['score']>=6. and v['score']>opposite and v['trial_bound_ideal']<.01)
    top.sort(key=lambda x:(x['kind']!='vetted',-(x['score']if x['kind']=='vetted'else x['dual'])))
    write(outdir/'nightly.csv',nightly);write(outdir/'sensitivity.csv',inj)
    if top:write(outdir/'peaks.csv',top)
    stats=dict(role='TRAPPIST-South signed singleton screen. No period evidence.',targets=len(plans),nights=len(nightly),n=sum(q['measurements']for q in nightly),
          trials=Ntest,dips=sum(v['sign']==1 for v in vet),brightenings=sum(v['sign']==-1 for v in vet),best_bright=opposite,best_dip=max([r['score']for r in vet if r['sign']==1]or[0.]),triggers=sum(x['trigger']for x in top),
          recoveries={str((k,sign)):sum(j['recovered']for j in inj if j['radius']==k and j['sign']==sign)for k in [1.,1.6,2.5]for sign in [1,-1]})
    jwrite(outdir/'summary.json',stats);print(json.dumps(stats,sort_keys=True))
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Supply the discovery SHA-256.')
    if (R/'result').exists():raise FileExistsError('use replay')
    run(sys.argv[1],R/'result')
