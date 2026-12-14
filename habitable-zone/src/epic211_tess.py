"""Sealed S72 test. Replaying with saved receipts verifies archive bytes."""
from epic211_archive import *
from get_lc import read
def mad(y):
    return np.median(abs(y-np.median(y)))*1.4826022185
def observations(tic):
    cfg=check()
    file=RAW/'tess'/f'{tic}.npz'
    if file.exists():
        with np.load(file)as z:return {k:z[k]for k in z.files if k!='meta'},json.loads(z['meta'].tobytes())
    start=now()
    assert start>cfg['utc']
    report=R/'tess.json'
    expected=json.loads(report.read_bytes())['receipts'][str(tic)]['sha256'] if report.exists()else None
    data,meta=read(tic,72,fn(tic),expected=expected)
    meta.update(start=start,plan=sha(PLAN))
    buf=io.BytesIO()
    np.savez_compressed(buf,meta=np.frombuffer(emit(meta),dtype='u1'),**data)
    put(file,buf.getvalue())
    return data,meta
def epochs(t,ex,which):
    z=draws(which)
    e,p=np.median(z[:2],axis=1)
    out=[]
    for j in range(int(np.floor((t[0]-e)/p))-1,int(np.ceil((t[-1]-e)/p))+2):
        tc=np.median(z[0]+j*z[1])
        if tc<t[0]-p*.5-.35 or tc>t[-1]+p*.5+.35:continue
        grid=np.linspace(-.21,.21,3025)
        sh=template(tc+grid,ex,which)[1]/1000.
        out.append((j,tc,grid,sh,np.trapezoid(sh**2,grid)/ex))
    return out,p
def one(t,y,q,off,wing=.28):
    j,tc,grid,sh,full=q
    tc+=off
    l,h=np.searchsorted(t,[tc-wing,tc+wing])
    x=t[l:h]-tc
    if len(x)<60 or np.sum(x<-.10)<25 or np.sum(x>.10)<25:return None
    a=np.interp(x,grid,sh,left=0.,right=0.)
    coverage=a@a/full
    if coverage<.55:return None
    v=y[l:h];w=abs(x)>.1
    keep=np.ones(len(v),bool)
    for iteration in range(3):
        k=keep&w
        if k.sum()<35:return None
        b=np.column_stack((np.ones(len(v)),x))
        r=v-b@np.linalg.lstsq(b[k],v[k],rcond=None)[0]
        sig=mad(r[k])
        if sig<=0:return None
        keep=keep&((abs(r-np.median(r[k]))<5.*sig)|~w)
    k=keep&w
    a=a[keep];b=b[keep]
    a=a-b@np.linalg.lstsq(b,a,rcond=None)[0]
    if a@a<.10*full:return None
    d=-(a@v[keep])/(a@a)
    se=np.std(r[k],ddof=2)/np.sqrt(a@a)
    if se<=0:return None
    return dict(cycle=j,btjd=tc,coverage=coverage,n=len(a),depth=d,error=se,z=d/se)
def aggregate(t,y,ep,off):
    ev=[e for q in ep if (e:=one(t,y,q,off))is not None]
    if not ev:return None
    w=np.array([1./e['error']**2 for e in ev])
    d=np.average([e['depth']for e in ev],weights=w);se=1./np.sqrt(np.sum(w))
    return dict(offset=off,n=len(ev),depth=d,error=se,z=d/se,events=ev)
def measure(data,meta,flux,which,power=False):
    good=(data['QUALITY']==0)&np.isfinite(data['TIME'])&np.isfinite(data[flux])&(data[flux]>0)
    t=data['TIME'][good].astype(float)
    y=data[flux][good].astype(float)
    y=(y/np.median(y)-1.)*1.e6
    ex=meta['TIMEDEL']
    ep,p=epochs(t,ex,which)
    a=aggregate(t,y,ep,0.)
    if a is None:return dict(usable=False,n=len(t),span=[t.min(),t.max()])
    shifts=.02*np.arange(-int(p/.04),int(p/.04)+1)
    o=[r for h in shifts if abs(h)>.4 and (r:=aggregate(t,y,ep,h))is not None]
    z=np.array([e['z']for e in o]);assert len(z)>25
    scale=max(1.,mad(z),np.std(z))
    a.update(usable=True,nshift=len(z),scale=scale,calibrated_z=a['z']/scale,
        err_cal=a['error']*scale,median_shift_z=np.median(z),
        lower_tail=(1+np.sum(z>=a['z']))/(1.+len(z)),upper_tail=(1+np.sum(-z>=a['z']))/(1.+len(z)),
        p_bright=(1+np.sum(z<=a['z']))/(1.+len(z)),expected_z=1000./(a['error']*scale),
        max_dip=max(z)/scale,max_bright=-min(z)/scale)
    if power:
        # Inject the *individual* 4096-draw posterior profiles, not their smoothed mean.
        h=np.linspace(0,len(o)-1,min(400,len(o)),dtype=int)
        rng=np.random.default_rng(211904757)
        inds=rng.choice(4096,len(h),replace=False)
        zz=draws(which)
        di=[]
        for i,k in zip(h,inds):
            off=o[i]['offset']
            u=y.copy()
            e0,pr,dur,frac,dep=zz[:,k]
            for j,tc,*rest in ep:
                at=e0+j*pr+off
                l,r=np.searchsorted(t,[at-dur,at+dur])
                if l>=r:continue
                sh=dep*profile((t[l:r]-at)/dur,ex/dur,frac)
                u[l:r]-=sh
            res=aggregate(t,u,ep,off)
            if res is not None:di.append([off,k,o[i]['z'],res['z'],res['depth']-o[i]['depth'],res['error']])
        inj=np.asarray(di)
        threshold=max(3.*scale,np.quantile(z,.99))
        a['injections']=dict(n=len(di),median_z_gain=np.median((inj[:,3]-inj[:,2])/scale),
           median_estimate_gain=np.median(inj[:,4]),passing_fraction=np.mean(inj[:,3]>=threshold),
           expected_threshold=threshold/scale,criterion='PDC score only, before SAP sign')
        put(R/'tess_injections.csv',pd.DataFrame(di,columns=['shift','draw','raw_z','injected_z','delta_depth','injected_se']).to_csv(index=False).encode())
        put(R/'tess_shifts.csv',pd.DataFrame(o).drop(columns='events').to_csv(index=False).encode())
    return a
def run():
    check()
    results={};receipts={}
    for name,tic,*x in [*CONTROL,('posterior',TIC)]:
        data,meta=observations(tic);receipts[str(tic)]=meta
        assert meta['plan']==sha(PLAN)
        names=[name]if tic!=TIC else list(pd.read_csv(J/'posteriors.csv').model)
        for kind in names:
            table={}
            for flux in ('PDCSAP_FLUX','SAP_FLUX'):
                a=measure(data,meta,flux,kind,power=(kind=='posterior' and flux=='PDCSAP_FLUX'))
                table[flux]=a
                print(kind,flux,[round(a.get(k,-999),5)for k in ['n','depth','err_cal','calibrated_z','lower_tail','expected_z']],a.get('injections',''),flush=True)
            results[kind]=table
    a,b=results['posterior'].values()
    support=bool(a['usable']and b['usable']and a['calibrated_z']>=3. and a['lower_tail']<=.01 and b['depth']>0.)
    report=R/'tess.json'
    if report.exists():
        old=json.loads(report.read_bytes())
        for key,m in old['receipts'].items():
            for k in m:
                if k not in ['time','start','url']:assert m[k]==receipts[key][k],k
        receipts=old['receipts']
    put(report,emit(dict(receipts=receipts,tests=results,support=support)))
    print('support',support,sha(report))
if __name__=='__main__':run()
