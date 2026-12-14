"""Prospective mixed-cadence test with fixed and predictive scores and matched controls.

Each TESS sector has one role across all reductions. No target is read until a
hash-verified plan and a matching source row exist. Acquisition uses only the
sector products in the previously sealed plan.
"""
from mix_fit import *
from cut_compare import posterior,tested
from cut_train import where,addtime,now
from footprint import project
from get_lc import save,read,reduce,session,digest
from select_stars import IDX
from astropy.io import fits
from local_clock import stamp
import gzip,io,re,zipfile,time
SOURCE=['mix_blind','mix_fit','cut_compare','cut_train','mixed_review','mixed_search','footprint',
        'local_clock','get_lc','find','hybrid_ffi','hybrid_design','profile_events','whiten',
        'select_stars','harmonics','review','ext_tess_pixels']
CACHE=Path('mixed_testing')
def script(s):return ROOT/'src'/(s+'.py')
def metadata(tic):
    d=REPORT/f'tic{tic}';r,x,z=discovery(tic)
    q=pd.DataFrame([r._asdict()])
    fp=project(q);geometry={int(h['sector']):h for h in fp.to_dict('records')}
    train={m['SECTOR']for m,*_ in x}
    twos=set(map(int,r.sectors.split()));s2=set(map(int,r.reserve.split()));sf=set(map(int,r.ffi_test.split()))
    assert not s2&sf and not (s2|sf)&train
    assert len(s2|sf)>0
    tasks=[]
    for s in sorted(train|s2|sf|(set(map(int,r.ffi_train.split()))-train)):
        row=geometry[s];a,b=where(r,row['midpoint']);row.update(ra=a,dec=b)
        if s in train:
            h=next(m for m,*_ in x if m['SECTOR']==s)
            row.update(role='discovery',product=h.get('kind','spoc2'),input_url=h['url'],sha256=h['sha256'])
        elif s in s2:
            assert s in twos
            index=IDX/f'lc{s}.txt.gz'
            listfile=re.findall(r'-o (tess\d+-s%04d-%016d-\d+-s_lc\.fits) '%(s,tic),gzip.decompress(index.read_bytes()).decode())
            assert len(listfile)==1
            row.update(role='reserved',product='spoc2',file=listfile[0],index_hash=sha(index))
        elif s in sf:
            t=f'{tic:016d}';k='/'.join(t[i:i+4]for i in range(0,16,4))
            base='https://archive.stsci.edu/hlsps/'
            assert s not in twos
            prefix=f'qlp/s{s:04d}/{k}/hlsp_qlp_tess_ffi_s{s:04d}-{t}_tess_v01_llc.fits'
            row.update(role='reserved',product='qlp',url=base+prefix)
        else:
            assert s not in twos and s in set(map(int,r.ffi_train.split()))
            row.update(role='unused discovery',product='cut')
        row['pixels']=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={a:.8f}&dec={b:.8f}&x=15&y=15&units=px&sector={s}'
        tasks.append(row)
    assert len(tasks)==len({v['sector'] for v in tasks})
    return d,tasks
def forecast(tic,labels):
    folder,jobs=metadata(tic)
    signed=folder/'seal.json';sealhash=signed.with_suffix('.sha256')
    assert not signed.exists() and not sealhash.exists()
    files=[script(s)for s in SOURCE]+[ROOT/'src/sequences.cpp',ROOT/'notes/mixed-protocol.md',
           ROOT/'survey/hybrid/split.json',folder/'morphology.csv']
    forecast=[]
    for label in labels:
        home=folder/str(tic)/label
        files+=list(sorted(home.glob('*.*')))
        draws=pd.read_csv(home/'draws.csv').to_numpy()
        b,p,h,ing,dep=map(float,np.median(draws,axis=0))
        sg=int(np.sign(dep))
        assert sg==(-1 if label=='bright'else 1)
        pred=dict(tag=label,btjd=b,period=p,hours=h,depth_ppm=abs(dep),ingress=ing,sign=sg,
                  draws=str((home/'draws.csv').relative_to(ROOT)),events=[])
        for w in jobs:
            m=w['midpoint']
            for j in range(math.ceil((m-17-b)/p),math.floor((m+17-b)/p)+1):
                x=draws[:,0]+draws[:,1]*j
                pred['events'].append(dict(sec=w['sector'],role=w['role'],cycle=j,btjd=b+p*j,
                                      quantiles=np.quantile(x,[.025,.16,.5,.84,.975]).tolist()))
        forecast.append(pred)
    assert not (CACHE/str(tic)).exists()
    data=dict(tic=tic,utc=stamp(),jobs=jobs,predictions=forecast,
              files={str(p.relative_to(ROOT)):sha(p)for p in files})
    dump(signed,data);sealhash.write_text(sha(signed)+'  seal.json\n')
    print('sealed',data['utc'],tic,sha(signed),len(forecast),len(jobs),flush=True)
    for pred in forecast:
        print(pred['tag'],[(row['sec'],round(row['btjd'],5))for row in pred['events']if row['role']=='reserved'])
def check(tic):
    root=REPORT/f'tic{tic}';signed=root/'seal.json';h=sha(signed)
    assert signed.with_suffix('.sha256').read_text().split()[0]==h
    a=json.loads(signed.read_bytes());assert a['tic']==tic
    for key,w in a['files'].items():assert sha(ROOT/key)==w,key
    return a,h,root
def save_observation(row):
    tic=row['tic'];sec=row['sector'];kind=row['product']
    a,h,root=check(tic);assert row in a['jobs']and row['role']=='reserved'
    path=CACHE/str(tic)/f'{sec}.npz';meta=path.with_suffix('.json')
    if meta.exists():
        rec=json.loads(meta.read_bytes())
        assert rec['lock']==h and rec['utc']>a['utc']and (rec.get('missing')or sha(path)==rec['bundle'])
        return rec
    when=stamp();assert when>a['utc']
    if kind=='spoc2':
        f,m=read(tic,sec,row['file'],extra=('PDCSAP_FLUX_ERR','SAP_FLUX_ERR'))
        t,p,s,e=reduce(f).T;e*=120.
    else:
        assert kind=='qlp';r=session().get(row['url'],timeout=(14,85))
        if r.status_code==404:
            m=dict(lock=h,utc=when,TICID=tic,SECTOR=sec,url=row['url'],missing=404)
            save(meta,(json.dumps(m,indent=2)+'\n').encode());return m
        r.raise_for_status()
        data,m=hf.parse(SimpleNamespace(tic=tic),SimpleNamespace(**row),kind,r.content)
        t,p,s,e=data.T
        m.update(sha256=digest(r.content),url=row['url'],bytes=len(r.content))
    assert m['TICID']==tic and m['SECTOR']==sec
    q=io.BytesIO();np.savez_compressed(q,t=t,p=p,s=s,e=e)
    save(path,q.getvalue())
    m.update(utc=when,received=stamp(),lock=h,kind=kind,bundle=sha(path),size=len(t))
    save(meta,(json.dumps(m,indent=2)+'\n').encode());return m
def ingest(tic):
    data=[];info=[]
    a,h,root=check(tic)
    for v in a['jobs']:
        if v['role']!='reserved':continue
        m=save_observation(v);sec=v['sector'];info.append(m)
        if m.get('missing'):continue
        path=CACHE/str(tic)/f'{sec}.npz'
        with np.load(path)as f:data.append((m,f['t'],f['p'],f['s'],f['e']))
        print('retrieved',tic,sec,m['size'],m['sha256'][:14],flush=True)
    d=root/'test';d.mkdir(exist_ok=True)
    dump(d/'inputs.json',info)
    return data
def shift_scores(specs,pred):
    p=pred['period'];d=pred['hours']/24.
    for delta in np.arange(1,1024)*p/1024.:
        if min(delta,p-delta)<2.5*d:continue
        ev=events(specs,p,pred['btjd']+delta,d,second=False,quad=False)
        q=measure(ev,'p',pred['sign'])
        if q:yield dict(offset=delta,z=q['z'],n=q['n'],err=q['err'])
def evaluate(tic):
    a,h,folder=check(tic)
    d=folder/'test';data=ingest(tic);sp=spec(data)
    E=[];rr=[];controls=[];post=[]
    for pred in a['predictions']:
        lab=pred['tag'];f=pd.read_csv(ROOT/pred['draws']).to_numpy()
        res,ev=tested(sp,pred)
        E.extend([dict(label=lab,**v)for v in ev])
        pair={v['beam']:v for v in res}
        sc=dict(tic=tic,tag=lab,sign=pred['sign'],depth=pred['depth_ppm'],**{k+'_'+m:x for k,v in pair.items()for m,x in v.items()if m!='beam'})
        if 'p'in pair:
            u=pair['p']
            for i,k in [(2,'p'),(3,'s')]:
                z=posterior(data,f,i)
                post.append(dict(label=lab,channel=k,**z));sc[k+'_marginal']=z['log_ratio']
            shifts=list(shift_scores(sp,pred))
            controls.extend([dict(label=lab,**v)for v in shifts])
            v=np.array([x['z']for x in shifts if .44<=(u['err']/x['err'])**2<=2.30 and x['n']>=.5*u['n']])
            scale=max(1.,mad(v))if len(v)>5 else 10.
            pp=(1+sum(v>=u['z']))/(1+len(v));pn=(1+sum(-v>=u['z']))/(1+len(v))
            zz=u['z']/scale
            sc.update(adjusted_z=zz,shifts=len(v),tail=pp,opposite=pn,
              passes=bool(len(v)>=100 and max(pp,pn)<=.01 and zz>=4. and u['log_ratio']>=4. and
                          (sc['p_marginal']or 0.)>=3. and sc.get('s_z',0.)>=2. and (u['n']==1 or u['drop']>=1.)))
        print(lab,{k:round(float(sc[k]),3) for k in ['p_n','p_z','s_z','p_drop','adjusted_z','p_marginal','tail','opposite','passes'] if sc.get(k)is not None},flush=True)
        rr.append(sc)
    for x,k in [(rr,'results'),(E,'events'),(controls,'shifts')]:pd.DataFrame(x).to_csv(d/(k+'.csv'),index=False)
    dump(d/'posterior.json',post)
if __name__=='__main__':
    t=int(sys.argv[2])
    if sys.argv[1]=='freeze':forecast(t,sys.argv[3:])
    if sys.argv[1]=='test':evaluate(t)
    if sys.argv[1]=='verify':print(t,check(t)[1])
