"""Chronological S56-110 out-of-sample test. Per-star access determined by the sealed roster."""
from frontier_scenes import HERE,FIELDS,C,fd,xp,write,hashf,utc,geometry,catalog,roster,TOP,save,digest
from frontier_predict import selected,B
from frontier_pixels import extract_scene
from frontier_score import test
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
from cut_train import addtime
import io,sys,json,zipfile,hashlib,shutil,time,threading,os,traceback
import requests
import numpy as np,pandas as pd
LOCK=HERE/'lock.json'
CACHE=fd.W/'heldout'
RESULT=HERE/'result'
THREAD=threading.local()
LIMIT=threading.Lock()
when=0.
def registered(f):return json.loads(f.read_bytes())
def trial_path(index):return HERE/'samples'/f'{index}.csv.gz'
def decisions(scores):
    if not scores:return dict(pass_test=False,reasons=['no data'])
    v=scores['prf'];A=v['amplitude']
    checks={
        'coverage':v['events']>=2,'positive':v['positive']>=2,'information':v['frac']<=.80,
        'strength':v['z_cal']>=5.,'deletion':(v['drop']or 0.)>=2.,
        'phase':v['shifts']>=65536 and v['p']*232<.05,
        'alternate':scores['small']['z_cal']>=2.5 and scores['static']['z_cal']>=3. and scores['quadratic']['z_cal']>=2.5,
        'predictive':v['log_pred']>=5 and v['log_inverse']<0.,
        'consistency':(v['consistency']or 0.)>.001,
        'depth':A is not None and .35<=A<=1.8 and abs(A-1)<=3.5*v['amplitude_err']}
    return dict(pass_test=all(checks.values()),reasons=[k for k,v in checks.items()if not v])
def clocks(r,d,jobs):
    assert d.shape==(2048,5) and np.isfinite(d).all()and (np.sign(d[:,4])==r.sign).all()
    b,p,h,_,dep=np.median(d,axis=0)
    cycles=set()
    for job in jobs:
        mid=job['midpoint']
        cycles.update(range(int(np.floor((mid-17-b)/p)),int(np.ceil((mid+17-b)/p))+1))
    for j in sorted(cycles):
        tc=d[:,0]+j*d[:,1]
        lo,md,hi=np.quantile(tc,[.16,.50,.84])
        sectors=[str(z['sector'])for z in jobs if abs(z['midpoint']-md)<17.]
        if sectors:
            yield dict(index_=r.index_,tic=r.tic,source_id=r.source_id,sign=r.sign,period=p,
              t0_btjd=b,cycle=j,tc16=lo,tc50=md,tc84=hi,duration_h=h,depth_ppm=dep,sectors=' '.join(sectors))
def copy_exact(f,d):
    if d.exists():assert hashf(f)==hashf(d)
    else:
        d.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,d)
def prepare():
    assert not LOCK.exists()and not CACHE.exists()and not RESULT.exists()
    rosterD,obs,_=fd.verify()
    a=pd.read_csv(C/'forecast.csv.gz')
    assert len(a)==232 and set(a.index_)==set(selected(rosterD).index_)
    jobs=registered(HERE/'access.json');m=registered(HERE/'instrument.json')
    assert jobs==geometry()and len(jobs)==len(m)==220
    assert set(m)=={f"{r['tic']}/{r['sector']}"for r in jobs}
    for r in jobs:
        assert 56<=r['sector']<=110 and r['role']=='reserve' and r['url'].startswith('https://mast.stsci.edu/tesscut/')
        xp.response(r,m[f"{r['tic']}/{r['sector']}"])
    tests=[item for item in registered(HERE/'priority.json')]
    assert {item['tic']for item in tests}==set(a.query('sign==1').tic)
    raw=[];times=[]
    for r in roster().itertuples(index=False):
        cat=catalog(r);g=r.source_id
        inputs=fd.load(g,obs[g])[1]
        assert inputs['tic']==[r.tic] and all(x['sector']<=55 for x in inputs['visits'])
        raw.append(inputs)
        for row in a[a.tic==r.tic].itertuples(index=False):
            assert inputs['npz']==row.sha256 and g==row.source_id
            p=B/('refine_'+str(row.index_))/'p.csv.gz'
            copy_exact(p,trial_path(row.index_))
            times.extend(clocks(row,pd.read_csv(p).to_numpy(),[j for j in jobs if j['tic']==row.tic]))
    assert len(raw)==60 and len({r['source_id']for r in raw})==60
    write(HERE/'early.json',raw)
    for k in ('forecast.csv.gz','control_scores.json','injection.csv.gz'):copy_exact(C/k,HERE/k)
    for k in ('seeds.csv.gz','base.csv.gz'):copy_exact(B/k,HERE/k)
    pd.DataFrame(times).to_csv(HERE/'cycles.csv',index=False,float_format='%.13g')
    print('schedules',len(times),'aliases',len(a),'contributing directions',len(raw))
    for c in registered(HERE/'control_scores.json'):print(c['label'],decisions(c['scores']))
def paths():
    files=[f for f in HERE.rglob('*')if f.is_file()and f not in (LOCK,LOCK.with_suffix('.sha256')) and not f.is_relative_to(RESULT)]
    files.extend((TOP/'src').glob('frontier_*.py'))
    files.extend(TOP/'src'/k for k in ['mixed_review.py','cut_train.py','mix_fit.py','get_lc.py','ext_tess_pixels.py','local_clock.py','footprint.py','public_records.py','k2_fields.py'])
    files.extend([fd.S/'split.json',fd.S/'split.sha256',fd.S/'sectors.csv.gz',fd.S/'stars.csv.gz'])
    for r in registered(HERE/'priority.json'):
        for v in r['receipts'].values():
            for x in (v if isinstance(v,list)else [v]):
                if 'path'in x:
                    q=TOP/x['path']
                    assert hashf(q)==x['sha256']
                    files.append(q)
    return sorted(set(files))
def seal():
    assert not LOCK.exists()and not CACHE.exists()and not RESULT.exists()and (HERE/'PLAN.md').is_file()
    assert len(list((HERE/'samples').glob('*.csv.gz')))==232
    f=paths()
    assert all(p.is_file()and p.resolve().is_relative_to(TOP) and b'/Users' b'/' not in p.read_bytes()for p in f)
    m={str(p.relative_to(TOP)):hashf(p)for p in f}
    info=dict(utc=utc(),scope='Locked later FFI test. Only access.json URLs. No earlier use of those visits.',
             visits=220,clocks=232,observed=0,dependencies=m)
    write(LOCK,info);LOCK.with_suffix('.sha256').write_text(hashf(LOCK)+'  lock.json\n')
    print(hashf(LOCK),len(m),info['utc'])
def verify(sha):
    assert sha==hashf(LOCK)==LOCK.with_suffix('.sha256').read_text().split()[0]
    q=registered(LOCK)
    for f,h in q['dependencies'].items():assert hashf(TOP/f)==h,f
    jobs=registered(HERE/'access.json')
    assert len(jobs)==len({(r['tic'],r['sector'])for r in jobs})==q['visits']==220 and q['observed']==0
    assert len({r['tic']for r in jobs})==60
    return jobs
def cache(r):
    return CACHE/str(r['tic'])/str(r['sector'])
def read_cut(r,buf):
    with fits.open(io.BytesIO(buf),memmap=False)as h:
        hdr=h[0].header;ext=h[1].header
        assert (hdr['SECTOR'],hdr['CAMERA'],hdr['CCD'])==(r['sector'],r['camera'],r['ccd'])
        assert ext['TIMESYS']=='TDB'and ext['BJDREFI']==2457000 and ext.get('BJDREFF',0.)==0.
        assert abs(ext['TIMEPIXR']-.5)<.001
        wcs=WCS(h[2].header,naxis=2)
        cx,cy=map(float,wcs.world_to_pixel_values(r['ra'],r['dec']))
        assert max(abs(cx-6),abs(cy-6))<1.65
        v={k:np.array(h[1].data[k])for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        assert v['FLUX'].shape[1:]==(13,13)
        v['epoch']=addtime(v['TIME'],v['TIMECORR'],r['ra'],r['dec'])
        k=np.isfinite(v['epoch'])&(v['QUALITY']==0)
        assert k.sum()>80 and np.all(np.diff(v['epoch'][k])>0.)
        channels={name:digest(val.tobytes())for name,val in v.items()if name!='epoch'}
        stable=h[2].header.copy()
        for key in ['DATE','CHECKSUM','DATASUM']:stable.remove(key,ignore_missing=True,remove_all=True)
        physical={**channels,'wcs':digest(stable.tostring().encode())}
        receipt=dict(samples=len(k),quality0=int(k.sum()),cadence_days=ext['TIMEDEL'],physical=physical,
                     sha256=digest(buf),bytes=len(buf))
    return receipt,v,wcs
def reduce(r,buf,m):
    rec,v,wcs=read_cut(r,buf)
    x=registered(FIELDS/f"{r['tic']}.json");x['label']='TIC '+str(r['tic'])
    table=pd.read_csv(FIELDS/f"{r['tic']}.csv.gz",dtype={'source_id':str})
    assert x['source_id']==r['source_id']==str(table.source_id.iloc[0])
    data,audit=extract_scene(r,x,rec,v,wcs,table,m[f"{r['tic']}/{r['sector']}"])
    return data,dict(**rec,extraction=audit)
def download(r):
    global when
    if not hasattr(THREAD,'s'):THREAD.s=requests.Session()
    with LIMIT:
        wait=when-time.monotonic()
        if wait>0:time.sleep(wait)
        when=time.monotonic()+1.05
    assert r['url'].startswith('https://mast.stsci.edu/tesscut/api/v0.1/astrocut?')and r['role']=='reserve'
    a=THREAD.s.get(r['url'],timeout=(20,190),allow_redirects=False)
    if a.status_code==429:
        with LIMIT:when=max(when,time.monotonic()+max(60,int(a.headers.get('Retry-After',90))))
    if a.status_code!=200:raise IOError('HTTP '+str(a.status_code))
    if a.content[:2]!=b'PK':raise IOError('unexpected response '+a.headers.get('Content-Type','')[:60])
    with zipfile.ZipFile(io.BytesIO(a.content))as z:
        name,=z.namelist()
        assert z.getinfo(name).file_size<125e6
        buf=z.read(name)
    return name,buf
def fetch(r,m,sha,ordinal):
    p=cache(r);f=p.with_suffix('.npz');a=p.with_suffix('.json');bad=p.with_suffix('.error')
    if a.exists():
        x=registered(a)
        assert x['job']==r and x['lock']==sha and x['npz']==hashf(f)
        return 'available'
    if shutil.disk_usage(fd.W).free<12.25*2**30:raise RuntimeError('disk reserve')
    started=utc()
    receipt=dict(started=started,job=r,lock=sha,ordinal=ordinal)
    retry=registered(bad)if bad.exists()else []
    try:
        name,buf=download(r)
        receipt.update(retrieved=utc(),product=name,sha256=digest(buf))
        d,params=reduce(r,buf,m)
        stream=io.BytesIO();np.savez_compressed(stream,**d)
        b=stream.getvalue()
        if f.is_file():assert hashf(f)==digest(b)
        else:save(f,b)
        receipt.update(params)
        receipt.update(complete=utc(),npz=digest(b),retries=retry)
        write(a,receipt)
        return 'ok'
    except Exception as e:
        x=dict(**receipt,failed=utc(),error=type(e).__name__+': '+str(e)[:180])
        write(bad,retry+[x])
        print(ordinal,r['tic'],r['sector'],x['error'],flush=True)
        return 'failed'
def acquire(sha,part):
    jobs=verify(sha);m=registered(HERE/'instrument.json')
    choose=list(enumerate(jobs,1))[:part];n=0
    with ThreadPoolExecutor(2)as pool:
        for j,status in enumerate(pool.map(lambda q:fetch(q[1],m,sha,q[0]),choose),1):
            n+=status=='failed'
            if j<=4 or j%10==0 or j==len(choose):
                print(utc(),j,status,'missing',n,flush=True)
            if j==4 and n==4:raise RuntimeError('all initial visits failed')
def score(sha):
    jobs=verify(sha);source=registered(LOCK)
    tab=pd.read_csv(HERE/'forecast.csv.gz');allres=[];receipts=[]
    for tic,rows in tab.groupby('tic',sort=True):
        sets={};missing=[]
        for r in jobs:
            if r['tic']!=tic:continue
            p=cache(r);f=p.with_suffix('.npz');a=p.with_suffix('.json')
            if not a.exists():
                bad=p.with_suffix('.error')
                assert bad.is_file()
                missing.append(r['sector']);receipts.append(dict(job=r,failures=registered(bad)))
                continue
            rec=registered(a)
            assert rec['lock']==sha and rec['job']==r and rec['npz']==hashf(f)
            assert source['utc']<rec['started']<=rec['retrieved']<=rec['complete']
            with np.load(f,allow_pickle=False)as q:sets[r['sector']]={k:q[k]for k in q.files}
            receipts.append(rec)
        for r in rows.itertuples(index=False):
            d=pd.read_csv(trial_path(r.index_)).to_numpy()
            s,events=test(d,sets)
            r0=dict(tic=int(tic),order=r.order,source_id=str(r.source_id),index_=r.index_,sign=r.sign,
              depth_ppm=r.sign*r.p_dep,period=r.p_p,radius=r.p_radius,missing=missing,**decisions(s),scores=s,events=events)
            allres.append(r0)
        print('scored',tic,len(allres),len(sets),len(missing),flush=True)
    assert len(receipts)==220 and len(allres)==232
    RESULT.mkdir(exist_ok=True)
    for tag,data in [('receipts',receipts),('test',allres)]:
        f=RESULT/(tag+'.json')
        if f.exists():assert registered(f)==data
        else:write(f,data)
    print('passed',[(r['tic'],r['index_'])for r in allres if r['pass_test']])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions needed')
    cmd,*args=sys.argv[1:]
    if cmd=='prepare':prepare()
    elif cmd=='seal':seal()
    elif cmd=='verify':print(len(verify(*args)),'verified')
    elif cmd=='fetch':acquire(args[0],int(args[1])if len(args)>1 else 220)
    elif cmd=='score':score(*args)
    else:raise ValueError(cmd)
