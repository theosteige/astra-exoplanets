"""Freeze discovery clocks and compare them to disjoint Kepler quarters.

The common trapezoid utilities call their epoch field btjd. For this experiment
every epoch is BKJD (BJD_TDB - 2454833) with no TESS times involved.
"""
from kepler_review import *
from cut_compare import tested,posterior

SEALED=Path('kepler_reserved')
SOURCES=['kepler_catalogs','kepler_design','kepler_get','kepler_search','kepler_review','kepler_test',
         'mixed_review','cut_compare','profile_events','local_clock','find','get_lc','mixed_search']

def freeze(name,targets,include_checks=False):
    X,meta=verify()
    folder=LAB/name
    manifest=folder/'prospective.json'
    assert not manifest.exists() and not manifest.with_suffix('.sha256').exists()
    files=[TOP/'src'/(s+'.py') for s in SOURCES]+[TOP/'src/sequences.cpp',LAB/'allocation.json',LAB/'test.md']
    tasks=[]
    stars={u.KIC:u for u in X.itertuples(index=False)}
    ids=list(targets)+list(BENCH if include_checks else {})
    assert len(set(ids))==len(ids)
    previous={row['KIC']for path in LAB.glob('*/prospective.json')for row in json.loads(path.read_bytes())['targets']}
    assert not previous.intersection(ids)
    for k in ids:
        r=stars[k]
        train=list(map(int,r.train.split()))
        test=list(map(int,r.test.split()))
        assert set(train).isdisjoint(test)
        assert not (SEALED/str(k)).exists()
        trials=[]
        if k in targets:
            for tag,sg in [('dip',1),('bright',-1)]:
                src=folder/str(k)/tag
                files.extend(sorted(src.glob('*.json')))
                files.extend(sorted(src.glob('*.csv')))
                inp=json.loads((src/'input.json').read_bytes())
                assert inp['kic']==k and inp['clock']['sign']==sg
                assert inp['training']==train and inp['test']==test
                assert inp['source_sha']=={str(m['QUARTER']):m['sha256']for m,*_ in unpack_kepler(r)}
                result=json.loads((src/'primary.json').read_bytes())
                trial={key:v[2] for key,v in result['summary'].items()}
                assert trial['depth_ppm']*sg>0.
                draws=src/'draws.csv'
                assert draws.is_file()
                trials.append(dict(tag=tag,sign=sg,**trial,draws=draws.relative_to(TOP).as_posix(),mask_koi=True))
        control=BENCH.get(k,'Kepler-1650 b' if k==7304449 else None)
        if control:
            a,=[a for a in catalogue()[k] if a.kepler_name==control]
            trials.append(dict(tag=control,sign=1,btjd=a.koi_time0bk,period=a.koi_period,hours=a.koi_duration,
                               depth_ppm=a.koi_depth,draws=None,mask_koi=k in BENCH))
        assert trials
        tasks.append(dict(KIC=k,train=train,test=test,trials=trials))
    data=dict(utc=stamp(),times='BKJD = BJD_TDB - 2454833. The btjd key is a generic day field.',
              files={a.relative_to(TOP).as_posix():hashf(a)for a in files},targets=tasks)
    manifest.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    manifest.with_suffix('.sha256').write_text(hashf(manifest)+'  prospective.json\n')
    print(hashf(manifest),data['utc'],len(tasks),sum(len(r['test'])for r in tasks))

def validate(name):
    roster,meta=verify();stars={r.KIC:r for r in roster.itertuples(index=False)}
    loc=LAB/name/'prospective.json'
    assert hashf(loc)==loc.with_suffix('.sha256').read_text().split()[0]
    v=json.loads(loc.read_bytes())
    for f,sha256 in v['files'].items():assert hashf(TOP/f)==sha256,f
    for t in v['targets']:
        k=t['KIC']
        assert t['test']==list(map(int,stars[k].test.split()))
        assert t['train']==list(map(int,stars[k].train.split()))
        assert set(t['test']).isdisjoint(t['train'])
    return stars,meta,v,loc.parent
def reserved(k,i,dates,expect):
    dest=SEALED/str(k)/f'{i}.npz'
    if not dest.is_file():
        src=fetch_one(k,i,dates,expect)
        if src is None:
            assert expect is None
            return None
        h,t,f,s=src
        tmp=io.BytesIO()
        np.savez_compressed(tmp,m=np.frombuffer(json.dumps(h).encode(),dtype='u1'),t=t,p=f,s=s)
        dest.parent.mkdir(parents=True,exist_ok=True);save(dest,tmp.getvalue())
    with np.load(dest)as a:
        h=json.loads(a['m'].tobytes())
        assert h['QUARTER']==i and h['KEPLERID']==k
        if expect:assert h['sha256']==expect
        return h,a['t'],a['p'].astype('d'),a['s'].astype('d')

def nulls(data,pred):
    p=pred['period'];tau=pred['hours']/24.;sg=pred['sign']
    for a in range(1,385):
        dt=(a/385.-.5)*p
        if abs(dt)<2.5*tau:continue
        r=events(data,p,pred['btjd']+dt,tau,second=False,quad=False)
        z=measure(r,'p',sg)
        if z:yield dict(shift=dt,n=z['n'],z=z['z'],err=z['err'])
def test(name):
    stars,meta,v,root=validate(name)
    out=root/'blind';out.mkdir(exist_ok=True)
    rec=out/'receipts.json'
    old=json.loads(rec.read_bytes()) if rec.exists()else []
    expected={(m['KEPLERID'],m['QUARTER']):m['sha256']for m in old if 'sha256'in m}
    products=[];events_all=[];scores=[];marginal=[];shifts=[]
    for job in v['targets']:
        k=job['KIC']
        with ThreadPoolExecutor(3)as pool:
            parts=list(pool.map(lambda i:reserved(k,i,meta['quarter_dates'],expected.get((k,i))),job['test']))
        obs=[]
        for i,w in zip(job['test'],parts):
            if w is None:products.append(dict(KEPLERID=k,QUARTER=i,missing=True));continue
            assert w[0]['QUARTER']==i and w[0]['utc']>v['utc']
            products.append(w[0]);obs.append(w)
        for pred in job['trials']:
            label=dict(KIC=k,tag=pred['tag'])
            data=lightcurves(stars[k],obs,mask=pred['mask_koi'])
            pieces=spec(data)
            result,rows=tested(pieces,pred)
            events_all.extend([{**label,**z}for z in rows])
            metrics={m['beam']:m for m in result}
            score=dict(**label,sign=pred['sign'],forecast=pred['depth_ppm'],
                       **{key+'_'+a:w for key,m in metrics.items()for a,w in m.items()if a!='beam'})
            primary=metrics.get('p',{})
            if pred['draws']and primary:
                draws=pd.read_csv(TOP/pred['draws']).to_numpy()
                for col,tag in [(2,'p'),(3,'s')]:
                    u=posterior(data,draws,col)
                    marginal.append(dict(**label,channel=tag,**u))
                    score[tag+'_marginal']=u['log_ratio']
                phases=list(nulls(pieces,pred))
                shifts.extend([{**label,**z}for z in phases])
                vec=np.array([z['z']for z in phases if z['n']>=.6*primary['n']and z['err']<1.6*primary['err']])
                score.update(null_count=len(vec),p_phase=(1.+sum(vec>=primary['z']))/(len(vec)+1),
                             p_invert=(1.+sum(-vec>=primary['z']))/(len(vec)+1))
                score['passes']=bool(primary['n']>=2 and primary['z']>=4. and primary['drop']>=1.6
                                     and metrics.get('s',{}).get('z',0.)>=2.5 and (score['p_marginal']or 0.)>=4.
                                     and len(vec)>=100 and max(score['p_phase'],score['p_invert'])<=.01)
            print(k,pred['tag'],primary.get('n',0),[round(score.get(f,0.)or 0.,3)for f in
                ['p_depth_ppm','p_err','p_z','s_z','p_drop','p_marginal','p_phase','p_invert']],score.get('passes','-'),flush=True)
            scores.append(score)
    if not old:rec.write_text(json.dumps(products,indent=2)+'\n')
    else:assert [(m['KEPLERID'],m['QUARTER'],m.get('sha256'))for m in old]==[(m['KEPLERID'],m['QUARTER'],m.get('sha256'))for m in products]
    for table,filename in [(events_all,'events.csv'),(scores,'scores.csv'),(shifts,'phases.csv')]:
        pd.DataFrame(table).to_csv(out/filename,index=False)
    (out/'posterior.json').write_text(json.dumps(marginal,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    mode,name=sys.argv[1:3]
    if mode=='freeze':freeze(name,list(map(int,[k for k in sys.argv[3:]if k!='--controls'])),'--controls'in sys.argv)
    elif mode=='test':test(name)
    elif mode=='verify':print(len(validate(name)[2]['targets']),'verified')
    else:raise ValueError(mode)
