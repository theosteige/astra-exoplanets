"""Audit candidate clocks against local fluxes, published signals and TCEs."""
from kepler_search import *
from mixed_review import spec,events,measure
from local_clock import fit,blocks
from review import rate
VIEW=Path('kepler_fit')
def lightcurves(r,data=None,mask=True):
    out=[]
    if data is None:data=unpack_kepler(r)
    for m,t,f,s in data:
        live=np.ones(len(t),bool)
        if mask:
            for a,b,d in known(r.KIC):
                live&=abs(delta(t,a,b))>.85*d+.46*STEP
        m=dict(m,SECTOR=m['QUARTER'],kind='Kepler',step=STEP*86400.)
        if sum(live)<30:continue
        out.append((m,t[live],f[live],s[live],np.full(int(live.sum()),STEP*86400.)))
    return out
def clock(x):
    return dict(period=x.P,btjd=x.T,hours=x.D*24.*1.12,depth_ppm=x.depth,sign=int(x.sign),rank=int(x.rank),score=x.score,z=x.z)
def slots(data,pred,channel='p',degree=1,short=False):
    p,b,tau=pred['period'],pred['btjd'],pred['hours']/24.
    visits=[]
    for m,t,f,s,e in data:
        if len(t)<100:continue
        y=f if channel=='p'else s
        noise=max(1.e-9,mad(np.diff(y))*.707107)
        for j in range(int(np.ceil((t.min()-b-.5*tau)/p)),int(np.floor((t.max()-b+.5*tau)/p))+1):
            tc=b+p*j;u=abs(t-tc)<3.25*tau
            z=blocks(t[u],y[u],np.full(sum(u),noise*.83),np.ones(sum(u)),tc,tau,STEP,degree,short)
            if not z:continue
            z.update(cycle=j,tc=tc,sec=int(m['QUARTER']),kind=channel,sha256=m['sha256'],url=m['url'])
            visits.append(z)
    return visits
@lru_cache(None)
def get_tce():
    records=defaultdict(list)
    for z in ingest('tce.csv.gz').itertuples(index=False):
        records[z.kepid].append(z)
    return records
def prior_match(k,ev,d):
    b=np.array([z['tc']for z in ev if z['series']=='p'])
    if not len(b):return {}
    m=0;ref=None
    for a in get_tce()[k]:
        if not np.isfinite(a.tce_time0bk+a.tce_period)or a.tce_period<=0:continue
        eps=max(d*.7,(a.tce_duration if a.tce_duration>0 else 0)/24*.7)
        sep=abs(delta(b,a.tce_period,a.tce_time0bk))
        n=sum(sep<eps)
        if n>m:m=int(n);ref=a
    if not m:return dict(tce_n=0,tce_period=0.,tce_fraction=0.,tce_num=0)
    return dict(tce_n=m,tce_period=ref.tce_period,tce_fraction=m/len(b),tce_num=ref.tce_plnt_num)
def collect():
    a=[]
    for f in sorted(KS.glob('*.csv.gz')):
        x=gzip.decompress(f.read_bytes()).splitlines()
        if len(x)>1:a.extend(x if not a else x[1:])
    if not a:return pd.DataFrame()
    d=pd.read_csv(io.BytesIO(b'\n'.join(a)))
    s=verify()[0]
    x=d.merge(s['KIC Rad Mass Teff prv prg pem nknown RUWE train test kepmag tm_designation ra dec z1'.split()],on='KIC')
    y=x.groupby(['KIC','sign'],as_index=False).score.max().rename(columns={'score':'opp'})
    y['sign']*=-1
    x=x.merge(y,on=['KIC','sign'],how='left').fillna({'opp':5.7})
    x['strength']=x.score-.33*np.maximum(x.opp.clip(0,14)-6,0)-.57*np.maximum(np.sqrt(x.chi)-1.32,0)
    return x.sort_values('strength',ascending=False)
def select(x):
    return x[x.rp.between(.27,2.9)&x.dr.between(.35,1.35)&(x['rank']<=4)&((x.strength>=5.86)|((x['rank']==1)&(x.strength>=5.51)&(x.nknown>=1)))&(x.z>5.8)&(x["drop"]>=3.5)].copy()
def assess(x):
    ar=verify()[0]
    info={r.KIC:r for r in ar[ar.KIC.isin(x.KIC)].itertuples(index=False)}
    VIEW.mkdir(exist_ok=True);rows=[];new=0
    for k,q in x.groupby('KIC',sort=False):
        pieces=None
        for u in q.itertuples(index=False):
            cache=VIEW/f'{k}_{u.sign}_{u.P:.8f}_{u.T:.7f}_{u.D:.7f}_{u.cache_sha256[:8]}.json'
            if cache.is_file():result=json.loads(cache.read_bytes())
            else:
                if pieces is None:
                    assert u.cache_sha256==hashf(kp(k))
                    pieces=spec(lightcurves(info[k]))
                ev=events(pieces,u.P,u.T,1.12*u.D)
                result={lab+'_'+name:v for lab in ('p','q','s')for name,v in measure(ev,lab,u.sign).items()}
                result.update(prior_match(k,ev,u.D))
                new+=1
                save(cache,json.dumps(result).encode())
            if 'p_z'in result:rows.append(dict(**u._asdict(),**result))
    d=pd.DataFrame(rows)
    if not len(d):return d
    for c in ['q_z','s_z','p_n','p_z','p_rms','p_chi','p_drop','p_worst','p_peak','tce_n','tce_fraction']:
        if c not in d:d[c]=0.
    d=d.fillna(0)
    d['sensitive']=(d.p_z>1.7*d.q_z+.9)|(d.s_z<.55*d.p_z-.8)
    d['possible_tce']=(d.tce_n>=2)&(d.tce_fraction>=.4)
    d['rating']=.43*np.minimum(d.z,d.p_z)+.19*np.minimum(d.z,d.q_z)+.20*np.minimum(d.z,d.s_z)+.18*d.p_drop-.31*np.maximum(d.opp.clip(0,14)-6.1,0)-.45*np.maximum(np.sqrt(d.p_chi)-1.36,0)-.4*np.maximum(d.p_rms-1.42,0)-.33*np.maximum(-d.p_worst-1.6,0)-.42*d.sensitive-.3*(d.p_peak>8)
    print('checked',len(d),'new',new,'high dimmings',sum((d.sign==1)&(d.rating>6.0)),flush=True)
    return d.sort_values(['rating','KIC'],ascending=[False,True])
def review():
    x=collect();p=select(x)
    print('stars',x.KIC.nunique(),'obs',len(x),'checking',len(p),flush=True)
    d=assess(p)
    if not len(d):return
    d.to_csv(VIEW/'ranking.csv',index=False)
    for sig in [1,-1]:
        y=d.loc[(d.sign==sig)&~d.possible_tce].drop_duplicates('KIC')
        print(y['KIC P rp flux dr z opp p_n p_z q_z s_z p_drop p_worst p_chi p_rms tce_n rating'.split()].head(14 if sig==1 else 6).round(2).to_string(index=False),flush=True)
def characterize(folder,k,sg=1,rank=1,modes=('primary','sap','short')):
    r=next(verify()[0].query('KIC==@k').itertuples(index=False))
    root=LAB/folder/str(k)/('dip'if sg==1 else 'bright')
    root.mkdir(exist_ok=True,parents=True)
    pool=pd.read_csv(KS/f'{k}.csv.gz')
    row=next(pool[(pool.sign==sg)&(pool['rank']==rank)].itertuples(index=False))
    assert hashf(kp(k))==row.cache_sha256
    seed=clock(row)
    data=lightcurves(r)
    ev=events(spec(data),row.P,row.T,row.D*1.12)
    pd.DataFrame(ev).to_csv(root/'events.csv',index=False)
    info=dict(kic=int(k),clock=seed,training=list(map(int,r.train.split())),test=list(map(int,r.test.split())),source_sha={int(m['SECTOR']):m['sha256']for m,*_ in data},search_sha=hashf(KS/f'{k}.csv.gz'),prior=prior_match(k,ev,row.D),masked=known(k))
    (root/'input.json').write_text(json.dumps(info,indent=2)+'\n')
    for name,lab,deg,short,power in [('primary','p',1,False,15),('sap','s',1,False,13),('short','p',2,True,13)]:
        if name not in modes:continue
        sl=slots(data,seed,lab,deg,short)
        m,draw=fit(seed,sl,k,power)
        if not m:
            print(k,name,'insufficient',flush=True);continue
        (root/(name+'.json')).write_text(json.dumps(m,indent=2)+'\n')
        if name=='primary':draw.to_csv(root/'draws.csv',index=False)
        print(k,sg,name,len(sl),round(m['ess'],1),round(m['local_log_mean_ratio'],2),round(m['peak_lnL'],2),[round(v[2],6)for v in m['summary'].values()],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='review':review()
    elif sys.argv[1]=='fit':
        for k in map(int,sys.argv[3:]):
            characterize(sys.argv[2],k);characterize(sys.argv[2],k,-1,modes=('primary',))
