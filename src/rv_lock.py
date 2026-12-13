"""Freeze local velocity forecasts before requesting post-training velocities.

Each location is conditioned on a peak in an extensive search. These
forecasts are useful for falsification and triage. They do not establish
prior odds for orbital signals or uniqueness against additional aliases.
"""
from rvbank_compare import *
from httpdata import sha,save
from scipy.special import softmax
import json,time
LOCK=ROOT/'forecast';LOCK.mkdir(exist_ok=True)
def picks():
    z=pd.read_parquet(ROOT/'rechecks.parquet')
    z=z[z.p.between(.7,1400.)&z.freeK.between(.15,450.)&np.isfinite(z.ll)&(z.dof>12)].copy()
    pri=pd.read_csv(ROOT/'prior.csv')
    phys={t:v.P.values for t,v in pri[pri.source.isin(['NASA','eu'])].groupby('tic')}
    z['share']=z[['ot_ll','mt_ll','dt_ll','oa_ll','ma_ll']].median(axis=1)
    z['worst']=z[['ot_ll','mt_ll','dt_ll','oa_ll','ma_ll']].min(axis=1)
    delta=z[['otmt_delta','oama_delta','mtdt_delta','mtma_delta','otoa_delta']].abs().max(axis=1)
    z['rank_score']=.6*z.share+.4*z.worst-.35*z.proxy_peak.fillna(4.).clip(0,12)-6.*delta.fillna(.15)
    z['reduction']=z.reduction.astype(str)
    rows=[]
    for t,g in z.groupby('tic'):
        k=g[g.good&g.p.between(1.2,800.)&(g.freeK<65.)]
        points=[]
        for name,df,score,num in [('agreement',k,'rank_score',5),('peak',k,'ll',3),('broad',g[g.good],'ll',2),('reference',g,'ll',3)]:
            ct=0
            for r in df.sort_values(score,ascending=False).itertuples():
                if any(abs(1./r.p-f)<.52/r.span for f in points):continue
                points.append(1./r.p)
                known=phys.get(t,[])
                nearest=np.min(abs(1./np.array(known)-1./r.p))*r.span if len(known)else np.inf
                rows.append(dict(tic=int(t),name=r.name,flag=name,priority=len(points),p=r.p,reduction=r.reduction,mode=r.mode,
                       ll=r.ll,rank_score=r.rank_score,K=r.freeK,good=r.good,prior_dist=r.prior_dist,dist_cats=nearest,
                       prior_period=r.prior_period,prior_name=r.prior_name,proxy_peak=r.proxy_peak))
                ct+=1
                if ct>=num:break
    return pd.DataFrame(rows)
def cut(tables):
    n=pd.read_parquet(ROOT/'rv_native.parquet')
    y=pd.concat([pd.read_parquet(ROOT/f'bank_{k}.parquet',columns=['tic','t'])for k in ['mlc','drs','raw']])
    last=pd.concat([n[['tic','t']],y]).groupby('tic').t.max()
    cat=cohorts()
    q=pd.DataFrame(index=cat.index)
    q['last_btjd']=last
    # Strictly later than any old night and after MJD 59620. Reject
    # overlapping photons across instruments, masks or reductions.
    q['exclude_through_mjd']=np.maximum(59620.,q.last_btjd+56999.5+1.)
    q['known_periods']=q.index.map(lambda t:' '.join(map(str,previous(t))))
    for col in ['harps_name','cls_name','ra16','dec16','pmra','pmdec','mass']:
        q[col]=cat[col]
    q['picks']=tables.groupby('tic').size()
    h=pd.read_csv(ROOT/'later_eso.csv')
    h=h[h.available&h.known_cut&(h.off<10.)&(h.t_min>h.tic.map(q.exclude_through_mjd))].copy()
    assert not h.obs_publisher_did.str.split('?').str[-1].isin(n.obs).any()
    a=h.groupby(['tic','instrument_name']).night.nunique().unstack()
    q=q.join(a.fillna(0)).fillna({'ESPRESSO':0,'HARPS':0})
    q['newn']=q.HARPS+q.ESPRESSO
    q.to_csv(LOCK/'targets.csv');h.to_csv(LOCK/'metadata.csv',index=False)
    return q
def local(b,p,rng,n=512):
    # Approximate uncertainty conditional on a single peak, common variance
    # scale, robust weights fixed at their training values. Integrate over
    # frequency within +/- 0.42 resolution elements and linear coefficients.
    f=1./p+np.linspace(-.42,.42,211)/np.ptp(b.t)
    T=(b.t-b.tref)[:,None]*(2*np.pi*f)
    S=projected(b.Q,-np.sin(T)*b.sw[:,None]);C=projected(b.Q,np.cos(T)*b.sw[:,None])
    u,v=S.T@b.r,C.T@b.r
    x,y,z=(S*S).sum(0),(C*C).sum(0),(S*C).sum(0)
    det=x*y-z*z
    a,h=(y*u-z*v)/det,(x*v-z*u)/det
    rss=b.rss-u*a-v*h
    dof=b.dof-2
    valid=(f>0.)&(rss>0.)&(det>1.e-8*x*y)
    ln=np.full(len(f),-np.inf)
    ln[valid]=-.5*(dof*np.log(rss[valid]) + np.log(det[valid]))
    idx=np.searchsorted(np.cumsum(softmax(ln)),(np.arange(n)+rng.random(n))/n)
    sig=(rss[idx]/rng.chisquare(dof,n))**.5
    w=rng.standard_normal((2,n))
    cs=1./np.sqrt(x[idx]);dh=w[1]*sig*np.sqrt(x[idx]/det[idx])
    da=w[0]*sig*cs-z[idx]*dh/x[idx]
    draws=np.column_stack([1./f[idx],a[idx]+da,h[idx]+dh])
    peak=np.argmax(ln)
    amp=np.hypot(a[peak],h[peak])
    angle=np.arctan2(h[peak],a[peak])/(2*np.pi)
    summary=dict(p0=1./f[peak],K0=amp,a0=a[peak],b0=h[peak],tref=b.tref,t0=b.tref+angle/f[peak],
        jitter=b.jit,sigma=b.sigma,edge=softmax(ln)[np.r_[0:8,203:211]].sum(),p_sd=np.std(draws[:,0]),
        K_sd=np.std(np.hypot(draws[:,1],draws[:,2])),span=np.ptp(b.t),nn=len(b.t))
    assert np.isfinite(draws).all() and np.isfinite(amp)
    return summary,draws
def freeze():
    if (LOCK/'seal.json').exists():raise FileExistsError('Forecast already sealed')
    z=picks()
    c=cut(z);rng=np.random.default_rng(6046614)
    print('cut',len(z),len(c),int(c.newn.sum()),int(sum(c.newn>0)),flush=True)
    records=[];draws=[];start=time.monotonic()
    for j,(t,g)in enumerate(z.groupby('tic')):
        a={}
        for r in g.itertuples(index=False):
            name=(r.reduction,r.mode)
            if name not in a:a[name]=star(t,*name)
            b=a[name]
            assert b.t.max()<=c.loc[t,'last_btjd']+.01
            row,cloud=local(b,r.p,rng)
            records.append(dict(**r._asdict(),**row,idx=len(draws)))
            draws.append(cloud)
        if j%75==0:print('lock',j,len(draws),round(time.monotonic()-start,1),flush=True)
    q=pd.DataFrame(records)
    q.to_csv(LOCK/'peaks.csv',index=False)
    np.save(LOCK/'cloud.npy',np.stack(draws),allow_pickle=False)
    paths=['src/rv_lock.py','src/rv_screen.py','src/rvbank_compare.py','src/rv_nights.py','src/rv_prior.py',
           'reports/rv_search.md',ROOT/'rechecks.parquet',ROOT/'prior.csv',ROOT/'rv_nights.parquet',ROOT/'bank_mlc.parquet',
           ROOT/'rv_native.parquet',LOCK/'targets.csv',LOCK/'peaks.csv',LOCK/'cloud.npy',LOCK/'metadata.csv']
    seal=dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),files={str(p):sha(Path(p).read_bytes())for p in paths})
    save(LOCK/'seal.json',json.dumps(seal,indent=2).encode())
    print(seal['time_utc'],len(q),q.tic.nunique(),q.flag.value_counts().to_dict())
    print(q[q.priority==1].nlargest(6,'rank_score')[['tic','name','p0','K0','ll','rank_score']].round(4))
def check():
    for path,expected in json.loads((LOCK/'seal.json').read_text())['files'].items():
        assert sha(Path(path).read_bytes())==expected,path
    return pd.read_csv(LOCK/'targets.csv',index_col='tic')
if __name__=='__main__':
    if 'verify' in sys.argv:check()
    else:freeze()

