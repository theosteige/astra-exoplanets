"""Discovery refinements, only on the locked two-minute visits.

Sign and window definitions do not depend on later coverage. The likelihood
ratios are conditional on an already selected local peak. They are NOT a
survey-wide false-alarm probability. The aperture series share all exposures.
"""
from revisit_data import *
import revisit_scan as rs, mix_fit as mf, local_clock as lc
from mixed_review import spec,events,measure
import warnings
from scipy.special import logsumexp
from scipy.stats import qmc

# Diagnostic from the CCD control ensemble. No cut outside the common-mode
# impulse and no subtraction of any events on individual stars.
def contaminated(h,t):
    key=(int(h['SECTOR']),int(h['CAMERA']),int(h['CCD']))
    return (abs(t-2898.50278)<.026) if key==(58,2,1) else np.zeros(len(t),bool)

def dataset(tic,native=False):
    x=load(tic)
    for h,t,p,s,e in x:
        sec=int(h['SECTOR'])
        if native:
            a,m=obtain(tic,sec,verify()[1][tic][sec],h['sha256'])
            assert m['sha256']==h['sha256']
            t=a['TIME'];p=a['PDCSAP_FLUX'].astype('d');s=a['SAP_FLUX'].astype('d')
            e=np.full(len(t),120.)
            ok=(a['QUALITY']==0)&np.isfinite(t+p+s)&(p>0)&(s>0)
        else:ok=np.ones(len(t),bool)
        ok&=~contaminated(h,t)
        if ok.sum():
            assert np.all(np.diff(t[ok])>0)
            yield h,t[ok],p[ok],s[ok],e[ok]

def candidate(tic,sign,rank,kind):
    u=pd.read_csv(rs.file(tic))
    z=u[(u.sign==sign)&(u['rank']==rank)&(u.kind==kind)]
    assert len(z)==1
    x=next(z.itertuples(index=False))
    assert rs.hashlist(load(tic))==x.sources
    return mf.seed(x)

def clock_metrics(slots,seed,code,pow):
    res,post=lc.fit(seed,slots,code,pow)
    if not res:return {},None,None
    b,p,d,a,h=[v[2]for v in res['summary'].values()]
    logs=np.array([lc.loglike(np.asarray([[b,p,d,a,h]]),u)[0] for u in slots])
    alt=np.array([lc.loglike(np.asarray([[b,p,d,a,-h]]),u)[0] for u in slots])
    total=logs.sum()
    cycles=np.array([u['cycle']for u in slots])
    metrics=dict(n=len(slots),epochs=len(np.unique(cycles)),btjd=b,period=p,hours=d,ingress=a,dep=h,
        ess=res['ess'],evidence=res['local_log_mean_ratio'],peak=res['peak_lnL'],ll=total,reverse=alt.sum(),
        min=logs.min(),drop=total-logs.max(),few=sum(logs>0),dom=logs.max()/max(1.,total),
        odd=logs[cycles%2==1].sum(),even=logs[cycles%2==0].sum(),
        minsec=min(total-logs[np.array([u['sec']==s for u in slots])].sum()for s in set(u['sec'] for u in slots)))
    return metrics,res,post

def checkups(frame):
    """Candidates and counterexamples on equal criteria."""
    q=frame[(frame.P>=frame.prv*.91)&(frame.P<=frame.pem*1.10)&
      (frame.rp<2.9)&(frame.p_n>=2)&(frame.p_z>=5.65)&(frame.s_z>=4.)&
      (frame.q_z>=3.9)&(frame.p_drop>=2.1)&(frame.p_rms<2.2)&
      (frame.p_chi<4)&(~frame.harmonic)&(frame.p_peak<9)&(frame.dr.between(.39,1.3))].copy()
    q['order']=(q.p_z+np.minimum(q.q_z,q.p_z)+np.minimum(q.s_z,q.p_z)+.9*q.p_drop)/3.9
    return q.sort_values(['order','tic'],ascending=[False,True])
def screen(maxn=200):
    t=checkups(pd.read_csv(AUDIT/'assessment_rank.csv.gz'))
    print(t.groupby('sign').order.describe(),flush=True)
    folder=AUDIT/'gp';folder.mkdir(exist_ok=True)
    rows=[]
    for sign in (1,-1):
        sub=t[t.sign==sign].groupby('tic',sort=False).head(2).iloc[:maxn]
        for n,r in enumerate(sub.itertuples(index=False)):
            if not n%20:print(sign,n,r.tic,flush=True)
            k=(r.tic,r.sign,r.rank,r.kind)
            f=folder/('%d_%d_%d_%s.json'%k)
            if f.exists():q=json.loads(f.read_bytes())
            else:
                seed=candidate(*k)
                d=list(dataset(r.tic));q={}
                for word,c,degree,short in [('p',2,1,False),('q',2,2,True)]:
                    slots=mf.windows(d,seed,c,degree,short)
                    m,*_=clock_metrics(slots,seed,r.tic,12)
                    q.update({word+'gp_'+key:float(v) for key,v in m.items()})
                save(f,json.dumps(q,allow_nan=False).encode())
            rows.append({**r._asdict(),**q})
    w=pd.DataFrame(rows)
    w['gp_score']=.44*w.pgp_evidence+.30*w.qgp_evidence+.13*w.pgp_drop+.13*w.qgp_drop
    w.sort_values(['gp_score','tic'],ascending=[False,True],inplace=True)
    w.to_csv(AUDIT/'gp_rank.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    for sign,a in w.groupby('sign'):
        print(a.drop_duplicates('tic').iloc[:10][['tic','P','rp','flux','p_n','p_z','pgp_evidence','qgp_evidence','pgp_drop','gp_score']].round(3).to_string(index=False))
def path(tic,sg,rank,kind):
    return HERE/'native'/str(tic)/('%d_%d_%s'%(sg,rank,kind))
def more(tic,sg,rank,kind):
    k=(tic,sg,rank,kind);out=path(*k);out.mkdir(exist_ok=True,parents=True)
    seed=candidate(*k);mf.dump(out/'seed.json',seed)
    d=list(dataset(tic,native=True))
    for tag,c,degree,short,power in [('primary',2,1,False,16),('sap',3,1,False,14),('short',2,2,True,14)]:
        slots=mf.windows(d,seed,c,degree,short)
        stats,res,post=clock_metrics(slots,seed,tic,power)
        if not stats:
            print(k,tag,'uncovered',flush=True);continue
        flags={key:float(v)for key,v in stats.items()}
        mf.dump(out/(tag+'.json'),dict(metrics=flags,result=res))
        print(k,tag,' '.join('%s=%.5g'%(u,flags[u])for u in ('period','hours','dep','evidence','drop','ess')),flush=True)
        if tag=='primary':
            b=post.to_csv(index=False).encode()
            f=out/'draws.csv'
            if f.exists():assert f.read_bytes()==b
            else:save(f,b)
            ev=events(spec(d),stats['period'],stats['btjd'],stats['hours']/24.)
            eventfile=out/'events.csv'
            b=pd.DataFrame(ev).to_csv(index=False).encode()
            if eventfile.exists():assert eventfile.read_bytes()==b
            else:save(eventfile,b)
def deep(filename):
    for t,s,r,h in json.loads(Path(filename).read_bytes()):more(int(t),int(s),int(r),h)
if __name__=='__main__':
    if sys.argv[1]=='screen':screen(int(sys.argv[2]))
    if sys.argv[1]=='deep':deep(sys.argv[2])

