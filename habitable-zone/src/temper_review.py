"""Discovery-only local Kepler review and control table for the extension."""
from temper_discovery import *
import kepler_review as kr
from kepler_search import delta,STEP
from types import SimpleNamespace
WORK=Path('temper_review')
def pieces(r,plan):
    kr.known=known
    return kr.spec(kr.lightcurves(r,recover(r,plan,False)))
def calendar(x,v):
    t={}
    for r in x[x.control].itertuples(index=False):
        if not receipt(r.KIC).exists():continue
        for m,g,*_ in recover(r,v,False):
            q=m['QUARTER']
            if len(g)>len(t.get(q,[])):t[q]=g
    assert set(t)==set(range(1,18))
    return t
def windows(a,r,cal,mode):
    p=a.P;b=a.T;d=a.D
    sec=[]
    for q in map(int,getattr(r,mode).split()):
        t=cal[q]
        for i in range(int(np.ceil((t[0]-b)/p)),int(np.floor((t[-1]-b)/p))+1):
            tc=b+i*p
            n=np.searchsorted(t,tc+.5*d)-np.searchsorted(t,tc-.5*d)
            if n*STEP>.62*d and not any(abs(delta(tc,f,c))<.9*dur+d*.5 for f,c,dur in known(r.KIC)):
                sec.append(q)
    return sec
def control(r,rec,cal):
    rows=[]
    for k in catalogue()[r.KIC]:
        if not k.benchmark:continue
        p=k.koi_period;b=k.koi_time0bk;d=k.koi_duration/24
        hits=[s for s in rec['scans'] if s['sign']==1 and abs(s['P']-p)<.002*p and abs(delta(s['T'],p,b))<.83*d]
        a=SimpleNamespace(P=p,T=b,D=d)
        tr=windows(a,r,cal,'train');te=windows(a,r,cal,'test')
        act=sum(sum(abs(delta(t,p,b))<.5*d)*STEP/d for m,t,*_ in recover(r,PLAN,False))
        rows.append(dict(KIC=r.KIC,name=k.kepler_name,koi=k.kepoi_name,kind=k.koi_disposition,P=p,T=b,hour=24*d,
             zcat=k.koi_model_snr,nominal_train=len(tr),equivalent=act,nominal_test=len(te),rank=hits[0]['rank']if hits else 0,
             z=hits[0]['z']if hits else 0.,best=max([s['z']for s in rec['scans']if s['sign']==1]+[0.]),
             anti=max([s['z']for s in rec['scans']if s['sign']==-1]+[0.])))
    return rows
def fit_one(row,series):
    a=SimpleNamespace(**row)
    ev=kr.events(series,a.P,a.T,1.12*a.D)
    z={s+'_'+k:v for s in 'pqs'for k,v in kr.measure(ev,s,a.sign).items()}
    z.update(kr.prior_match(a.KIC,ev,a.D))
    used=[r for r in ev if r['series']=='p']
    if used:
        z['season']=len(set(r['sec']%4 for r in used))
        z['min_sector']=min(r['sec']for r in used)
        z['max_sector']=max(r['sec']for r in used)
        z['dates']=' '.join('%.5f'%r['tc']for r in used)
        z['values']=' '.join('%.2f'%(a.sign*r['z'])for r in used)
        z['orders']=' '.join(str(r['sec'])for r in used)
        z['exposure_digest']=hashlib.sha256(json.dumps(rec_hash(used),sort_keys=True).encode()).hexdigest()
    return z
def rec_hash(used):
    return [dict(q=int(s['sec']),n=int(s['n']),cycle=int(s['cycle']),t=round(float(s['tc']),9))for s in used]
def inspect(r,rec,cal,v,lock):
    stars=('KIC','control','ra','dec','kepmag','tm_designation','nknown','nfp','RUWE','Teff','Mass','Rad','prv','prg','pmg','pem','z1','train','test')
    meta={k:getattr(r,k)for k in stars}
    pool=rec['scans'];series=None;out=[]
    for row in pool:
        u=SimpleNamespace(**row)
        opp=max([s['score'] for s in pool if s['sign']!=u.sign]+[0.])
        strength=u.score-.33*max(np.clip(opp,0,14)-6,0)-.57*max(np.sqrt(u.chi)-1.32,0)
        take=(.29<=u.rp<3.15 and .32<u.dr<=1.41 and .91*r.prv<=u.P<=1.04*r.pem and u.z>=5.95 and u.drop>=3.5
                   and (strength>=5.66 or (r.nknown and u.rank<=3 and strength>=5.32)))
        if not take and not(r.control and u.rank<=3):continue
        w=windows(u,r,cal,'test')
        if not w and not r.control and u.z<7.65:continue
        if series is None:series=pieces(r,v)
        z=fit_one(row,series)
        out.append(dict(**{**meta,**row,**z},opp=opp,strength=strength,approximate_test=' '.join(map(str,w)),
                        expected_events=len(w),receipt_sha=hashf(receipt(r.KIC))))
    return out
def rate(t):
    t=t.dropna(subset=['p_z']).fillna(0).copy()
    t['possible_tce']=(t.tce_n>=2)&(t.tce_fraction>=.4)
    t['sensitive']=(t.p_z>1.7*t.q_z+.9)|(t.s_z<.55*t.p_z-.8)
    t['rating']=.43*np.minimum(t.z,t.p_z)+.19*np.minimum(t.z,t.q_z)+.20*np.minimum(t.z,t.s_z)+.18*t.p_drop-.31*np.maximum(t.opp.clip(0,14)-6.1,0)-.45*np.maximum(np.sqrt(t.p_chi)-1.36,0)-.4*np.maximum(t.p_rms-1.42,0)-.33*np.maximum(-t.p_worst-1.6,0)-.42*t.sensitive-.3*(t.p_peak>8)
    t['expected_z']=t.p_z*np.sqrt(t.expected_events/t.p_n.clip(lower=1))
    t['radius_local']=t.Rad*109.076*np.sqrt(np.maximum(0,t.p_depth)*1.e-6)
    return t.sort_values(['rating','KIC'],ascending=[False,True])
def run(a,b,miss=False):
    global PLAN
    x,PLAN=verify_plan();mask_setup()
    cal=calendar(x,PLAN);lock=hashf(C/'allocation.json')
    tab=[];bench=[];n=0;holes=0
    for r in x.iloc[a:b].itertuples(index=False):
        k=r.KIC
        if not receipt(k).exists():continue
        d=read(k)
        assert d['lock']==lock
        n+=1
        if r.control:bench.extend(control(r,d,cal))
        z=WORK/f'{k}.json'
        if not z.exists() and not miss and not cached(k).exists():holes+=1;continue
        if not z.exists():
            rows=inspect(r,d,cal,PLAN,lock)
            save(z,json.dumps(rows,default=float).encode())
        rows=json.loads(z.read_bytes())
        assert all(h['receipt_sha']==hashf(receipt(k)) for h in rows)
        tab.extend(rows)
    print('processed',n,'uncached pending',holes,'fits',len(tab))
    if bench:
        pd.DataFrame(bench).to_csv(WORK/'bench.csv',index=False)
        d=pd.DataFrame(bench)
        print(d.groupby(['kind',d.equivalent>=2.5]).agg(total=('KIC','size'),found=('rank',lambda k:sum(k>0))))
    if not tab:return
    t=rate(pd.DataFrame(tab))
    t.to_csv(WORK/f'rank_{a}_{b}.csv',index=False)
    for sign in [1,-1]:
        u=t[~t.control&~t.possible_tce&(t.sign==sign)&(t.expected_events>0)&(t.P>=.98*t.prv)&(t.P<=t.pem)].drop_duplicates('KIC')
        print('sign',sign,len(u),'6+',sum(u.rating>6.),'7+',sum(u.rating>7.))
        print(u['KIC rank P dr rp z p_z s_z p_drop expected_z season nknown tce_n rating'.split()].head(10).round(2).to_string(index=False))
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),'--restore'in sys.argv)

