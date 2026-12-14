"""Optimize time-only pilot windows. No calls to any archive or data beyond time-stage outputs."""
from nv_meta import *
from nv_roster import K
LOCK='1ae8cda2979b96f188e7be7082d7dbae6b1a45dc9594662b043f8811689c0dd7'
def readmeta(r):
    f=D/'time'/(r['id']+'.csv');meta=json.loads(f.with_suffix('.json').read_bytes())
    if meta['lock']!=LOCK or meta['extracted']!=dig(f):raise ValueError(r['id'])
    return sorted(read(f),key=lambda x:float(x['time_jd']))
def groups(a):
    t=np.array([float(x['time_jd'])for x in a]);inst=np.array([x['instrument']for x in a])
    night=np.zeros(len(t),int)
    # Consecutive exposures within 13.2 h grouped across instruments. Never split a group.
    night[1:]=np.cumsum(np.diff(t)>.55)
    return t,inst,night
def calendar(a):
    t,inst,n=groups(a)
    x=[];labels=[]
    for j in np.unique(n):
        for z in sorted(set(inst[n==j])):
            q=t[(n==j)&(inst==z)]
            x.append((q.mean(),j,z));labels.append(z)
    return x
def sigwin(a,r,p):
    t,inst,n=groups(a)
    w=1./np.bincount(n)[n]
    center=t-t[0]
    rot=[float(x['P']) for x in read(D/'controls.csv')if x['host']==r['host']and x['transit']=='1']
    cols=[(inst==key)*1. for key in np.unique(inst)]+[center/np.ptp(t)]
    for P in rot:
        cols.extend([np.sin(2*np.pi*center/P),np.cos(2*np.pi*center/P)])
    q=np.linalg.qr(np.array(cols).T*np.sqrt(w[:,None]),mode='reduced')[0]
    phases=center[:,None]/p
    S=np.sin(2*np.pi*phases)*np.sqrt(w[:,None]);C=np.cos(2*np.pi*phases)*np.sqrt(w[:,None])
    S-=q@(q.T@S);C-=q@(q.T@C)
    u,v,z=np.sum(S*S,axis=0),np.sum(C*C,axis=0),np.sum(S*C,axis=0)
    floor=(u+v-np.sqrt((u-v)**2+4*z*z))/sum(w)
    ph=np.sort(phases%1.,axis=0);gap=np.max(np.diff(np.vstack((ph,ph[0]+1.)),axis=0),axis=0)
    return dict(n=len(t),nights=len(set(n)),span=np.ptp(t),eff=floor,gap=gap)
def metric(a,r,p,roles):
    tr,te=[sigwin([x for x,g in zip(a,roles)if g==s],r,p)for s in ('discovery','reserve')]
    good=(tr['eff']>=.23)&(te['eff']>=.18)&(tr['gap']<=.35)&(te['gap']<=.37)&(tr['span']>=2*p)&(te['span']>=p)
    score=good.mean()+.1*np.median(np.minimum(tr['eff'],te['eff']))-.07*np.mean(np.maximum(tr['gap'],te['gap']))
    return tr,te,good,score
def split(a,r):
    t,inst,n=groups(a);v=r['id'];dt=t-t[0]
    if v in ('v00','v02'):
        return np.where(dt<600.,'discovery','reserve'),1
    other='CARMENES'if v=='v01'else 'IRD'
    primary='Keck/KPF'if v=='v01'else 'SPIRou'
    assert set(inst)=={other,primary}
    prevent=np.zeros(len(t),bool)
    if v=='v01':prevent=dt>170.
    force=set(n[inst==other])
    live=[i for i in np.unique(n[(inst==primary)&~prevent])if i not in force]
    nblocks=(3,2,2)if v=='v01'else (5,4,4,3)
    # Pick complete contiguous groups. Protect adjacent days when they
    # coincide with a separate instrument. Never use any velocity or errors.
    rng=np.random.default_rng(6255 if v=='v01'else 1452)
    p=np.geomspace(float(r['pin']),float(r['pout']),161)
    tested=0;mx=-np.inf;seen=set()
    for iteration in range(2000):
        hold=force.copy()
        for width in nblocks:
            start=rng.integers(0,len(live)-width+1)
            hold.update(live[start:start+width])
        flag=tuple(sorted(hold))
        if flag in seen or len(hold)!=len(force)+sum(nblocks):continue
        seen.add(flag)
        roles=np.where(prevent,'exclude',np.where(np.isin(n,list(hold)),'reserve','discovery'))
        tr,te,good,score=metric(a,r,p,roles)
        tested+=1
        if score>mx:mx=score;best=roles
        if tested==400:break
    return best,tested
def run():
    if (D/'allocation.json').exists():raise FileExistsError
    rows=allowed(LOCK);registry=[];stats=[];events=[];curves=[];exact=[]
    for r in rows:
        a=readmeta(r);v=r['id'];t,inst,n=groups(a)
        if v not in ['v00','v01','v02','v03']:
            registry.append(dict(id=v,host=r['host'],n=len(t),nights=len(set(n)),span=np.ptp(t),role='metadata_only'))
            continue
        roles,tested=split(a,r)
        registry.append(dict(id=v,host=r['host'],n=len(t),nights=len(set(n)),span=np.ptp(t),role='pilot'))
        for q,row in enumerate(a):events.append(dict(**row,host=r['host'],group=int(n[q]),role=roles[q]))
        p=np.geomspace(float(r['pin']),float(r['pout']),1401)
        tr,te,ok,score=metric(a,r,p,roles)
        sep=np.min(abs(t[roles=='discovery'][:,None]-t[roles=='reserve']))
        assert sep>.55 and tr['nights']>=20 and te['nights']>=12
        report=dict(id=v,host=r['host'],attempts=tested,pass_fraction=ok.mean(),coverage=round(score,5),gap_days=sep,
            ntr=tr['n'],ntest=te['n'],ntr_nights=tr['nights'],ntest_nights=te['nights'],span_tr=tr['span'],span_test=te['span'],
            n_excluded=int(sum(roles=='exclude')),min_access=p[ok].min()if ok.any()else '',max_access=p[ok].max()if ok.any()else '')
        print(report,flush=True);stats.append(report)
        sigma=min(num(x['error'])for x in read(D/'controls.csv')if x['host']==r['host']and x['error']and x['transit']=='1')
        nights=tr['nights']+te['nights']
        for j,period in enumerate(p):
            kt=K(3.,period,float(r['mass']))
            cur=dict(id=v,period=period,geometry=int(ok[j]),gap_tr=tr['gap'][j],gap_test=te['gap'][j],eff_tr=tr['eff'][j],eff_test=te['eff'][j],
                z3_tr=kt/sigma*np.sqrt(max(0.,tr['eff'][j])*tr['nights']/nights),z3_test=kt/sigma*np.sqrt(max(0.,te['eff'][j])*te['nights']/nights))
            curves.append(cur)
    q=[np.sort([float(x['time_jd'])for x in readmeta(r)if x['instrument']in ('HN','HARPS-N')])for r in rows[8:10]]
    assert len(q[0])==96 and np.array_equal(*q)
    write(D/'calendar.csv',registry);write(D/'parts.csv',events);write(D/'geometry.csv',stats);write(D/'phase.csv.gz',curves)
if __name__=='__main__':run()
