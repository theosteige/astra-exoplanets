"""Deterministic raw-flux injections and sign reversals using discovery visits only."""
from scan import *
import hashlib
def transit(t,d,p,ep):
    # Cadence-average a trapezoid with a fixed 12 percent ingress.
    dt=np.nanmedian(np.diff(t));x=(t-ep+.5*p)%p-.5*p
    y=np.zeros(len(t));ii=np.flatnonzero(abs(x)<d+dt)
    if len(ii):
        u=x[ii,None]+dt*np.linspace(-.475,.475,20)
        y[ii]=np.clip((.5-abs(u)/d)/.12,0,1).mean(axis=1)
    return y
def draw(g,work,radius,sign,group):
    r,planned=work[g];path,m=paths(g);meta=read(m)
    assert meta['split']==SPLIT and sha(path)==meta['npz_sha256']
    assert not meta['skip']
    seed=int(hashlib.sha256(f'{g}/draw/{group}'.encode()).hexdigest()[:16],16)
    rng=np.random.default_rng(seed)
    per=r.p_venus*np.exp(rng.uniform(np.log(1.04),np.log(1.84)))
    dur=.0756*r.rad*(per/r.mass)**(1/3)*np.sqrt(1-rng.uniform(0,.89)**2)
    ep=1500.+rng.uniform(0,per)
    depth=(.0091577*radius/r.rad)**2
    curves=[];events=set();nominal=0.
    with np.load(path)as h:
        assert set(h.files)==set(meta['sectors'])
        for s in sorted(h.files,key=int):
            rec=meta['sectors'][s];cam,ccd,role=rec['cam'],rec['ccd'],rec['role']
            assert (int(s),cam,ccd,role)in planned
            u=h[s];delta=transit(u['t'],dur,per,ep)
            response=.84 if role=='T'else 1.
            for key in (['y']if role=='T'else['a','p']):
                u[key]-=sign*depth*response*delta
            q=build(g,u,int(s),cam,ccd)
            if q:
                curves.append(q);tr=transit(q.time,dur,per,ep)
                nominal+=np.sum((tr*depth*response/q.sig)**2)
                events.update(np.rint((q.time[tr>.25]-ep)/per).astype(int))
    if len(curves)<2:return
    peaks=scored(r,curves);same=[q for q in peaks if q['sign']==sign]
    def residual(v):
        ev=np.array(sorted(events))
        if not len(ev):return np.inf
        centers=ep+ev*per
        dt=(centers-v['epoch']+v['period']*.5)%v['period']-v['period']*.5
        return max(abs(dt))/dur
    matches=[i for i,v in enumerate(same)if abs(v['period']/per-1)<.002 and residual(v)<.75]
    found=same[matches[0]]if matches else None
    return dict(survey_id=r.survey_id,g=g,tier=r.tier,lane=r.lane,radius=radius,sign=sign,period=per,epoch=ep,dur=dur,depth=depth,nvisit=len(curves),tr_events=len(events),nominal=np.sqrt(nominal),index=matches[0]+1 if matches else 0,rank=found['rank']if found else 0,top=same[0]['rank']if same else 0,observed_period=found['period']if found else None,adjusted_span=residual(found)if found else None)
def report(df):
    print(df.assign(rank1=df['index']==1,listed=df['index']>0,multi=df.tr_events>=3,threshold=df['rank']>=6.25).groupby(['radius','sign']).agg(N=('g','size'),median_nominal=('nominal','median'),multi=('multi','sum'),in_list=('listed','sum'),top=('rank1','sum'),above=('threshold','sum')).round(2).to_string())
    for threshold in [5.,7.,9.,12.]:
        part=df[(df.nominal>=threshold)&(df.tr_events>=3)]
        print('nominal ≥',threshold,len(part),'in list',sum(part['index']>0),'top',sum(part['index']==1),'rank ≥6.25',sum(part['rank']>=6.25))
def run(lo=1,hi=350,n=120,group=1):
    work=jobs();rows=[];start=time.monotonic()
    gids=list(work)[lo-1:hi]
    assert all(paths(g)[1].exists()for g in gids)
    eligible=[g for g in gids if not read(paths(g)[1])['skip']]
    chosen=sorted(eligible,key=lambda g:hashlib.sha256(f'select{g}:{group}'.encode()).digest())[:n]
    destination=f'controls/injections_{lo}_{hi}_{group}.csv'
    for j,g in enumerate(chosen):
        for rr in (1.6,2.4):
            # Alternate signs by draw. Equal numbers in each radius group.
            rec=draw(g,work,rr,1 if (j+int(rr>2))%2 else -1,group)
            if rec:rows.append(rec)
        if (j+1)%12==0 or j+1==len(chosen):
            print('draws',len(rows),'stars',j+1,'elapsed',round(time.monotonic()-start,1),flush=True)
            pd.DataFrame(rows).to_csv(destination,index=False)
    report(pd.DataFrame(rows))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
