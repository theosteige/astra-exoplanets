"""Conditional ephemeris inference for discovery-period shortlist only."""
from pathlib import Path
import numpy as np, pandas as pd, sys, math, hashlib, time
from local_clock import loglike,fit
from mix_fit import windows
from frontier_fit import forecast_late
import far_local as fl
from far_local import fs
import far_rotation as rot
W=fs.SCAN/'fit'
def code(r):
    return f'{r.tic}_{r.sign}_{r.kind}_{r.rank}'
def trials(a):
    d=a[(a.rp<=2.84)&~a.harmonic&(a.p_n>=2)&(a.s_z>3.)&(a.p_rms<2.6)].copy()
    d=d[(d.rating>=5.19)|((d.rating>4.84)&(d.p_n>=4)&(d.p_drop>4.85))|((d.rating>4.96)&(d.p_n==2)&(d.p_z>6))]
    return d.groupby(['tic','sign'],sort=False).head(3).reset_index(drop=True)
def geometry():
    a,b=fs.verify()
    x=pd.read_csv(fs.fd.D/'roles.csv')
    c=x.loc[x.role=='closed']
    assert set(a)==set(c.tic)
    assert all(not set(g.sector)&set(b[tic]) for tic,g in c.groupby('tic'))
    return {t:g.midpoint.to_numpy()for t,g in c.groupby('tic')}
def evaluate(r,mids,deep=False):
    tic=int(r.tic);tagid=code(r)
    data=fs.data_for(tic)
    assert r.sources==hashlib.sha256('\n'.join(m['sha256']for m,*_ in data).encode()).hexdigest()
    rec=r._asdict()
    pred=dict(btjd=r.T,period=r.P,hours=r.D*24*1.12,sign=r.sign,depth_ppm=abs(r.depth))
    outp=W/('full'if deep else 'pass1')
    modes=[('p',data,2,1,False),('s',data,3,1,False),('q',data,2,2,True)]
    peaks,c=rot.get_clock(data,pd.Series(rec))
    has=c is not None and c['repeat']>=max(4,.32*len(data))
    if c is not None:rec.update({'var_'+k:v for k,v in c.items()})
    rec['stable']=has
    if has:
        modes.append(('masked',rot.evolve(data,pd.Series(rec),c),2,1,False))
    samples0=None
    for tag,x,j,k,l in modes:
        b=windows(x,pred,col=j,degree=k,narrow=l)
        m,draws=fit(pred,b,tic,power=(16 if tag=='p'else 15)if deep else (13 if tag=='p'else 12))
        if m is None:continue
        t,p,h,ing,dep=[v[2]for v in m['summary'].values()]
        u=np.array(m['lnL_at_best']);assert abs(u.sum()-m['peak_lnL'])<1e-6
        odd=np.array([s['cycle']%2 for s in b],bool)
        d=dict(t=t,p=p,h=h,i=ing,d=abs(dep),r=r.rad*109.076*math.sqrt(abs(dep)*1.e-6),
             ll=m['local_log_mean_ratio'],n=len(b),np=(u>0).sum(),best=u.sum(),leave=u.sum()-u.max(),
             worst=u.min(),odd=u[odd].sum(),even=u[~odd].sum(),ess=m['ess'])
        if tag=='p':
            samples0=draws.iloc[::8].to_numpy()
            rec.update(forecast_late(draws,mids))
            rec.update(depth16=min(abs(q)for q in m['summary']['depth_ppm'][1:4]),
                depth84=max(abs(q)for q in m['summary']['depth_ppm'][1:4]))
        if samples0 is not None:d['cross']=np.median(np.stack([loglike(samples0,s)for s in b]).sum(axis=0))
        rec.update({tag+'_'+k:v for k,v in d.items()})
        if deep:
            fs.save(draws,outp/tagid/(tag+'.csv.gz'))
            q=pd.DataFrame(m['visits']).assign(lnL_at_best=u)
            fs.save(q,outp/tagid/(tag+'_visits.csv.gz'))
    return pd.DataFrame([rec])
def summary(deep=False,draft=True):
    src=W/('full'if deep else 'pass1')
    a=pd.concat([pd.read_csv(f) for f in sorted(src.glob('*.csv.gz'))],ignore_index=True).copy()
    if not draft:
        k=trials(fl.collect(False))
        if deep:k=select(summary(False,False))
        assert set(code(r) for r in k.itertuples(index=False))==set(code(r)for r in a.itertuples(index=False))
    a['fit_score']=np.minimum(a.p_ll,np.minimum(a.s_ll+.8,a.q_ll+1.5))
    if 'masked_ll' in a:a.loc[a.stable,'fit_score']=np.minimum(a.loc[a.stable,'fit_score'],a.loc[a.stable,'masked_ll']+1.)
    return a.sort_values(['fit_score','tic','sign'],ascending=[False,True,False])
def select(a):
    # Exploratory filter picked after seeing the first 182 scores of both signs.
    good=((a.fit_score>7.6)&(a.p_leave>8)&(a.p_r<=2.72)&(a.pred>=1.95))
    small=((a.fit_score>6.25)&(a.p_leave>6.8)&(a.p_r<=1.72)&(a.pred>=2.9))
    return a[(good|small)&(a.p_n>=2)].groupby(['tic','sign'],sort=False).head(2)
def show(a):
    for s in [1,-1]:
        g=a.loc[(a.sign==s)]
        print('sign',s,'N',len(g),'stars',g.tic.nunique(),'LL10+',sum(g.fit_score>10.))
        print(g.drop_duplicates('tic')[['tic','P','p_r','p_n','p_ll','q_ll','s_ll','p_leave','fit_score','stable','times']].head(5).round(2).to_string(index=False))
def run(deep=False):
    a=select(summary(False))if deep else trials(fl.collect())
    folder=W/('full'if deep else 'pass1')
    g=geometry()
    print('trials',len(a),a.tic.nunique(),flush=True)
    t0=time.monotonic()
    count=0
    for r in a.itertuples(index=False):
        where=folder/(code(r)+'.csv.gz')
        if where.exists():continue
        fs.save(evaluate(r,g[r.tic],deep),where)
        count+=1
        if count<4 or count%10==0:print(count,r.tic,round(time.monotonic()-t0,2),flush=True)
    print('complete',count)
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='run':run()
    elif sys.argv[1]=='full':run(True)
    elif sys.argv[1]=='table':
        for deep,tag in [(False,'estimates'),(True,'deep')]:
            a=summary(deep,False)
            fs.save(a,fs.RPT/(tag+'.csv.gz'));show(a)
    else:raise ValueError(sys.argv[1])

