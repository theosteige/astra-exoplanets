"""Discovery-only local shape, clock and false-alarm diagnostics.

The two flux extractions are scored separately. Analysis of science targets
uses only discovery data. Six systems have already been spent as controls.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib,math,sys,time
import pandas as pd,numpy as np
import frontier_duos as du
from frontier_duos import fc,fd,fr
from mix_fit import windows,fit
from local_clock import loglike
from scipy.special import logsumexp
import tess_stars2px as tp

B=fd.W/'fits'
# Nominal transits of spent checks, from the retained PS composite records.
# No duration for TOI-1452 b in that table. Use two hours as an initial guess.
known={
'LHS 1140 b': (1399.93000,24.737230,2.15,1.730),
'TOI-1452 b': (1691.53210,11.062010,2.,1.672),
'TOI-715 b': (2002.63051,19.288004,1.980,1.550),
'LP 890-9 c': (2520.70598,8.457463,.9593,1.367),
'TOI-4336 A b': (2335.57275,16.336351,2.080,2.137),
'TOI-2257 b': (2007.97949,35.189346,3.846,2.194)}
core='order source_id tic sign rank P T D depth merit kind'.split()
def design():
    groups=[]
    for tag,paths in [('ap',fr.D.glob('c_*.csv.gz')),('co',fc.C.glob('stage[0-4]_k110_0_*_review.csv.gz'))]:
        d=pd.concat([pd.read_csv(p) for p in sorted(paths)],ignore_index=True)
        z=d.query("order>0 & p_n>=3 & r_cons>.35 & r_cons<=2.85 & q_z>=3.1 & coh>=4.4 & merit>4.6 & tic>0")
        z=z.sort_values('merit',ascending=False).drop_duplicates(['order','sign'])
        groups.append(z[core].assign(source=tag))
    s=pd.concat(groups)
    s=s.sort_values('merit',ascending=False).drop_duplicates(['order','sign'])
    a=pd.concat([pd.read_csv(du.D/f'anchors{i}.csv.gz')for i in range(5)],ignore_index=True)
    d=pd.concat([pd.read_csv(du.D/f'aliases{i}.csv.gz')for i in range(5)],ignore_index=True)
    x=d.query('predicted>=2 & dr<=1.53 & p_check>=-2.5 & s_check>=-2.5 & flux<1.85')
    keys=['order','sign','rank']
    v=a.query('order>0 & r_fit<=2.82 & weak>2.25 & tic>0').merge(x[keys+['period']],on=keys)
    v['P']=v.period
    f=pd.concat([s,v[core].assign(source='pair')],ignore_index=True)
    z,_,_=fd.verify()
    for r in z[z.order<=0].itertuples(index=False):
        t,p,h,rp=known[r.control]
        assert abs(r.period_published-p)<.001
        f.loc[len(f)]=[r.order,r.source_id,r.tic,1,0,p,t,h/24.,(rp/109.076/r.rad)**2*1.e6,0.,'control','known']
    assert set(f.source_id)<=set(z.source_id) and f.tic.min()>0
    return f.sort_values(['order','sign','T','P']).reset_index(drop=True).assign(index_=np.arange(len(f)))
def get(r,vis):
    vv=tuple(fd.SimpleNamespace(**s) for s in vis)
    g=r['source_id']
    assert max(o.sec for o in vv)<=55
    data,m=fd.load(g,vv)
    assert m['tic']==[r['tic']]
    lookup={q['sector']:q for q in m['visits']}
    for h,t,p,s,n in data:
        q=lookup[h['SECTOR']]
        h.update(sha256=q['sha'],url=q['server']+q['key'])
        assert h['SECTOR']<=55 and int(h['GAIADR3'])==g and h['p']=='cal_aper_flux' and h['s']=='cal_psf_flux'
    return data,m['npz']
def forecast_late(draw,mids):
    # Nominal sector geometry only. No dates, flux, gaps or quality words
    # from the reserved products. Use unique events in overlapping sectors.
    x=draw.iloc[::8];p=x.period.to_numpy();b=x.btjd.to_numpy()
    if not len(mids):return dict(pred=0,times=0,clocks=0,sigmax=np.nan)
    cycles=np.arange(np.min(np.floor((min(mids)-14.-b)/p)),np.max(np.ceil((max(mids)+14.-b)/p))+1)
    t=b[:,None]+p[:,None]*cycles
    close=np.abs(t[:,:,None]-mids)
    good=np.min(close,axis=2)<12.25
    f=np.mean(good,axis=0)
    span=np.diff(np.quantile(t,[.16,.84],axis=0),axis=0)[0]*12.
    return dict(pred=f.sum(),times=int((f>.5).sum()),
        clocks=np.sum(f/np.sqrt(1.+(span/(x.hours.median()*.55))**2)),
        sigmax=span[f>.5].max(initial=0.))
def evaluate(arg):
    r,vis,rad,mids,deep=arg
    data,f=get(r,vis)
    pred=dict(period=r['P'],btjd=r['T'],hours=r['D']*24.*(1. if r['order']<=0 else 1.10),
       sign=int(r['sign']),depth_ppm=abs(r['depth']))
    out=[dict(**r,sha256=f)]
    pc=None
    for tag,col,degree,short in [('p',2,1,False),('s',3,1,False),('q',2,2,True)]:
        slots=windows(data,pred,col,degree,short)
        m,samples=fit(pred,slots,int(r['tic']),power=(16 if tag=='p'else 15)if deep else (13 if tag=='p'else 12))
        if m is None:continue
        main=m['summary']
        t,p,h,ing,dep=[v[2]for v in main.values()]
        logq=m['local_log_mean_ratio']
        best=np.array(m['best'])[None,:]
        u=np.array([loglike(best,s)[0]for s in slots])
        assert np.allclose(u.sum(),m['peak_lnL'])
        stats=dict(t=t,p=p,h=h,ing=ing,dep=abs(dep),radius=109.076*rad*np.sqrt(abs(dep)*1.e-6),
                   ess=m['ess'],logq=logq,peak=u.sum(),low=u.min(),drop=u.sum()-u.max(),
                   odd=u[[s['cycle']%2==1 for s in slots]].sum(),n=len(slots),npos=(u>0.).sum())
        if tag=='p':
            pc=samples.iloc[::8].to_numpy()
            out[0].update(forecast_late(samples,mids),nroot=len(samples.drop_duplicates()),
                          dep_16=min(abs(y)for y in main['depth_ppm'][1:4]),
                          dep_84=max(abs(y)for y in main['depth_ppm'][1:4]))
        if pc is not None:
            same=np.stack([loglike(pc,s)for s in slots]).sum(axis=0)
            stats.update(anchor=np.median(same))
        out[0].update({tag+'_'+k:v for k,v in stats.items()})
        if deep:
            # Write only below the local exploratory cache.
            b=B/('refine_'+str(r['index_']))
            b.mkdir(parents=True,exist_ok=True)
            fc.save(b/(tag+'.csv.gz'),samples)
    return out[0]
def run(deep=False):
    B.mkdir(exist_ok=True)
    z,obs,_=fd.verify()
    stars=z.set_index('source_id')
    w=pd.read_csv(fd.S/'sectors.csv.gz')
    sc=tp.TESS_Spacecraft_Pointing_Data()
    mids=dict(zip(sc.sectors,sc.midtimes-2457000.))
    future={int(i):x.sec.map(mids).to_numpy()for i,x in w[w.sec.between(56,110)].groupby('order')}
    plan=design()
    fc.save(B/'seeds.csv.gz',plan)
    if deep:
        prior=pd.read_csv(B/'base.csv.gz')
        good=prior.query('order<=0 or (p_logq>6 & s_logq>4 & p_radius<3.1 & s_radius<3.6 & pred>.5 & q_anchor>1.5)')
        plan=plan[plan.index_.isin(good.index_)]
    print(len(plan),plan.groupby(['source','sign']).size().to_dict(),flush=True)
    tasks=[]
    for r in plan.to_dict('records'):
        g=r['source_id'];assert g in obs
        tasks.append((r,[q._asdict()for q in obs[g]],stars.at[g,'rad'],future.get(r['order'],np.empty(0)),deep))
    start=time.monotonic();ans=[]
    with ProcessPoolExecutor(2) as ex:
        for i,row in enumerate(ex.map(evaluate,tasks,chunksize=2),1):
            ans.append(row)
            if i%25==0:print(i,round(time.monotonic()-start,2),flush=True)
    fc.save(B/('deep.csv.gz'if deep else'base.csv.gz'),pd.DataFrame(ans))
if __name__=='__main__':
    assert __debug__
    run('--deep'in sys.argv)

