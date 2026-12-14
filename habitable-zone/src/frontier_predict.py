"""Use early TGLC data only. Select both signs; keep all qualifying aliases.

Seed metrics come from the explorer. The later test evaluates the posterior
prediction with its timing width and pays for all retained alternatives.
"""
import time,sys,json
from pathlib import Path
import numpy as np,pandas as pd
import tess_stars2px as tp
import frontier_fit as f
from frontier_fit import fd,fc,B
from concurrent.futures import ProcessPoolExecutor
HERE=fd.S/'validation'
C=fd.W/'prepared'
def selected(z):
    q=z.set_index('order')
    d=pd.read_csv(B/'base.csv.gz')
    d['geo']=d.p_dep/d.order.map(q.noise)*np.sqrt(.60*d.clocks*d.p_h)
    d['safe']=d.p_p/d.order.map(q.prv)
    good=d.query('order>0 & p_radius<=2.70 & s_radius<=3.55 & clocks>1.3 & pred>=1.8 & p_drop>3 & p_logq>2 & s_logq>2 & q_anchor>1.5 & p_npos>=2 & safe>.93 & geo>=2.25')
    good=good.loc[good.p_p<=1.04*good.order.map(q.pem)]
    assert len(good)==232 and good.groupby('sign').order.nunique().to_dict()=={-1:36,1:25}
    return good
def late():
    q=pd.read_csv(fd.S/'sectors.csv.gz').query('56<=sec<=110').copy()
    assert q.role.eq('closed').all()
    sc=tp.TESS_Spacecraft_Pointing_Data()
    q['mid']=q.sec.map(dict(zip(sc.sectors,sc.midtimes-2457000.)))
    assert q.mid.notna().all()
    return q
def run():
    z,obs,_=fd.verify()
    g=selected(z);q=late()
    c=pd.read_csv(B/'deep.csv.gz')
    d=pd.read_csv(B/'seeds.csv.gz')
    target=d[d.index_.isin(g.index_) & ~d.index_.isin(c.index_)]
    jobs=[]
    for r in target.to_dict('records'):
        sid=r['source_id']
        star=z.loc[z.source_id.eq(sid)].iloc[0]
        m=q.loc[q.source_id.eq(sid)].mid.to_numpy()
        assert len(m)==star.nlate
        jobs.append((r,[s._asdict() for s in obs[sid]],star.rad,m,True))
    start=time.monotonic()
    rows=[]
    C.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(2) as ex:
        for row in ex.map(f.evaluate,jobs):
            rows.append(row)
            if len(rows)%20==0:print(len(rows),len(jobs),round(time.monotonic()-start,2),flush=True)
    df=pd.concat([c[c.index_.isin(g.index_)],pd.DataFrame(rows)],ignore_index=True).sort_values('index_')
    assert len(df)==len(g) and set(g.index_)==set(df.index_)
    for col in ['order','tic','source_id','sign','sha256']:
        assert np.all(df.set_index('index_')[col]==g.sort_values('index_').set_index('index_')[col])
    fc.save(C/'forecast.csv.gz',df)
if __name__=='__main__' and sys.argv[1:] == ['fit']:
    assert __debug__
    run()
