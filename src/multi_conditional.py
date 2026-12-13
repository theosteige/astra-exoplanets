"""Sensitivity of astrophysical FPP to excluding spatially disfavored stars.
Always retain the original FPP, NFPP. No extrapolation to instrumental FA.
Diagnostic cuts are retrospective and are NOT new TRICERATOPS thresholds.
"""
from pathlib import Path
import numpy as np,pandas as pd
from functools import lru_cache
U=Path('results/bright')
V=U/'validation'
A,B,J,G=80682484,28116365,356158613,63698669
@lru_cache(None)
def screen(t):
    z=pd.read_csv(U/'location'/f'{t}_nulling.csv',dtype={'ID':str})
    m=z[z['mode']!='raw'].groupby('ID').agg(worst=('zsector','min'),p=('p','max'),zmin=('zmin','min'),medsep=('medsep','first'),T=('T','first'),req=('req','first'),counter=('alt_zfloor','max'))
    primary=z[(z['mode']=='motion')&(z.how=='mix')&(z.cal=='emp')].set_index('ID')
    m=m.join(primary[['zfloor','p','zmin']].add_prefix('primary_'))
    m['remove']=(m.worst>=3.)&(m.p<.005)&(m.primary_zmin>2.)
    m['tight']=(m.worst>=5.)&(m.p<.001)&(m.zmin>=3.)
    m['far']=(m.medsep>12.)&m.remove
    m['any']=True
    m.to_csv(V/str(t)/'screen.csv')
    return m
def evaluate(x,t,remove):
    close=x.ID!=str(t)
    good=x.scenario.isin(['TP','DTP','PTP'])&~close
    eb=x.scenario.str.contains('EB')
    q=x[~x.ID.isin(remove)].prob
    q=q/q.sum()
    return dict(fpp=1.-q[good].sum(),nfpp=q[close].sum(),eb=q[eb].sum(),pother=q[~eb&~good].sum())
def rec(f):
    t,curve,mult,tag,star,scale,N,ns,seed=f.stem.split('_')
    t=int(t)
    x=pd.read_csv(f,dtype={'ID':str})
    rec=dict(tic=t,curve=curve,mult=float(mult),tag=tag,stars=star,scale=float(scale),N=int(N),ns=int(ns),trial=int(seed))
    h=screen(t)
    ids=set(x.ID)-{str(t)}
    rec.update(nnear=len(ids),missing=' '.join(sorted(ids-set(h.index))))
    base=evaluate(x,t,set())
    assert np.allclose([base['fpp'],base['nfpp']],[x.FPP.iat[0],x.NFPP.iat[0]],atol=1e-10)
    rec.update(base)
    for q in ['remove','tight','far','any']:
        u=ids.intersection(h.index[h[q]])if q!='any'else ids
        out=evaluate(x,t,u)
        rec.update({q+'_'+k:v for k,v in out.items()})
        rec[q+'_n']=len(u)
    return rec
def report():
    x=pd.DataFrame([rec(f)for f in sorted(V.glob('[0-9]*/*.csv'))if f.stem.rsplit('_',1)[-1].isdigit()])
    x.to_csv(V/'scenarios.csv',index=False)
    gp=x.groupby(['tic','curve','mult','tag','stars','scale','N','ns'])
    g=gp.median(numeric_only=True).drop(columns='trial')
    g['trials']=gp.size()
    for k in ['fpp','nfpp','remove_fpp','remove_nfpp','tight_fpp','tight_nfpp']:
        g[k+'_min']=gp[k].min();g[k+'_max']=gp[k].max()
    g=g.reset_index();g.to_csv(V/'statistics.csv',index=False)
    print('Runs',len(x),'unknown neighbors',sum(x.missing!=''))
    print(g[(g.N>200000)&(g.tag=='main')&(g.scale==1)][['tic','curve','mult','stars','trials','nnear','remove_n','fpp','nfpp','remove_fpp','tight_fpp','far_fpp','eb']].round(7).to_string(index=False))
    return g
if __name__=='__main__':report()

