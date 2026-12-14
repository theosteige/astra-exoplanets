"""Run the already spent C18 control stars and a known C5 system offline."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from fill_return_score import project,both,inject,raw,GRID,DSTEP,DEPTH,SEED,BANDS,clock
from fill_return_data import authorize,control,known,CTRL,roster,PLAN,OUT,read,emit
from fill_pixels_access import PLAN as PIX
from relay_power import interval

LEDGER=OUT/'controls'
TOL=.041

def anchors():
    a=control(CTRL)
    left=np.nanmin(a.t);right=np.nanmax(a.t)
    grid=np.arange(left,right,DSTEP)
    scores=project(a,grid)
    s=read(PIX/'controls.csv')
    assert set(s.epic)=={CTRL}and len(s)==2
    examples=[];stats=[]
    for r in s.itertuples():
        t=r.epoch+np.arange(-10,80)*r.period
        t=t[(t>left)&(t<right)]
        j=np.rint((t-left)/DSTEP).astype(int).clip(0,len(grid)-1)
        for epoch,i in zip(t,j):
            u=raw(a,epoch)
            val=dict(epic=CTRL,name=r.source,period=r.period,center=epoch,nearest=grid[i],**(u or {}))
            for name,z in scores.items():
                val[name+'_ok']=z.ok[i]
                if z.ok[i]:
                    val[name+'_z']=z.z[i];val[name+'_d']=z.d[i]
            examples.append(val)
        g=pd.DataFrame(examples)
        g=g[g.name==r.source]
        for k in ('fc','sf','pdc','raw'):
            y=g[k+'_z'].dropna().values
            stats.append(dict(epic=CTRL,name=r.source,method=k,opportunities=len(g),valid=len(y),
                z_clipped=np.clip(y,-6.,6.).sum()/np.sqrt(max(1,len(y))),n_pos=np.sum(y>=3.),n_neg=np.sum(y<=-3.),
                median=np.median(y),peak=np.max(y),inverted=-np.min(y),mean_ppm=g[k+'_d'].median()))
    f=pd.DataFrame(stats)
    emit(LEDGER/'known_events.csv',pd.DataFrame(examples))
    emit(LEDGER/'known.csv',f)
    print(f[['name','method','valid','z_clipped','n_pos','n_neg']].round(2).to_string(index=False),flush=True)


def rules(null):
    p=null[null.status=='ok'].copy()
    z=p.groupby('epic').agg(n=('sign','size'),maximum=('stat','max'),passes=('pass_local','max'),
           evidence=('evidence','max'),zmax=('zmax','max'),sigma=('fc_sigma','max')).reset_index()
    assert set(z.n)=={2}
    return z


def compare(r,y,ref):
    # The null unit is the entire star. Treat both signs as one maximum.
    loc=r.get('pass_local',False)
    opposite=y.get('pass_local',False)
    stat=float(r.get('stat',-1000.))
    p=(1.+np.sum(ref.maximum.values>=stat))/(len(ref)+1.)
    return dict(calibrators=len(ref),pstar=p,p_accepted=p<=.02,anti=bool(opposite),
                sign_pass=bool(loc and not opposite and p<=.02 and len(ref)>=75))


def calibration():
    stars=roster()
    rng=np.random.default_rng(SEED)
    (lo,hi),=interval(18)
    q=np.flatnonzero((GRID>lo)&(GRID<hi))
    h=clock()[q]
    trial=rng.choice(q,p=h/h.sum(),size=len(stars))
    x=pd.DataFrame(dict(epic=list(stars),index_trial=trial,t0=GRID[trial]+rng.uniform(-.5*DSTEP,.5*DSTEP,len(trial)),amp=DEPTH))
    emit(PLAN/'injections.csv',x)
    records=[]
    for i,r in enumerate(x.itertuples()):
        a=control(r.epic)
        for src in (0,1,-1):
            b=a if not src else inject(a,r.t0,src*r.amp)
            bothsign,s=both(b)
            for sign,(u,full)in bothsign.items():
                m=dict(epic=r.epic,channel=a.channel,kind=src,epoch_inj=r.t0,mag=stars[r.epic].mag,
                    at_truth=bool(s['fc']is not None and s['fc'].ok[r.index_trial]),**u)
                if full is not None:
                    m['at_z']=s['fc'].z[r.index_trial]
                    m['near']=abs(u['epoch']-r.t0)<=TOL
                    m['shot_sigma']=s['fc'].sd[r.index_trial]
                records.append(m)
        if i%10==0 or i+1==len(x):print('Comparisons',i+1,len(records),flush=True)
    f=pd.DataFrame(records)
    nul=f[f.kind==0].copy()
    ref=rules(nul)
    out=[]
    for k,h in f.groupby(['epic','kind'],sort=False):
        plus,=h[h.sign==1].to_dict('records');minus,=h[h.sign==-1].to_dict('records')
        for a,b in ((plus,minus),(minus,plus)):
            if a['status']=='ok':a.update(compare(a,b,ref[ref.epic!=a['epic']]))
            out.append(a)
    g=pd.DataFrame(out)
    emit(LEDGER/'all_scores.csv.gz',g)
    emit(LEDGER/'null_pairs.csv',ref)
    print('Reference',len(ref),'local pass',int(ref.passes.sum()),'paired max',ref.maximum.max(),flush=True)
    for sg in (1,-1):
        a=g[(g.kind==sg)&(g.sign==sg)]
        kick=(a.sign_pass==True)&(a.near==True)
        print('Recovery',sg,int(kick.sum()),len(a),'available at truth',a.at_truth.sum(),'scoreable',a.status.eq('ok').sum(),flush=True)


if __name__=='__main__':
    authorize(sys.argv[1])
    anchors()
    calibration()
