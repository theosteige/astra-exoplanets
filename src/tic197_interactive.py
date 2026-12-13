"""Portable interactive profiles. Prediction view uses run 344003 only."""
from tic197_fit import *
from astropy.time import Time
FIG=Path('figures/wt813');FIG.mkdir(exist_ok=True,parents=True)
def make(raw,obs,seed):
    n=1024
    w=softmax(raw.logwt.to_numpy())
    ids=np.searchsorted(np.cumsum(w),(np.arange(n)+np.random.default_rng(seed).random(n))/n)
    d=raw.iloc[ids]
    h=np.linspace(-5.45,5.45,327)
    o=[];rows={}
    for s in obs.s:
        c=s.cy;mid=(d.epoch+c*d.period).median()
        T=h/24.+mid
        z=T-(T0+PR*c)
        q=SimpleNamespace(n=len(z),t=T,cy=c,x=z,sec=s.sec,ap='graph',exptime=s.exptime,y=z*0,s2=np.ones(len(z)))
        a=SimpleNamespace(P0=PR,E0=T0,s=[q],y=q.y,s2=q.s2,cy=np.full(len(z),c),x=z,X=basis(T))
        t=Visits('graph',ns=7,record=a)
        samples=np.stack([-t.curve(r.epoch,r.period,r.k,r.b,r.a,r.e,r.om,r.u,r.v)for r in d.itertuples()])
        # use only data at >.096 days from the corresponding center for
        # the affine baseline. No fit to in-transit points in either view.
        dt=s.t-mid;idx=(abs(dt)<.36);oot=idx&(abs(dt)>.096)
        wt=np.sqrt(s.s2)*s.adj
        X=basis(s.t)
        co=np.linalg.lstsq(X[oot]/wt[oot,None],s.y[oot]/wt[oot],rcond=None)[0]
        y=s.y-X@co
        x=np.column_stack([np.round(dt*24.,6),np.round(y,1),np.round(wt,2),np.full(len(y),s.sec)])[idx]
        q16,med,q84=np.quantile(samples,[.16,.5,.84],axis=0)
        W=np.sum(1./wt[idx]**2)
        o.append((s.sec,W,samples))
        rows[s.sec]=dict(date=Time(mid+2457000.,format='jd',scale='tdb').strftime('%d %b %Y').lstrip('0'),cycle=c,
           dur=round(d.dur.median(),2),period=round(d.period.median(),6),exp=int(round(s.exptime*86400.)),
           obs=x.tolist(),model=np.round(np.c_[h,med,q16,q84],3).tolist(),btjd=round(mid,6))
    for key,sectors in [(0,SECS),(-1,[1,105,106]),(-2,[28,95])]:
        use=[(W,X)for s,W,X in o if s in sectors]
        vals=sum(W*X for W,X in use)/sum(W for W,X in use)
        q16,med,q84=np.quantile(vals,[.16,.5,.84],axis=0)
        rows[key]=dict(dur=round(d.dur.median(),2),period=round(d.period.median(),6),model=np.round(np.c_[h,med,q16,q84],3).tolist())
    return rows
def run():
    o=record('main')
    dobj=[make(pd.read_parquet(OUT/'pdc_344003.parquet'),o,16507),make(readfit('main'),o,76431)]
    src=Path('src/tic197_interactive.html').read_text()
    doc=src.replace('/*DATA*/null',json.dumps(dobj,separators=(',',':'),allow_nan=False))
    assert '/*DATA*/' not in doc
    (FIG/'transits.html').write_text(doc)
    print('bytes',len(doc),'pre',dobj[0][0]['period'],'joint',dobj[1][0]['period'])
if __name__=='__main__':run()
