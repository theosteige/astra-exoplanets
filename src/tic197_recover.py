"""Full-frame holdout checks. No phase or depth fit in predictive tests.

The simple mask and discovery-only posterior were defined prior to looking
at the FFIs. Apertures and comparison statistics were explored subsequently.
No global false-alarm inference from controls sharing cadences, training
images, the fitted reference PRF or a post hoc choice of aperture.
"""
from tic197_aux import *
import tic197_predict as pre
from hip_auxlikelihood import basis,fixed
from copy import copy
from scipy.stats import scoreatpercentile
PRED=OUT/'predictions';PRED.mkdir(exist_ok=True)
SUPPORT=(28,95)
def calc(s,order,noise,n=1536):
    d=copy(s)
    if noise=='learn':
        d.s2=d.s2*max(.85,d.adj)**2
    if noise=='mad':
        d.s2=np.full(s.n,robust(np.diff(s.y[s.oot]))**2/2.)
    lam,M=pre.predict(d,degree=order,n=n)
    g=pre.trap(d);X=basis(d.t,order)
    h=fixed(d.t,d.y,X,d.s2**.5,g,ref=1422.)
    p=fixed(d.t,d.y,X,d.s2**.5,g,ref=960.)
    v=-M.mean(1)
    u=fixed(d.t,d.y,X,d.s2**.5,v/v.max(),ref=v.max())
    vals=logsumexp(lam,axis=1)-np.log(n)
    row=dict(sec=s.sec,ap=s.ap,order=order,noise=noise,n=s.n,dt=86400.*s.exptime,
        nobs=sum(g>0),white=h['white'],adj=s.adj,depth=h['depth'],dm=h['lo'],dp=h['hi'],
        d1422=h['delta'],d960=p['delta'],center=v.max(),physdepth=u['depth'],
        physdm=u['lo'],physdp=u['hi'],dMean=u['delta'],dTrain=vals[0],dTrain68=vals[1])
    return row,lam,v
def test(aps=('opt','sum','small','large','diff','pure','flat','edge','nullB')):
    rows=[];par=[]
    for ap in aps:
        for order,noise in [(1,'learn'),(2,'learn'),(1,'native'),(1,'mad')]:
            bank=0.;f=[]
            for sec in SUPPORT:
                s=seg(sec,ap)
                r,lam,v=calc(s,order,noise)
                bank=bank+lam
                rows.append(r);f.append(r)
                if noise=='learn'and order==1:
                    print(sec,ap,noise,order,*(round(r[k],2) for k in ['adj','d1422','d960','dMean','dTrain','dTrain68']),flush=True)
                    pd.DataFrame(dict(btjd=s.t,offset_day=s.x,y=s.y,e=s.s2**.5*max(s.adj,.85),simple=pre.trap(s),mean_loss=v)).to_csv(PRED/f'{ap}_{sec}.csv',index=False)
            vals=logsumexp(bank,axis=1)-log(bank.shape[1])
            par.append(dict(ap=ap,order=order,noise=noise,dTrain=vals[0],dTrain68=vals[1],**{k:sum(r[k] for r in f)for k in ['d1422','d960','dMean']}))
    pd.DataFrame(rows).to_csv(PRED/'by_sector.csv',index=False)
    h=pd.DataFrame(par);h.to_csv(PRED/'joint.csv',index=False)
    print(h[(h.noise=='learn')&(h.order==1)].round(3).to_string(index=False))
if __name__=='__main__' and 'test' in sys.argv:test()

@lru_cache(4)
def template_interp(sec,n=1536):
    # Evaluate discovery-only posterior mean at 30 s increments across visit.
    d=pd.read_parquet(OUT/'pdc_344003.parquet')
    g=np.random.default_rng(728145)
    ids=np.searchsorted(np.cumsum(softmax(d.logwt.to_numpy())),(np.arange(n)+g.random(n))/n)
    x=np.arange(-355,356)/2880.;cy=ALL[sec]
    t=T0+PR*cy+x
    s=SimpleNamespace(n=len(t),x=x,t=t,y=np.zeros(len(t)),s2=np.ones(len(t)),cy=cy,ap='tess',sec=sec,exptime=data(sec).exp)
    w=Visits('197',ns=9,record=SimpleNamespace(P0=PR,E0=T0,s=[s],x=x,cy=np.full(s.n,s.cy),s2=s.s2,y=s.y,X=basis(s.t)))
    loss=np.mean([w.curve(a.epoch,a.period,a.k,a.b,a.a,a.e,a.om,a.u,a.v) for a in d.iloc[ids].itertuples()],axis=0)
    assert max(loss[0],loss[-1])<2.
    return x,loss
@lru_cache(4)
def field(s,ap):
    a=data(s);r=ref0(s);w=optimal(s,ap)[-1]
    sel=np.flatnonzero((a.d['QUALITY']==0)&np.isfinite(a.t))
    f=a.d['FLUX'][sel].astype('d').reshape(len(sel),-1)
    sig=a.d['FLUX_ERR'][sel].astype('d').reshape(len(sel),-1)
    val=np.isfinite(f+sig).all(1)
    f=f[val];sig=sig[val];t=a.t[sel[val]]
    scale=w*(1.e6/r.fm[0])
    y=f@scale
    er=np.sqrt((sig**2)@(scale**2))
    return t,y,er,a.exp
def samplefield(s,ap,offset):
    t,y,e,exp=field(s,ap);tc=T0+PR*ALL[s]+offset
    i,j=np.searchsorted(t,[tc-.65,tc+.65])
    if j-i<20:return
    x=t[i:j]-tc;out=abs(x)>.108;inside=abs(x)<.068
    if sum(inside)<.136/exp*.63 or min(np.sum(x<-.10),np.sum(x>.1))<.08/exp:return
    flux=y[i:j]-np.median(y[i:j][out])
    er=e[i:j]
    adj=robust(np.diff(flux[out]))/np.sqrt(2.)/np.median(er[out])
    if not adj>0.:return
    er=er*max(.85,adj)
    u,v=template_interp(s);profile=np.interp(x,u,v,left=0.,right=0.)
    simple=1422.*pre.trap(SimpleNamespace(x=x,exptime=exp))
    obs=odds(x,flux,er,profile);invert=odds(x,flux,er,-profile)
    tpl=odds(x,flux,er,simple)
    inj=odds(x,flux-profile,er,profile)
    if offset==0.:
        a=seg(s,ap)
        assert np.max(abs(a.y-flux))<1.e-5 and np.max(abs(a.s2**.5*np.fmax(.85,a.adj)-er))<1.e-4
        ref=pd.read_csv(PRED/f'{ap}_{s}.csv')
        assert np.max(abs(ref.mean_loss-profile))<2.
    return dict(sec=s,ap=ap,offset=offset,btjd=tc,n=j-i,inside=inside.sum(),adj=adj,err=np.median(er),
        obs=obs,invert=invert,simple=tpl,inj=inj)
def controls(ap,step=.03125):
    tables={};rows=[]
    for s in SUPPORT:
        t=field(s,ap)[0];tc=T0+PR*ALL[s]
        offsets=np.arange(t[0]-tc,t[-1]-tc,step);offsets=np.r_[0.,offsets[abs(offsets)>.98]]
        q=[];t0=time.monotonic()
        for k,o in enumerate(offsets):
            r=samplefield(s,ap,o)
            if r is not None:q.append(r)
            if k%250==0:print(ap,s,k,len(offsets),round(time.monotonic()-t0,2),flush=True)
        df=pd.DataFrame(q);assert df.offset.iloc[0]==0.
        df.to_csv(PRED/f'controls_{ap}_{s}.csv',index=False)
        tables[s]=df
    for metric in ['obs','invert','simple','inj']:
        for scope in ['both',28,95]:
            use=SUPPORT if scope=='both'else [scope]
            crit='simple'if metric=='simple'else'obs'
            score=sum(tables[s].iloc[0][crit] for s in use)
            c=np.zeros(1)
            for s in use:c=np.add.outer(c,tables[s].iloc[1:][metric].values).ravel()
            rows.append(dict(ap=ap,scope=scope,metric=metric,observed=score,n=len(c),above=(c>=score).sum(),
                median=np.median(c),p95=np.quantile(c,.95),p999=np.quantile(c,.999),high=c.max(),positive=np.mean(c>0)))
    z=pd.DataFrame(rows)
    print(z.round(3).to_string(index=False),flush=True)
    z.to_csv(PRED/f'controls_{ap}_summary.csv',index=False)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg!='test':controls(arg)

