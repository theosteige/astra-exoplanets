"""Data behind the four-passage views. Only remove an affine baseline in each
window. Model the time covariance in fitting, retain it in the plotted flux.
All times in native BTJD (BJD_TDB - 2457000). Display offsets use posterior
median midpoints per epoch rather than independent time adjustments.
"""
from hip_chain import *
from scipy.linalg import cho_factor,cho_solve
FD=OUT/'figdata'
FD.mkdir(exist_ok=True)
FIG.mkdir(parents=True,exist_ok=True)
REF='hybrid_gp_high'
def model(x,r):
    return transit(np.asarray(x),r.p,r.k,r.impact,r.dur,r.u,r.v,n=7)
def binned(a,mins=24):
    q=a.copy()
    q['index']=np.floor(q.hours*60./mins+.5).astype(int)
    rows=[]
    for i,d in q.groupby('index'):
        if len(d)<1:continue
        w=1./d.sigma**2;wn=w/w.sum()
        rows.append(dict(index=i,hours=wn@d.hours,flux=wn@d.flux,sigma=1./np.sqrt(w.sum()),
                    model=wn@d.model,lo=d.hours.min(),hi=d.hours.max(),n=len(d),nsec=d.sec.nunique(),sector_ids=' '.join(map(str,sorted(d.sec.unique())))))
    return pd.DataFrame(rows)
def run():
    fit=Fit(REF)
    w=pd.read_csv(OUT/'followup'/f'windows_{REF}.csv').set_index('n')
    prm=pd.read_csv(DRAWS/(REF+'_params.csv')).set_index('par')['median']
    rng=np.random.default_rng(4371)
    sim=[]
    for p in sorted(DRAWS.glob(REF+'_rep*.parquet')):
        a=pd.read_parquet(p,columns='t0 p impact k u v dur depth_ppm'.split())
        sim.append(a.iloc[rng.choice(len(a),384,replace=False)])
    sim=pd.concat(sim,ignore_index=True)
    assert len(sim)==1536
    # Use an actual joint shape draw near the median transit depth and
    # duration. Marginal median parameters can yield a non-median depth.
    dist=((sim.depth_ppm-prm.depth_ppm)/4.)**2+((sim.dur-prm.dur)/.0015)**2+((sim.impact-prm.impact)/.2)**2
    dist+=((sim.u-prm.u)/.1)**2+((sim.v-prm.v)/.1)**2
    shape=sim.iloc[int(dist.argmin())]
    shape.to_csv(FD/'shape.csv')
    frames=[];stats=[];maps=[]
    x=np.linspace(-7.5,7.5,601)
    for s in fit.s:
        ref=w.loc[s.cycle]
        center=ref.mid_bjd-2457000.
        dt=s.t-center
        # Fixed median geometry. Nuisance baseline marginalized under the
        # same noise model, keeping flux residuals intact.
        h=model(dt,shape)
        sig=s.err*np.exp(prm[f'lnerr_{s.sec}'])
        gp=GaussianProcess(terms.Matern32Term(sigma=prm.amp,rho=prm.rho_h/24.))
        gp.compute(dt,diag=sig**2)
        M=s.X
        def coeff(A,y):
            Ai=gp.apply_inverse(A)
            cov=np.linalg.inv(A.T@Ai)
            return cov@(Ai.T@y),cov
        beta,cov=coeff(M,s.y-h)
        y=s.y-M@beta
        A=np.column_stack([M,h])
        co,cu=coeff(A,s.y)
        depth0=-model(np.array([0.]),shape)[0]
        dep=depth0*co[-1];de=depth0*np.sqrt(cu[-1,-1])
        # Additional diagnostic with no transit information in baseline.
        m=abs(dt)>.16
        gp_out=GaussianProcess(terms.Matern32Term(sigma=prm.amp,rho=prm.rho_h/24.))
        gp_out.compute(dt[m],diag=sig[m]**2)
        Ai=gp_out.apply_inverse(M[m])
        beta2=np.linalg.solve(M[m].T@Ai,Ai.T@s.y[m])
        y2=s.y-M@beta2
        frames.append(pd.DataFrame(dict(sec=s.sec,ncycle=s.cycle,btjd=s.t,hours=dt*24.,cad=s.cad,
            flux=y,sigma=sig,model=h,baseline=M@beta,raw_ppm=s.y,raw_flux=s.raw,alt_oot=y2,
            formal=s.err,quality=s.q,exp_s=20 if s.sec==97 else 120)))
        mm=abs(dt)<prm.dur/2
        stats.append(dict(sec=s.sec,ncycle=s.cycle,btjd=center,date=ref.mid_utc,n=len(s.t),in_event=mm.sum(),expected=prm.dur*720.,coverage=mm.sum()/(prm.dur*720.),
            first=dt.min()*24.,last=dt.max()*24.,depth=dep,e_depth=de,area=shape.k**2*1.e6*co[-1],e_area=shape.k**2*1.e6*np.sqrt(cu[-1,-1]),
            score=dep/de,ootmean=np.mean(y[m]),raw_mid=np.median(s.raw),slope=beta[1],intercept=beta[0]))
        a=np.stack([model(x/24.-(r.t0+s.cycle*r.p-center),r) for r in sim.itertuples()])
        q=np.quantile(a,[.16,.5,.84],axis=0)
        maps.append(pd.DataFrame(dict(sec=s.sec,hours=x,model=model(x/24.,shape),pred=q[1],lo=q[0],hi=q[2])))
    a=pd.concat(frames,ignore_index=True)
    assert (a.quality==0).all() and not a.btjd.duplicated().any()
    z=pd.DataFrame(stats)
    q=np.stack([model(x/24.,r) for r in sim.itertuples()])
    q=np.quantile(q,[.16,.5,.84],axis=0)
    maps.append(pd.DataFrame(dict(sec=0,hours=x,model=model(x/24.,shape),pred=q[1],lo=q[0],hi=q[2])))
    a.to_csv(FD/'lightcurve.csv',index=False,float_format='%.12g')
    z.to_csv(FD/'passages.csv',index=False,float_format='%.12g')
    pd.concat(maps,ignore_index=True).to_csv(FD/'models.csv',index=False,float_format='%.10g')
    for m in [10,16,20,24,30,40]:
        tabs=[]
        for k in z.sec.tolist()+[0]:
            b=binned(a if not k else a[a.sec==k],m);b['sec']=k
            tabs.append(b)
        pd.concat(tabs,ignore_index=True).to_csv(FD/f'binned_{m}.csv',index=False,float_format='%.10g')
    p=np.average(z.depth,weights=1/z.e_depth**2)
    chi=np.sum(((z.depth-p)/z.e_depth)**2)
    print(z.round(3).to_string(index=False))
    print('depth',depth0,'fit',p,'chi',chi)
if __name__=='__main__':run()
