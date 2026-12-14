"""Separate quadrature tests of bound-secondary transits with substellar cutoff stress.

Use the original TRICERATOPS planet forward model, integration time, limb
table, eccentricity law and radius laws.  Draw transiting orientations by
conditioning on the proposal's geometric probability, then restore the
geometric factor in each weight.  Cross-check the vector forward model
against the original serial evaluation.  Expose the package's separate
angular definitions as a diagnostic.  This file does not change the
package or any direct FPP estimate.
"""
from epic211_marginals import setup_variant,ml,np,pd,logsumexp,OUT,TOP,Path,time,sys
from epic211_joint import M,MINQ,qpdf
from scipy.special import betaincinv
from scipy.stats import qmc
from scipy.integrate import trapezoid
from functools import lru_cache
import hashlib,json
DIR=OUT/'faint'
OBS=TOP/'k2/findings/secondary/211904757/reduction'
NAMES={'ultra':(.075,.1,20),'normal':(.1,M,80),'target':(M,M,1)}
FRAC=.67
def radii(x,m):
    # Warp one random coordinate to a mixture of the two radius priors.
    r=np.where(x<FRAC,ml.sample_rp(np.minimum(x/FRAC,.999999999),m,False),
               ml.sample_rp(np.maximum((x-FRAC)/(1.-FRAC),0.),m,True))
    z=2.5+3./6.*(1.-.5**6)+2./128.*np.sqrt(6.)*(np.sqrt(20.)-np.sqrt(6.))
    g=np.where(r<=3.,1.,np.where(r<6.,(3./r)**7,(1./128.)*np.sqrt(6./r)))/z
    f=1./19.5
    mix=FRAC*g+(1.-FRAC)*f
    return r,g/mix,f/mix
def preflight():
    s=np.linspace(.5,20.,200001)
    z=2.5+3./6.*(1.-.5**6)+2./128.*np.sqrt(6.)*(np.sqrt(20.)-np.sqrt(6.))
    d=np.where(s<=3.,1.,np.where(s<6.,(3./s)**7,(1./128.)*np.sqrt(6./s)))/z
    cum=np.r_[0.,np.cumsum((d[1:]+d[:-1])*.5*np.diff(s))]
    assert abs(cum[-1]-1.)<1.e-8
    p=(np.arange(10000)+.5)/10000.
    np.testing.assert_allclose(np.interp(p,cum,s),ml.sample_rp(p.copy(),np.full(len(p),.1),False),rtol=0.,atol=2.e-6)
    r,u,v=radii((np.arange(len(s))+.5)/len(s),np.full(len(s),.1))
    np.testing.assert_allclose([u.mean(),v.mean()],[1.,1.],rtol=0.,atol=1.e-5)
    np.testing.assert_allclose(trapezoid(qpdf(np.linspace(MINQ,1.,100001)),np.linspace(MINQ,1.,100001))/(1-MINQ),1.,rtol=0.,atol=2.e-5)
@lru_cache(None)
def star_table():return pd.read_csv(DIR/'stellar.csv')
def properties(m,key,law):
    n=len(m)
    if key=='target':
        return np.full(n,.34056),np.full(n,3500.),np.zeros(n)
    if law in ('native','native-physical'):
        assert key=='normal'
        r,t=ml.stellar_relations(m,np.full(n,.34056),np.full(n,3500.))
        f=ml.flux_relation(m)
        return r,t,f/(ml.flux_relation(np.array([M]))+f)
    lut=star_table()
    def at(x):return np.interp(m,lut.mass,lut[x])
    age='1'if law=='bh1'else '10'if law=='bh10'else '5'
    r,t=at('rad'+age),at('temperature'+age)
    color=at('dcolor')
    # Synthetic Kepler-minus-G only supported down to 0.1 solar masses.
    # Hold endpoint flat below there, and vary it explicitly.
    if law=='red':color=np.where(m<.1,.3,color)
    if law=='blue':color=np.zeros_like(m)
    dg=at(law if law in ('bh1','bh5','bh10')else 'mam')
    if law=='bright':dg=np.minimum(at('bh1'),.85*dg)
    if law=='faint':dg=np.maximum(at('bh10'),1.15*dg)
    if law=='large':r*=1.10
    if law=='small':r*=.90
    return r,t,1./(1.+10.**(.4*(dg+color)))
@lru_cache(None)
def limbs(teff,logg):
    d=ml.ldc_K
    a=d[(d.Teff==teff)&(d.logg==logg)&(d.Z==0.)]
    assert len(a)==1
    return a.a.item(),a.b.item()
def coefficients(m,r,t):
    z=np.clip(.5*np.rint(2.*np.log10(ml.G*m*ml.Msun/(r*ml.Rsun)**2)),3.5,5.)
    temp=np.clip(250.*np.rint(t/250.),3500.,10000.)
    a,b=np.zeros_like(z),np.zeros_like(z)
    for x in np.unique(temp):
        for y in np.unique(z[temp==x]):
            ok=(temp==x)&(z==y)
            a[ok],b[ok]=limbs(x,y)
    return a,b
def data(case):
    if case=='measured':
        z=OBS/'FCOR_cadences.csv'
        assert hashlib.sha256(z.read_bytes()).hexdigest()=='4fd067129a813e86af9efb060c31d21a00ec95fb0eb1798b7ad0d90c4f3eb41c'
        a=pd.read_csv(z)
        c=a[a.wing==0].copy().reset_index(drop=True)
        f=OBS/'FCOR_covariance.csv'
        assert hashlib.sha256(f.read_bytes()).hexdigest()=='ddebbce09bcd377410f8ad888c6e06c55efdf68a1f00e2531f251928f97be093'
        cov=pd.read_csv(f).pivot(index='cadence_i',columns='cadence_j',values='cov_ppm2')
        C=cov.loc[c.cadence,c.cadence].fillna(0.).to_numpy()
        # Whiten by right-multiplying row vectors by inverse L transpose.
        W=np.linalg.inv(np.linalg.cholesky(C)).T
        np.testing.assert_allclose(W.T@C@W,np.eye(len(c)),atol=1.e-9)
        return c.dt_d.to_numpy(),c.residual_ppm.to_numpy(),W,26.67152436,.02043359821692,dict(shape=c['shape'].to_numpy(),cycle=c.cycle.to_numpy(),cov=C)
    _,opts=setup_variant(case)
    return opts['time'],opts['flux_0'],opts['flux_err_0'],float(opts['P_orb']),float(opts['exptime']),None
def statistics(obs,y):
    times,f,s,p,ex,extra=obs
    if extra is None:
        chi=.5*np.sum(((f-y)/s)**2,axis=1)
        q={lab:-chi/u**2-.5*ml.ln2pi-np.log(s*u)for lab,u in [('base',1.),('mild',1.25),('noise',1.5),('double',2.)]}
    else:
        # Omit the data-only normalizations for likelihood ratios.
        dev=f-(y-1.)*1.e6
        z=dev@s
        chi=.5*np.sum(z*z,axis=1)
        q={'base':-chi,'mild':-chi/1.25**2,'noise':-chi/1.5**2,
           'bias':-.5*np.sum(((dev+44.*extra['shape'])@s)**2,axis=1)}
        for name,m in [('drop0',extra['cycle']!=0),('drop01',extra['cycle']>1),('drop38',extra['cycle']!=38)]:
            q[name]=-.5*np.sum(z[:,m]**2,axis=1)
        # Per-cadence independent t residuals are a deliberately heavy-tail test.
        for nu in (5,10):q['tail'+str(nu)]=-.5*(nu+1.)*np.sum(np.log1p(z*z/nu),axis=1)
    return q
def compute(obs,key,law,seed,exponent):
    lo,hi,bins=NAMES[key]
    ts,f,s,p,ex,info=obs
    u=qmc.Sobol(5,scramble=True,seed=seed).random_base2(exponent)
    n=len(u)
    m=lo+(hi-lo)*u[:,0]
    r,t,frac=properties(m,key,law)
    u1,u2=coefficients(m,r,t)
    rp,weight,flat=radii(u[:,1],m)
    e=betaincinv(.867,3.03,u[:,2]);w=360.*u[:,3]
    semiaxis=(ml.G*m*ml.Msun/(4.*np.pi**2)*(p*86400.)**2)**(1./3.)
    size=(rp*ml.Rearth+r*ml.Rsun)/semiaxis
    geom=size*(1.+e*np.sin(np.deg2rad(w)))/(1.-e**2)
    live=np.where((size<=1.-e)&(geom<=1.))[0]
    inc=np.rad2deg(np.arccos(np.minimum(u[:,4]*geom,1.)))
    # The original sends 90-argp to PyTransit but uses sin(argp) for the
    # geometric gate.  In the physical test use one definition for both.
    if law!='native':w=90.-w
    prior=qpdf(m/M)*(hi-lo)/(M-.10) if key!='target'else np.ones(n)
    norm=np.log(prior*geom/n)
    mass_bin=np.clip((bins*u[:,0]).astype(int),0,bins-1)
    arr={};err=0.;count=0
    for start in range(0,len(live),1024):
        j=live[start:start+1024]
        if len(j)==1:raise RuntimeError('single model batch')
        a=(rp[j],np.full(len(j),p),inc[j].copy(),semiaxis[j],r[j],u1[j],u2[j],e[j],w[j])
        y=ml.simulate_TP_transit_p(ts,*a,companion_fluxratio=frac[j],companion_is_host=key!='target',exptime=ex,nsamples=20)
        if start==0:
            for loc in range(0,min(96,len(j)),3):
                v=j[loc]
                z=ml.simulate_TP_transit(ts,rp[v],p,inc[v],semiaxis[v],r[v],u1[v],u2[v],e[v],w[v],
                        companion_fluxratio=frac[v],companion_is_host=key!='target',exptime=ex,nsamples=20)
                err=max(err,float(np.max(np.abs(y[loc]-z))))
                count+=1
            assert err<1.e-9,err
        if not np.isfinite(y).all():raise RuntimeError('non-finite model')
        for lab,v in statistics(obs,y).items():
            for family,alpha in [('radius',weight),('flat',flat)]:
                z=v+norm[j]+np.log(alpha[j])
                ik=family+'_'+lab
                if ik not in arr:arr[ik]=np.full((2,bins),-np.inf)
                for k in (1,2):np.logaddexp.at(arr[ik][k-1],mass_bin[j],k*z)
    return arr,dict(n=n,checked=count,max_difference=err,finite=len(live),seed=seed)
def run(case,key,law,exponent,count):
    obs=data(case);dest=DIR/f'evidence_{case}_{key}_{law}_{exponent}.npz'
    cache=Path('external_pixels/211904757/faint');cache.mkdir(exist_ok=True,parents=True)
    rows=[];values={};tick=time.time()
    for i in range(count):
        seed=3294400+i+100*list(NAMES).index(key)
        tmp=cache/(dest.stem+'_'+str(i)+'.npz')
        if not tmp.exists():
            arr,row=compute(obs,key,law,seed,exponent)
            np.savez_compressed(tmp,**arr,record=json.dumps(row))
        with np.load(tmp)as x:
            row=json.loads(x['record'].item())
            assert row['seed']==seed and row['n']==2**exponent
            rows.append(row)
            for label in x.files:
                if label!='record':values.setdefault(label,[]).append(x[label])
        val=values['radius_base'][-1]
        print(case,key,law,i,round(logsumexp(val[0]),4),round(np.exp(2*logsumexp(val[0])-logsumexp(val[1])),1),
              row['max_difference'],round(time.time()-tick,2),flush=True)
    np.savez_compressed(dest,**{k:np.stack(v)for k,v in values.items()},seed=[r['seed']for r in rows],N=2**exponent)
    pd.DataFrame(rows).to_csv(dest.with_suffix('.csv'),index=False)
if __name__=='__main__':
    preflight()
    for case in sys.argv[1].split(','):
        for key in sys.argv[2].split(','):
            for law in sys.argv[3].split(','):
                if key=='target' and law not in ('native','mam'):continue
                if key=='ultra' and law.startswith('native'):continue
                run(case,key,law,int(sys.argv[4]),int(sys.argv[5]))
