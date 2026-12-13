"""Competing planetary hosts for P40 without folding or fixing the noise.
Conditional relative evidences. No population interpretation, EB prior or use
of the candidate's measured velocity. Evaluate locally around the selected mode.
"""
from hip_visit_kernel import *
from hip_wide import stellar_grid,light
from scipy.special import ndtr,ndtri,betaincinv,logsumexp
from astropy.constants import R_earth,R_sun,GM_sun
import dynesty,json,sys,math
from scipy.interpolate import RegularGridInterpolator
PI=math.pi
RE=(R_earth/R_sun).value
AR=(GM_sun.value*(86400./(2.*PI))**2)**(1./3.)/R_sun.value
HOST=ALT/'runs';HOST.mkdir(exist_ok=True)
USE={'main':'hybrid_gp_high','orig':'primary_gp_high','qlp':'qlp_gp','fast':'fast_gp','sap':'hybrid_gp_sap'}
def setup():
    g=ALT/'grid.csv'
    if not g.exists():
        h,ref=stellar_grid()
        inputs=next(Path('.validation/lib').glob('python*/site-packages/triceratops/data/ldc_tess.csv'))
        table=pd.read_csv(inputs)
        table=table[(table.logg>=4.0)&(table.logg<=5.0)&(table.Z.isin([-.1,-.2]))&(table.Teff<=6250)]
        table=table.groupby(['logg','Teff']).mean().reset_index()
        m=np.linspace(.08,.838,1001);blend=np.clip((m/.838-.7)/.30,0.,1.)**2
        def field(key,target):
            raw=np.interp(m,h.m,h[key])
            return raw+(target-raw[-1])*blend
        rad=field('r',.958)
        teff=field('teff',5613.)
        lg=4.438+np.log10(m/rad**2)
        def coeff(kind,lim):
            tp=table.pivot(index='logg',columns='Teff',values=kind).sort_index().sort_index(axis=1)
            t=RegularGridInterpolator((tp.index,tp.columns),tp.to_numpy())(np.c_[np.clip(lg,4.,5.),np.clip(teff,3500.,6250.)])
            return t+(lim-t[-1])*blend
        dat=pd.DataFrame(dict(m=m,r=rad,teff=teff,logg=lg,u=coeff('aLSM',.319),v=coeff('bLSM',.265),
                              f=light(m)['T'],f_field=light(m,'field')['T']))
        assert np.isfinite(dat).all().all()
        assert abs(dat.f.iloc[-1]-.5)<1.e-12
        dat.to_csv(g,index=False)
    return pd.read_csv(g)
def norm(beta):
    c2=3.**(-beta)
    c3=c2*6.**(beta+.5)
    return (2.5+c2*(6.**(beta+1.)-3.**(beta+1.))/(beta+1.)+c3*(np.sqrt(20.)-np.sqrt(6.))*2.)
Z1=norm(-4.);Z2=norm(-7.)
def rp_density(r,m):
    y=-4. if m>.45 else -7.
    z=Z1 if m>.45 else Z2
    return (1. if r<3. else ((r/3.)**y if r<6. else 2.**y*(r/6.)**-.5))/z
def ident(x):return x
def trunc(u,mean,s,lo,hi):
    a=ndtr((lo-mean)/s);b=ndtr((hi-mean)/s)
    return mean+s*ndtri(a+(b-a)*u)
class Host:
    # single: planet on unblended star
    # primary: planet on brighter member with dilution
    # secondary: planet on fainter member, including near twins
    def __init__(self,model='single',sample='main',ns=3):
        assert model in ['single','primary','secondary']
        self.w=w=Visits(USE[sample],ns)
        self.model=model;self.sample=sample
        self.grid=setup()[['r','u','v','f','f_field']].to_numpy()
        self.single=model=='single'
        self.ns=ns;self.orig=sample=='orig'
        self.names=['epoch','P','Rp','fimpact','e','w','z1','z2','zM','zR','lnA','lnrho']+['lns'+str(k) for k in w.o.sec]
        if not self.single:self.names+=['m2']
        self.ndim=len(self.names)
        self.E=w.o.E0;self.P=w.o.P0
        self.offset={'main':-16315.,'orig':-12900.,'qlp':-16000.,'sap':-16000.,'fast':-16000.}.get(sample,0.)
        self.rho_min=math.log(.0125)
    def pt(self,u):
        # Scaled uniform coordinates. Two eccentricity parameters and orbital
        # radius are integrated within the same likelihood for each scenario.
        z=u.copy()
        z[0]=self.E+(u[0]-.5)*.1664
        z[1]=self.P+(u[1]-.5)*(.26*.88/53.)
        z[2]=.5+19.5*u[2]
        z[4]=betaincinv(.867,3.03,u[4]);z[5]=2.*PI*u[5]
        z[6:10]=ndtri(0.00000001+.99999998*u[6:10])
        z[10]=trunc(u[10],math.log(75.),1.35,-2.,8.)
        z[11]=(1.-u[11])*self.rho_min
        z[12:12+self.w.nw]=.15*ndtri(2.8665157188e-7+.99999942669686*u[12:12+self.w.nw])
        if not self.single:z[-1]=.08+(.838-.08)*u[-1]
        return z
    def decode(self,z):
        epoch,p,rp,ib,e,omega,z1,z2,zm,zr,la,lr=z[:12]
        s=self.model
        if not self.single:
            i=(z[-1]-.08)*(1000./.758)
            j=min(999,int(i));h=i-j
            row=(1.-h)*self.grid[j]+h*self.grid[j+1]
            frac=row[3] if s=='secondary' else 1.-row[3]
        else:frac=1.
        if s=='secondary':
            m=z[-1]
            # m2 directly represents the dynamical mass. zM is an auxiliary
            # stellar scale perturbation (5% independent of the light grid).
            m=m*math.exp(.05*zm)
            r=row[0]*math.exp(.06*zr)
            u=row[1]+.075*z1;v=row[2]+.075*z2
        else:
            m=.838+.042*zm;r=.958+.039*zr;u=.319+.075*z1;v=.265+.075*z2
        a=AR*(m*p*p)**(1./3.)/r;k=rp*RE/r;b=(1.+k)*ib
        prob=(1.+k)/a*(1.+e*math.sin(omega))/(1.-e*e)
        dens=19.5*rp_density(rp,m)
        return (m,r,u,v,k,b,a,prob,frac,dens)
    def loglike(self,z,diagnostic=False):
        epoch,p,rp,ib,e,om,_,_,_,_,la,lr=z[:12]
        m,r,u,v,k,b,a,pr,f,dens=self.decode(z)
        if (u<0. or u+2.*v<0. or u+v>=1. or a*(1.-e)<=(1.+k) or pr<=0.):return -1.e35
        vres=self.w.curve(epoch,p,k,b,a,e,om,u,v,f)
        ll=self.w.ll(vres,z[12:12+self.w.nw],math.exp(la),math.exp(lr))-self.offset
        # Mixture supports both a uniform radius and the broken power law.
        # Output separately reweighted estimates on the two normalized priors.
        y=ll+math.log(pr)+math.log(.6*dens+.4)
        if not math.isfinite(y):return -1.e35
        return y
def location(model,sample,seed,nlive):
    return HOST/f'{sample}_{model}_{seed}_{nlive}'
def record(s,f,model,seed,nlive,method,elapsed):
    b=s.results
    out=pd.DataFrame(b.samples,columns=model.names)
    d=pd.DataFrame([model.decode(x) for x in b.samples],columns='m R u v k b a pr f dens'.split())
    q=pd.concat([out,d],axis=1)
    q['logL']=b.logl;q['logwt']=b.logwt
    q['ncall']=b.ncall;q['logvol']=b.logvol
    info=dict(sample=model.sample,model=model.model,ns=model.ns,seed=seed,nlive=nlive,method=method,ndim=model.ndim,
              version=dynesty.__version__,n=len(out),ncall=int(b.ncall.sum()),eff=float(b.eff),elapsed=elapsed,
              offset=model.offset,logZ=b.logz[-1],err=b.logzerr[-1],info=b.information[-1])
    for name,fac in [('broken',q.dens),('flat',1.)]:
        info[name]=logsumexp(q.logwt+np.log(fac)-np.log(.6*q.dens+.4))
    tmp=f.with_suffix('.tmp')
    q.to_parquet(tmp,index=False);tmp.replace(f.with_suffix('.parquet'))
    f.with_suffix('.json').write_text(json.dumps(info,indent=2))
    print('done',json.dumps(info),flush=True)
def run(name,seed,nlive,dlogz=.1,sample='main',ns=3,method='rwalk',walks=32):
    f=location(name,sample,seed,nlive)
    if f.with_suffix('.json').is_file():return
    model=Host(name,sample,ns)
    print('Starting',name,sample,seed,nlive,dlogz,method,walks,flush=True)
    t=time.monotonic()
    s=dynesty.NestedSampler(model.loglike,model.pt,model.ndim,nlive=nlive,
            bound='multi',sample=method,bootstrap=0,walks=walks,rstate=np.random.default_rng(seed))
    def progress(res,it,call,*a,**kw):
        if it%max(100,nlive)==0:print('step',name,it,call,'t',round(time.monotonic()-t,2),'lnZ',round(res.logz,3),'dlnz',round(res.delta_logz,3),flush=True)
    s.run_nested(dlogz=dlogz,print_func=progress,print_progress=True)
    record(s,f,model,seed,nlive,method,time.monotonic()-t)
def checked():
    from scipy.integrate import quad
    for m in [.30,.75]:
        assert abs(quad(lambda x:rp_density(x,m),.5,20.,points=[3.,6.])[0]-1.)<1.e-9
    for scenario in ('single','primary','secondary'):
        h=Host(scenario)
        u=np.full(h.ndim,.5)
        u[2]=(2.8-.5)/19.5;u[3]=.25;u[5]=.25
        p=h.pt(u)
        z=h.loglike(p)
        print(scenario,h.ndim,z,h.decode(p))
        assert -1e5<z<100.
if __name__=='__main__':
    for s in sys.argv[1:]:
        if s=='check':checked();continue
        name,seed,nlive,dlogz,sample,*p=s.split(':')
        run(name,int(seed),int(nlive),float(dlogz),sample,int(p[0]) if p else 3,p[1] if len(p)>1 else 'rwalk',int(p[2]) if len(p)>2 else 32)
