"""Explicit eclipsing stars in competition with WT813 transit interpretation.

Retain all finite integrations. Compare conditional orbital evidences at the
observed clock, including the geometric factor but leaving population odds,
stellar photometry, radial velocities and out-of-window events for later
diagnostics. Broad diluted blends use empirical MS grid. In 'directA' and
'directB' models the total flux of the pair must equal that of the resolved
star and the larger component's mass is drawn near the empirical estimate.
This grossly favors blends over a fit to star colors or spectra.
"""
from tic197_fit import *
from hip_binary_evidence import Pair,grid as dwarfgrid,lookup
from scipy.special import ndtri
import math
EB=OUT/'eclipses';EB.mkdir(exist_ok=True)
class Stellar(Pair):
    def __init__(self,branch,place='blend',ap='main',ns=5):
        self.branch=branch;self.sample=ap;self.ns=ns;self.place=place
        self.two=branch.startswith(('pair','flip'))
        self.rev=branch.startswith(('occult','flip'))
        self.circ=branch.endswith('circ')
        assert branch in ('primary','occult','pair','flip','paircirc','flipcirc','primarycirc','occultcirc')
        h=Estimator(ap+'-B' if place=='directB' else ap,ns)
        self.w=h.w
        self.parity=(np.rint(self.w.cy).astype(int)%2==1)
        self.g=dwarfgrid()
        self.names=['epoch','P','m1','m2','z1','z2','light','bi','e','w','zU','zV','zU2','zV2','lnA','lnrho']+['lns'+str(s.sec) for s in self.w.o.s]
        self.ndim=len(self.names)
        self.E=self.w.o.E0;self.P=self.w.o.P0
        self.offset=h.off
    def pt(self,u):
        x=super().pt(u)
        x[0]=self.E+(u[0]-.5)*.18
        x[1]=self.P+.18*(u[1]-u[0])/73.
        x[14]=trunc(u[14],log(360.),1.6,-2.,10.)
        # As in planet test. Field model leaves mass of the primary
        # log-uniform in .12 to 1.98 solar masses. Light is in units of
        # total A flux, regardless of location. Direct fixes dilution.
        if self.place in ['directA','directB']:
            m0=.58804 if self.place=='directA' else .48545
            x[2]=m0+.048*ndtri(1.e-7+(1.-2.e-7)*u[2])
            x[3]=.08+(x[2]-.08)*u[3]
            x[6]=1.
            # Importance transformation for grazing primary eclipses.
            # Uniform bi in the intended prior, Jacobian in loglike.
            if not self.rev:x[7]=1.-(1.-u[7])**3
        elif self.place=='bound':
            # Conditional unresolved pair at the primary distance. Set the
            # observed total T light by the reference empirical A calibration.
            # Reject pairs supplying >50% of A's measured flux, following the
            # blend experiment. At 0.08 solar masses the MS grid is approximate.
            x[2]=.082*math.exp(math.log(.465/.082)*u[2])
            x[3]=.08+(x[2]-.08)*u[3]
            r1,g1,_,_=lookup(self.g,x[2]);r2,g2,_,_=lookup(self.g,x[3])
            r0,g0,_,_=lookup(self.g,.588039)
            x[6]=(r1**2*math.exp(g1-g0+.12*x[4])+r2**2*math.exp(g2-g0+.12*x[5]))/r0**2
            x[6]*=math.exp(.23*ndtri(1.e-7+.9999998*u[6]))
        elif self.place=='blend':pass
        elif self.place=='faint':
            x[6]=.0005*math.exp(math.log(.06/.0005)*u[6])
        else:raise ValueError(self.place)
        return x
    def resid(self,x,par):
        y=super().resid(x,par)
        if self.place=='directB':
            y=self.w.o.y+(y-self.w.o.y)*self.w.o.ratio
        return y
    def loglike(self,x):
        if self.place=='bound' and x[6]>.5:return -1.e35
        l=super().loglike(x)
        if not self.rev and self.place.startswith('direct'):
            l+=math.log(3.)+2./3.*math.log(max(1.-x[7],1.e-100))
        return l
def run(branch,place,ap,seed,nlive,ns=5,walks=40,stop=.09):
    f=EB/f'{ap}_{place}_{branch}_{seed}_{nlive}'
    if f.with_suffix('.json').exists():return
    model=Stellar(branch,place,ap,ns=ns)
    print('start',branch,place,seed,nlive,model.ndim,flush=True)
    tic=time.monotonic()
    s=dynesty.NestedSampler(model.loglike,model.pt,model.ndim,nlive=nlive,
        bound='multi',sample='rwalk',bootstrap=0,walks=walks,rstate=np.random.default_rng(seed))
    def progress(z,i,n,*a,**kw):
        if i%nlive==0:print('step',branch,place,i,n,round(time.monotonic()-tic,1),round(z.logz,3),round(z.delta_logz,3),flush=True)
    s.run_nested(dlogz=stop,print_func=progress)
    b=s.results
    a=pd.DataFrame(b.samples,columns=model.names)
    pars=pd.DataFrame([model.params(x)for x in b.samples],columns='a k f b b2 pr u v u2 v2 dt'.split())
    tab=pd.concat([a,pars],axis=1).assign(logL=b.logl,logwt=b.logwt,ncall=b.ncall)
    if place.startswith('direct') and not model.rev:
        tab['logjac']=np.log(3.)+2./3.*np.log(np.clip(1.-tab.bi,1.e-100,None))
    else:tab['logjac']=0.
    tmp=f.with_suffix('.tmp')
    tab.to_parquet(tmp,index=False);tmp.replace(f.with_suffix('.parquet'))
    info=dict(sample=ap,place=place,branch=branch,seed=seed,nlive=nlive,ns=ns,walks=walks,offset=model.offset,logZ=b.logz[-1],err=b.logzerr[-1],
        version=dynesty.__version__,elapsed=time.monotonic()-tic,ncall=int(b.ncall.sum()))
    f.with_suffix('.json').write_text(json.dumps(info,indent=2))
    print('done',info,flush=True)
def summarize():
    rows=[]
    for path in sorted(EB.glob('*.json')):
        i=json.loads(path.read_text());p=pd.read_parquet(path.with_suffix('.parquet'))
        assert abs(logsumexp(p.logwt)-i['logZ'])<1.e-6
        runs=[json.loads(x.with_suffix('.json').read_text()) for x in files(i['sample'])]
        assert all(u['offset']==i['offset'] for u in runs)
        reference=logsumexp([u['logz']for u in runs])-np.log(len(runs))
        loglik=p.logL-np.log(p.pr)-p.logjac
        w=softmax(p.logwt.to_numpy())
        rows.append(dict(**i,delta=i['logZ']-reference,best=loglik.max(),neff=1./(w@w),light=w@p.light,m1=w@p.m1,m2=w@p.m2,
               high=w@(p.e>.5),ecc=w@p.e,cond=w@(p.b<(1.-p.k).abs())))
    if rows:
        d=pd.DataFrame(rows);d.to_csv(EB/'summary.csv',index=False)
        print(d[['place','branch','sample','seed','logZ','err','delta','best','neff','light','ecc','cond']].round(3).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='summary':continue
        branch,place,ap,seed,nlive=arg.split(':')
        run(branch,place,ap,int(seed),int(nlive))
    summarize()
