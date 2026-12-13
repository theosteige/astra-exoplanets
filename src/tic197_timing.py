"""Test extra visit-to-visit timing scatter for the WT 813 signal.

A sensitivity model for ephemerides. A small set of transit times cannot
distinguish timing noise from other bodies or from photometric systematics.
Noncentered latent offsets. Retain the same selected-ephemeris box, stellar
priors, white-noise scales, correlated noise, and limb darkening as main-emp.
"""
from tic197_fit import *
from scipy.stats import norm
from scipy.special import softmax
from pathlib import Path
TO=OUT/'timing';TO.mkdir(exist_ok=True)
class Flexible(Estimator):
    def __init__(self,ap='main',family='log',ns=5):
        super().__init__(ap+'-emp',ns=ns)
        self.family=family
        self.extra=0 if family=='linear'else 1+len(self.members)
        self.nd=self.ndim+self.extra
        self.tm=self.w.t.copy()
        self.labels=self.names+(['sig_min']+[f'd{s}'for s in self.members] if self.extra else [])
        self.wh=np.repeat(np.arange(len(self.w.o.s)),np.diff(self.idx))
    def transform(self,u):
        x=super().pt(u[:self.ndim])
        if not self.extra:return x
        q=u[self.ndim:]
        sig=exp(log(90.)*q[0]) if self.family=='log' else 30.*ndtri(.5+.49865*q[0])
        return np.r_[x,sig,ndtri(q[1:]*.99999998+1.e-8)]
    def score(self,x):
        if self.extra:
            sig=x[self.ndim];shift=x[self.ndim+1:]
            self.w.t[:]=self.tm-shift[self.wh]*(sig/1440.)
        return self.like(x[:self.ndim])
def target(ap,fam,seed):
    return TO/f'{ap}_{fam}_{seed}'
def trial(ap,fam,seed,nlive=450):
    path=target(ap,fam,seed)
    if path.with_suffix('.json').exists():return
    h=Flexible(ap,fam)
    print('start',ap,fam,seed,nlive,h.nd,flush=True)
    sam=dynesty.NestedSampler(h.score,h.transform,h.nd,nlive=nlive,sample='rwalk',bound='multi',walks=44,bootstrap=0,rstate=np.random.default_rng(seed))
    t0=time.monotonic()
    def monitor(s,it,ncall,*args,**kw):
        if it%nlive==0:print('step',ap,fam,seed,it,ncall,round(time.monotonic()-t0,1),round(s.logz,3),round(s.delta_logz,3),flush=True)
    sam.run_nested(dlogz=.055,print_func=monitor)
    r=sam.results
    d=shape(pd.DataFrame(r.samples,columns=h.labels)).assign(logwt=r.logwt,loglike=r.logl)
    if h.extra:
        for s in h.members:
            d[f'oc{s}']=d[f'd{s}']*d.sig_min
            d[f'tc{s}']=d.epoch+d.period*ALL[s]+d[f'oc{s}']/1440.
    d.to_parquet(path.with_suffix('.parquet'),index=False,compression='zstd')
    j=dict(ap=ap,family=fam,seed=seed,nlive=nlive,ns=h.ns,logz=r.logz[-1],err=r.logzerr[-1],offset=h.off,ncall=int(r.ncall.sum()),elapsed=time.monotonic()-t0,version=dynesty.__version__)
    path.with_suffix('.json').write_text(json.dumps(j,indent=1))
    print('done',j,flush=True)
def read(ap='main',fam='log'):
    if fam=='linear':return readfit(ap+'-emp')
    d=[]
    for f in sorted(TO.glob(f'{ap}_{fam}_*.parquet')):
        q=pd.read_parquet(f);q.logwt-=logsumexp(q.logwt.values)
        d.append(q)
    return pd.concat(d,ignore_index=True)
def report():
    rows=[]
    for ap in ['main','opt','sum','rapid']:
        for fam in ['linear','log','half']:
            fs=files(ap+'-emp') if fam=='linear' else sorted(TO.glob(f'{ap}_{fam}_*.parquet'))
            if not fs:continue
            d=read(ap,fam)
            su=summary(d)
            su.to_csv(TO/f'{ap}_{fam}.csv',index=False)
            z=[json.loads(f.with_suffix('.json').read_text())for f in fs]
            vals=[r['logz'] for r in z]
            row=dict(ap=ap,family=fam,runs=len(z),offset=z[0]['offset'],logz=np.mean(vals),se=np.mean([r['err'] for r in z])/np.sqrt(len(vals)),sd=np.std(vals),low=min(vals),high=max(vals))
            for v in su.itertuples():
                if v.param in ['period','epoch','Rp','dur','sig_min','amp','rho','e','k','b']:
                    row.update({v.param:v.med,v.param+'_m':v.minus,v.param+'_p':v.plus})
            rows.append(row)
    r=pd.DataFrame(rows)
    r['dlogZ']=r.logz-r.ap.map(r[r.family=='linear'].set_index('ap').logz)
    r.to_csv(TO/'models.csv',index=False)
    print(r[[k for k in 'ap family runs logz se sd dlogZ sig_min sig_min_m sig_min_p period Rp dur'.split()if k in r]].round(5).to_string(index=False))
def check():
    h=Flexible();ref=Estimator('main-emp')
    u=np.full(h.nd,.53);x=h.transform(u)
    x[h.ndim+1:]=0.
    a=h.score(x);b=ref.like(x[:h.ndim]);assert abs(a-b)<1.e-5
    x[h.ndim+1:]=.5
    q=x[:h.ndim].copy();q[0]+=x[h.ndim]*.5/1440.
    a=h.score(x);b=ref.like(q);assert abs(a-b)<1.e-4
    print('uniform-offset test',a,b)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='report':report()
        elif arg=='check':check()
        else:
            ap,fam,seed,n=arg.split(':');trial(ap,fam,int(seed),int(n))

