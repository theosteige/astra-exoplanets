"""Conditional four-event EPIC 211410771 timing model for the C16 forecast."""
from scipy.stats import qmc,truncnorm
from scipy.special import logsumexp,log_ndtr
from coherent771 import *
from joint import win,diagnostics

DISC=(0,1,31,32)
TEST_CYCLES=(27,28)
FIELDS=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
CUTS=[.025,.16,.50,.84,.975]
NPOST=2048
DRAWS=CASE/'draws.csv'


def fitwin(t,y,sig,tc,d,cycle,campaign,model,reset):
    if min(abs(t-tc),default=1.)>.060:return
    if np.count_nonzero(abs(t-tc)<.32)<12:return
    l=win(t,y,sig,tc,d,2 if model=='quadratic'else 1,3.65)
    if not l:return
    l.j=cycle;l.frac=cycle/32.;l.camp=campaign
    if model=='step':
        gaps=reset-tc
        for a in gaps[abs(gaps)<1.30*d]:
            b=(l.x>a).astype(float)
            v=l.K@b
            if b@v>1.e-11:l.K-=np.outer(v,v)/(b@v)
        l.ky=l.K@l.y
    return l


def discovery(label,model):
    e,p,d=clock()
    source='measurements'if label in ('FCOR','PDC','SFF')else 'sap_rows'
    ref=pd.read_csv(CASE/(source+'.csv'))
    base=pd.read_csv(CASE/'sap_noise.csv')
    out={}
    for c in (5,18):
        x=ref[ref.campaign==c]
        ok=x.keep&np.isfinite(x[label])
        if model=='buffer':ok&=x.reset_h>1.15*CAD*24.
        t=x.time.to_numpy()[ok]
        y=x[label].to_numpy()[ok]
        noise=float(base[(base.campaign==c)&(base.source==label)].white.iloc[0])
        reset=x.loc[(x.q&(32768|524288|1048576))!=0,'time'].to_numpy()
        for j in ((0,1)if c==5 else (31,32)):
            w=fitwin(t,y,noise,e+j*p,d,j,c,model,reset)
            if w:out[j]=w
    return out


def integral(prior,frames):
    e,p,d=clock()
    a,b,logd,g=prior.T
    width=d*np.exp(logd)
    den=np.full(len(a),1./1200.**2);num=np.zeros(len(a))
    for w in frames.values():
        centers=((1.-w.frac)*a+w.frac*b)*d
        h=shape(w.x[None,:]-centers[:,None],width[:,None],g[:,None])
        num-=h@w.ky
        den+=np.einsum('ij,ij->i',h,h@w.K)
    z=num/np.sqrt(den)
    logprob=.5*z*z+log_ndtr(z)-.5*np.log(den)+np.log(2./1200.)
    return np.column_stack([logprob,num/den,den**-.5])


def posterior(frames,nq):
    assert len(frames)>=3
    e,p,d=clock()
    initial=qmc.Sobol(d=4,scramble=True,seed=E).random_base2(nq)
    low=np.array([-.62,-.62,np.log(.56),.035]);high=np.array([.62,.62,np.log(1.68),.35])
    prior=low+(high-low)*initial
    q=np.vstack([integral(sub,frames)for sub in np.array_split(prior,2**(nq-11))])
    logp,mu,sigma=q.T
    weight=np.exp(logp-logsumexp(logp))
    ess=1./(weight@weight)
    rng=np.random.default_rng(E)
    samples=np.searchsorted(np.cumsum(weight),(np.arange(NPOST)+rng.random())/NPOST)
    a,b,logd,g=prior[samples].T
    dep=truncnorm.ppf(rng.random(NPOST),-mu[samples]/sigma[samples],np.inf,
                      loc=mu[samples],scale=sigma[samples])
    post=np.column_stack([e+a*d,p+(b-a)*d/32.,d*np.exp(logd),g,dep])
    assert np.isfinite(post).all()and (dep>0.).all()
    return post,ess


def read():
    q=pd.read_csv(DRAWS)
    assert list(q.columns)==FIELDS and len(q)==NPOST and np.isfinite(q.to_numpy()).all()
    assert q.period_d.between(35.20,35.23).all()and q.depth_ppm.gt(0.).all()
    return q.to_numpy()


def quantile(v):
    return dict(zip(('lo95','lo68','median','hi68','hi95'),np.quantile(v,CUTS)))


def schedule(x):
    r=[]
    for j in (*DISC,*TEST_CYCLES):
        mids=x[:,0]+j*x[:,1]
        c=16 if j in TEST_CYCLES else 5 if j<=1 else 18
        r.append(dict(cycle=j,campaign=c,**quantile(mids),sigma_min=1440.*np.std(mids)))
    return r


def absent(frames,post):
    # Integrated predictive ratios at fixed phase against no attenuation.
    # An unusable event has unit likelihood under either model.
    e,p,d,g,h=np.median(post,axis=0)
    rows=[];ell=np.zeros(len(post));rev=np.zeros(len(post))
    for j,w in frames.items():
        q=diagnostics(w,e,p,d,g)
        if q is None:continue
        dx=post[:,0]+post[:,1]*j-w.c
        v=shape(w.x[None,:]-dx[:,None],post[:,2,None],post[:,3,None])*post[:,4,None]
        info=np.maximum(0.,np.einsum('ij,ij->i',v,v@w.K))
        linear=-v@w.ky
        a=linear-.5*info
        b=-linear-.5*info
        expected=np.sqrt(info.mean())
        q['expected']=float(expected)
        q['ln_predictive']=float(logsumexp(a)-np.log(len(a)))
        q['ln_reverse']=float(logsumexp(b)-np.log(len(b)))
        q['usable']=bool(q['support']>=.40 and q['n']>=2 and expected>=1.35)
        if q['usable']:
            ell+=np.logaddexp(np.log(.1),np.log(.9)+a)
            rev+=np.logaddexp(np.log(.1),np.log(.9)+b)
        rows.append(q)
    return dict(events=rows,ln_dip=float(logsumexp(ell)-np.log(len(ell))),
                ln_rise=float(logsumexp(rev)-np.log(len(rev))))


def run():
    frames=discovery('FCOR','line')
    assert set(frames)==set(DISC)
    x,ess=posterior(frames,16)
    if ess<150:raise ValueError('Insufficient effective support')
    save('draws',pd.DataFrame(x,columns=FIELDS))
    x=read()
    save('forecast',schedule(x))
    estimates=[];sensitivity=[];events=[]
    for source in ('FCOR','SFF','PDC','spline','cubic','tight','wide'):
        for model in ('line','step','quadratic','buffer'):
            grid=discovery(source,model)
            key=dict(source=source,model=model,n=len(grid))
            record=absent(grid,x)
            for row in record.pop('events'):events.append(dict(source=source,model=model,**row))
            sensitivity.append(dict(**key,**record))
            if len(grid)<3 or (source!='FCOR'and model!='line'):continue
            y,eff=(x,ess)if source=='FCOR'and model=='line'else posterior(grid,13)
            for name,a in zip(FIELDS,y.T):
                estimates.append(dict(**key,parameter=name,ess=eff,**quantile(a)))
    save('parameters',estimates);save('scores',sensitivity);save('events',events)
    print(pd.DataFrame(estimates)[:5].round(6).to_string(index=False))
    print(pd.DataFrame(schedule(x)).tail(2).round(7).to_string(index=False))
    print(pd.DataFrame(sensitivity).query('model=="line"').round(3).to_string(index=False))


if __name__=='__main__':
    verify()
    run()
