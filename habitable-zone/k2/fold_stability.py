"""Adversarial C5+C18 rotation and alias checks. No new trial allocation."""
from fold_aperture import *
from fold_rotation import remove
from joint import win,shape
from scipy.stats import qmc,truncnorm
from scipy.special import logsumexp,log_ndtr
from scipy.linalg import lstsq


def phase_twin(t,y,train,p):
    # Test whether profiles recur at the short photometric period. Estimate
    # repeatable residual structure from other rotations, excluding the
    # current rotation and every search window. No timing optimization.
    circ=np.column_stack((np.cos(t*2*np.pi/p),np.sin(t*2*np.pi/p)))
    refs=np.flatnonzero(train)
    n=min(180,len(refs))
    dist,idx=cKDTree(circ[refs]).query(circ,k=n)
    output=np.zeros(len(t));effective=np.zeros(len(t))
    for j,(s,js) in enumerate(zip(dist,idx)):
        k=refs[js]
        elapsed=(t[k]-t[j])/p
        ok=(abs(elapsed)>.50)&(abs(elapsed)<12.)&(s<.45)
        if sum(ok)<8:continue
        k=k[ok];a=elapsed[ok];delta=a-np.rint(a)
        w=np.exp(-.5*((delta/.029)**2+(a/5.)**2))
        # A weighted median avoids training on a single flare or outlier.
        eff=w.sum()**2/(w@w)
        if eff<5.:continue
        order=np.argsort(y[k])
        ind=np.searchsorted(w[order].cumsum(),.5*w.sum())
        output[j]=y[k[order[ind]]];effective[j]=eff
    return y-output,effective


def sources(v,all_trials,receipts,known):
    e=v['epic']
    for c in (5,18):
        t,f,p,k,_=read(e,c,receipts[e,c],known)
        protect=protected(t,all_trials)
        for label in ('FCOR','SFF','PDC'):
            valid=k&np.isfinite(f[label])
            u=t[valid];y=f[label][valid]*v['sign']
            if len(u)<300:continue
            sigma=scale(u,y)
            yield c,label,u,y,sigma,None
            if label!='FCOR':continue
            _,drift,meta=remove(u,y,protect[valid])
            yield c,'detrended',u,drift,sigma,None
            twin,neff=phase_twin(u,drift,protect[valid],meta['short_period'])
            yield c,'rotation_control',u,twin,sigma,neff


def contexts(v,specs,inv,known):
    source={};log=[]
    for c,label,u,y,w,neff in sources(v,specs,inv,known):
        frames=source.setdefault(label,[])
        z,p,d=v['first'],v['p'],v['d']
        for shift in (0.,.5):
            for j in epochs(u,z+p*shift,p):
                a=j+shift
                tc=z+a*p
                if sum(abs(u-tc)<max(.18,d*3))<13:continue
                if sum(abs(u-tc)<.75*d)<2:continue
                l=win(u,y,w,tc,d,1,3.65)
                if not l:continue
                l.j=a;l.c=c;l.tc=tc
                l.rot_eff=float(np.median(neff[abs(u-tc)<.7*d])) if neff is not None else np.nan
                frames.append(l)
    return source


def angles(v,windows,n=14,count=768):
    z,p,d=v['first'],v['p'],v['d']
    items=[l for l in windows if l.j%1==0]
    j0=min(l.j for l in items);j1=max(l.j for l in items)
    assert len(items)>=3 and j1>j0
    low=np.array([-.62,-.62,np.log(.56),.035]);high=np.array([.62,.62,np.log(1.68),.35])
    grid=qmc.Sobol(4,seed=int(v['epic']),scramble=True).random_base2(n)
    a,b,h,g=(low+(high-low)*grid).T
    width=d*np.exp(h)
    den=np.full(len(a),1./5000.**2);num=np.zeros(len(a))
    for w in items:
        j=(w.j-j0)/(j1-j0)
        dt=((1-j)*a+j*b)*d
        profile=shape(w.x[None,:]-dt[:,None],width[:,None],g[:,None])
        den+=np.einsum('ij,ij->i',profile,profile@w.K)
        num-=profile@w.ky
    signal=num/np.sqrt(den)
    logprob=.5*signal**2+log_ndtr(signal)-.5*np.log(den)
    weight=np.exp(logprob-logsumexp(logprob));ess=1./(weight@weight)
    rng=np.random.default_rng(int(v['epic']))
    ix=np.searchsorted(np.cumsum(weight),(np.arange(count)+rng.random())/count)
    depth=truncnorm.ppf(rng.random(count),-signal[ix],np.inf,loc=num[ix]/den[ix],scale=den[ix]**-.5)
    dp=d*(b[ix]-a[ix])/(j1-j0)
    return np.column_stack((z+d*a[ix]-j0*dp,p+dp,width[ix],g[ix],depth)),ess


def event(w,draws):
    t0,p,d,g,h=draws.T
    dt=t0+p*w.j-w.tc
    template=shape(w.x[None,:]-dt[:,None],d[:,None],g[:,None])
    mean=template.mean(0)
    info=mean@w.K@mean
    if info<=1.e-16:return
    err=info**-.5;dep=-mean@w.ky/info
    signal=h[:,None]*template
    aa=np.einsum('ij,ij->i',signal,signal@w.K)
    bb=-signal@w.ky
    ell=bb-.5*aa
    robust=np.logaddexp(np.log(.1),np.log(.9)+ell)
    support=mean.sum()*CAD/np.median(d)
    expected=np.sqrt(aa.mean())
    row=dict(campaign=w.c,cycle=w.j,extra=w.j%1!=0,support=support,depth=dep,err=err,z=dep/err,
             expected=expected,ln_raw=logsumexp(ell)-np.log(len(ell)),
             ln_ratio=logsumexp(robust)-np.log(len(ell)),rot_eff=w.rot_eff,
             usable=(support>=.35 and expected>=1.1 and sum(mean>.1)>=2))
    return row,robust


def assess(frames,draws):
    rows=[];joint=np.zeros((2,len(draws)))
    for w in frames:
        result=event(w,draws)
        if not result:continue
        r,ell=result;rows.append(r)
        if r['usable']:joint[int(r['extra'])]+=ell
    out={}
    for i,label in enumerate(('main','half')):
        q=[r for r in rows if r['usable']and r['extra']==bool(i)]
        out[label+'_n']=len(q)
        out[label+'_ln']=logsumexp(joint[i])-np.log(len(draws))
        if not q:continue
        d=np.array([r['depth']for r in q])
        w=np.array([r['err']**-2 for r in q])
        z=d*np.sqrt(w);avg=np.average(d,weights=w)
        out[label+'_z']=avg*np.sqrt(w.sum())
        out[label+'_min']=z.min()
        out[label+'_depth']=avg
        out[label+'_chi']=np.sum(w*(d-avg)**2)/max(1,len(w)-1)
        out[label+'_positive']=sum(z>0)
        select=np.arange(len(d))!=np.argmax(z)
        if sum(select):out[label+'_drop']=np.dot(d[select],w[select])/np.sqrt(w[select].sum())
    return out,rows


def run():
    specs,inv=verify()
    groups=specs.reset_index()
    reference=pd.read_csv(OUT/'screen.csv')
    trials=groups[groups['index'].isin(reference.loc[reference.priority,'index'])]
    assert len(trials)==18 and not set(trials.epic)&set(EXISTING)
    known=pd.read_csv(ROOT/'known_models.csv')
    rows=[];statistics=[];events=[]
    for v in trials.to_dict('records'):
        host=int(v['epic']);base=dict(epic=host,index=int(v['index']),sign=int(v['sign']))
        same=groups[groups.epic==host].to_dict('records')
        frames=contexts(v,same,inv,known)
        draws,ess=angles(v,frames['FCOR'])
        star=roster()[host]
        radius=star.r*109.076*np.sqrt(draws[:,4]*1.e-6)
        rows.append(dict(**base,ess=ess,epoch=np.median(draws[:,0]),period=np.median(draws[:,1]),
                         duration=np.median(draws[:,2]),depth=np.median(draws[:,4]),rp=np.median(radius),
                         rp16=np.quantile(radius,.16),rp84=np.quantile(radius,.84),prv=star.prv,pem=star.pem))
        for src,fr in frames.items():
            scores,result=assess(fr,draws)
            statistics.append(dict(**base,source=src,**scores))
            events.extend(dict(**base,source=src,**r)for r in result)
    emit('conditional',rows);emit('conditional_scores',statistics);emit('conditional_events',events,True)
    a=pd.DataFrame(rows);s=pd.DataFrame(statistics)
    print(a[a.sign==1][['epic','ess','period','depth','rp16','rp','rp84','prv']].round(3).to_string(index=False))
    print(s[(s.sign==1)&(s.source.isin(['FCOR','rotation_control']))][['epic','source','main_n','main_z','main_drop','main_min','half_z','half_ln']].round(2).to_string(index=False))


if __name__=='__main__':run()
