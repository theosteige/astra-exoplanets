"""Exploratory same-night instrumental covariance checks on discovery dates only."""
from sp_controls import *
def aseries(rows,idx):
    ans={}
    for name in PLAN:
        s,_=series(rows,idx,name)
        if s is not None and len(s.t)>=20:ans[name]=s
    return ans
def shared(sources):
    # Work from residuals in m/s. Other targets have independent intercepts,
    # slopes, BERV, H2O and known catalogued clocks removed.
    fit={name:build(s)for name,s in sources.items()}
    residual={name:np.clip(a.L*a.r,-4.*a.L,4.*a.L)for name,a in fit.items()}
    variances={name:a.L**2 for name,a in fit.items()}
    nightly=defaultdict(list)
    for name,s in sources.items():
        for n,y,v in zip(s.night,residual[name],variances[name]):nightly[n].append((name,y,v))
    pairs=[];maps=[]
    for i,(name,s) in enumerate(sources.items()):
        for other,t in list(sources.items())[i+1:]:
            days,j,k=np.intersect1d(s.night,t.night,return_indices=True)
            if len(days)<5:continue
            a=residual[name][j];b=residual[other][k]
            d1=variances[name][j];d2=variances[other][k];w=1./(d1*d2);w/=w.sum()
            cv=np.sum(a*b*w);corr=np.corrcoef(a,b)[0,1]
            pairs.append(dict(name=name,other=other,n=len(days),rho=corr,cov_m2s2=cv,rms1=np.std(a),rms2=np.std(b),difference=np.std(a-b)))
        pred=[]
        for tau in [2.,4.,6.]:
            pred=[];nref=[]
            for n in s.night:
                # Mean of an unknown zero point given fixed variance tau^2
                # and velocities elsewhere on the same night. No target RV used.
                v=1./tau**2;y=0.;nr=0
                for label,u,e2 in nightly.get(n,[]):
                    if label==name:continue
                    w=1./max(4.,e2-tau**2);v+=w;y+=u*w;nr+=1
                pred.append(y/v);nref.append(nr)
            pred=np.asarray(pred);m=np.array(nref)>0
            obs=residual[name]
            if m.sum()<5:continue
            obj=SimpleNamespace(**vars(s));obj.y=s.y-pred
            a=build(obj)
            params=dict(star=name,rms=tau,n=len(s.t),nref=int(m.sum()),rho=np.corrcoef(pred[m],obs[m])[0,1],before=np.std(obs[m]),after=np.std((obs-pred)[m]),pred=np.std(pred[m]),jitter=a.jitter)
            if name in PLAN[:5]:
                p=gridperiods(s);q=grid(fit[name],p);j=q.gain.argmax()
                g=grid(a,p);top=g.gain.argmax();v=sign(a,p[j],q.phase[j])
                maps.append(dict(**params,model='discovery',P=p[j],conditional_Z=v['Z'],peak=p[top],fraction=g.fraction[top]))
            else:
                for planet in catalog(name):
                    ph=predictor(obj.t,planet);a=build(obj,skip=planet['pl_name']);_,_,z=signed(a,ph)
                    maps.append(dict(**params,model=planet['pl_name'],P=num(planet['pl_orbper']),conditional_Z=z,peak='',fraction=''))
    return pairs,maps
def run():
    rows,idx=load();sources=aseries(rows,idx);pairs,maps=shared(sources)
    write(SP/'paired.csv',pairs);write(SP/'common.csv',maps)
    print([(z['name'],z['other'],z['n'],round(z['rho'],3)) for z in pairs if z['n']>=10])
if __name__=='__main__':run()
