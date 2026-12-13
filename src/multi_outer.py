"""Location diagnostics restricted to the pixels outside the SPOC aperture.

See reports/outer_pixels_plan.md. Conditional contrasts, not a new false
positive probability. No code or data in the vanilla validator is modified.
"""
from multi_project import *
from scipy.special import logsumexp
from scipy.stats import t as student
import sys
OX=U/'outer';OX.mkdir(exist_ok=True)
V=U/'validation'
def ingredients(u,cond=True):
    with np.load(CONTROL/f'{u.t}_{u.s}.npz') as f:mask=f['mask'].ravel()
    ap=(mask & 2)>0
    inside=ap[u.mask];out=~inside
    assert out.sum()>8 and inside.sum()>0 and sum(ap&~u.mask)<2
    z=u.control
    base=np.median(z,axis=0)
    noise=np.maximum(np.sqrt(np.diag(u.W)),1.4826*np.median(abs(z-base),axis=0))
    an=np.sqrt(np.mean(((z-base)/noise)**2,axis=1))
    wt=np.minimum(1.,2./an)**2
    mu=np.average(z,axis=0,weights=wt)
    zz=z-mu
    cov=(zz.T*wt)@zz/wt.sum()
    cov=.50*u.W+.50*cov
    slope=(cov[out][:,inside].sum(1)/cov[inside][:,inside].sum()) if cond else np.zeros(out.sum())
    H=np.eye(len(inside))[out]-slope[:,None]*inside[None,:]
    C=H@cov@H.T
    Q=cho_solve(cho_factor(C),np.eye(out.sum()))
    basis=H@np.c_[np.ones(len(u.x)),u.x,u.y]
    Q-=Q@basis@np.linalg.solve(basis.T@Q@basis,basis.T@Q)
    Q=H.T@Q@H
    if not cond:assert np.allclose(Q[:,inside],0.)
    return SimpleNamespace(inside=inside,out=out,mu=mu,z=zz,Q=Q,C=cov,slope=slope)
def project(u,h,r,j,c,cal):
    p0=at(u,0.,0.,cal)
    src=at(u,r['e'][j],r['n'][j],cal)
    # The prediction, in units of total target ppm, in the original aperture.
    loss=c.depth*p0[h.inside].sum()
    thru=src[h.inside].sum()
    if thru<=0.:return
    p1=src*loss/thru
    p0=p0*c.depth
    a=h.Q@(p0-p1)
    noise=h.z@a
    scale=max(np.std(noise,ddof=1),np.sqrt(a@h.C@a))
    if not scale>0:return
    a=a/scale;noise=noise/scale
    x=a@(u.f-h.mu);y0=a@p0;y1=a@p1
    assert y0>y1 and np.isclose(p0[h.inside].sum(),p1[h.inside].sum())
    return dict(s=u.s,cycle=u.meta['cycle'],T=r['T'],sep=np.hypot(r['e'][j],r['n'][j]),
        nap=h.inside.sum(),nout=h.out.sum(),nctl=len(noise),noise=noise,mu_z=a@h.mu,noise_sd=noise.std(),
        thru0=loss/c.depth,thru1=thru,obs=x,target=y0,other=y1,diff=y0-y1,aper=u.f[h.inside].sum(),
        ap_pred=loss,pred_loss=c.depth*10.**(.4*(r['T']-star(u.t).mag))*1.e-6*loss/(thru*c.depth))
def logratio(x,y0,y1,df=5.,scale=1.,frac=.2,eq=False):
    def ll(y):
        w=np.hypot(scale,frac*(np.maximum(abs(y0),abs(y1)) if eq else abs(y)))
        r=(x-y)/w
        return -.5*(df+1.)*np.log1p(r*r/df)-np.log(w) if df else -.5*r*r-np.log(w)
    return np.clip(ll(y0)-ll(y1),-np.log(1.e3),np.log(1.e3))
def summarize(z,rng,ntrial=16384):
    a=pd.DataFrame(z)
    nu=np.stack([rng.choice(y['noise'],size=ntrial)for y in z],axis=1)
    secs=a.s.to_numpy()
    x=a.obs.to_numpy();v=a.target.to_numpy();w=a.other.to_numpy()
    for label,options in [('base',{}),('normal',{'df':None}),('wide',{'scale':2.}),('uncertain',{'frac':.4}),('equal',{'eq':True})]:
        f=lambda x:logratio(x,v,w,**options).sum(axis=-1)
        score=logratio(x,v,w,**options)
        sectors=np.array([score[secs==s].sum()for s in np.unique(secs)])
        tt=f(v+nu);alt=f(w+nu)
        yield dict(label=label,n=len(a),sep=a.sep.median(),ll=score.sum(),ns=(sectors>0).sum(),nsec=len(sectors),
                   loo=score.sum()-sectors.max(),low=score.min(),high=score.max(),d=np.linalg.norm(v-w),
                   target_rms=np.sqrt(np.mean((x-v)**2)),alt_rms=np.sqrt(np.mean((x-w)**2)),
                   target_avg=tt.mean(),other_avg=alt.mean(),above_alt=(1+(alt>=score.sum()).sum())/(ntrial+1),
                   below_target=(1+(tt<=score.sum()).sum())/(ntrial+1),alt_prefers=np.mean(alt>0.),target_prefers=np.mean(tt<0.),
                   alt5=np.mean(alt>=5.),trials=ntrial)
def compute(t,mode='motion',ntrial=16384):
    ff=[u for u in prepall(t,mode,'mix') if u.k=='tp']
    visits=[];scores=[];c=cand(t)
    for cond in [True,False]:
        mats=[ingredients(u,cond) for u in ff]
        for cal in ['emp','lib']:
            rng=np.random.default_rng(125391)
            for r in targets(t,ff):
                z=[q for j,(u,h) in enumerate(zip(ff,mats)) if (q:=project(u,h,r,j,c,cal)) is not None]
                base=dict(tic=t,mode=mode,cal=cal,cond=cond,ID=r['ID'],sid=r['sid'])
                if not z:continue
                scores.extend(dict(**base,**q) for q in summarize(z,rng,ntrial))
                for v in z:
                    v.pop('noise')
                    visits.append(dict(**base,**v))
    visits=pd.DataFrame(visits);scores=pd.DataFrame(scores)
    visits.to_csv(OX/f'{t}_{mode}_visits.csv',index=False)
    scores.to_csv(OX/f'{t}_{mode}_scores.csv',index=False)
    return visits,scores
def scenarios(t,scores,mode='motion'):
    rows=[];details=[]
    groups=['cal','cond','label']
    for f in sorted((V/str(t)).glob('*.csv')):
        if not f.stem.rsplit('_',1)[-1].isdigit():continue
        tic,curve,mult,tag,star,scale,N,ns,seed=f.stem.split('_')
        z=pd.read_csv(f,dtype={'ID':str})
        base=dict(tic=t,mode=mode,curve=curve,mult=float(mult),tag=tag,stars=star,scale=float(scale),N=int(N),ns=int(ns),trial=int(seed))
        good=z.scenario.isin(['TP','DTP','PTP']) & z.ID.eq(str(t))
        near=~z.ID.eq(str(t));prior=z.prob.to_numpy()
        for pars,g in scores.groupby(groups):
            info=dict(**base,**dict(zip(groups,pars)))
            missing=set(z.ID[near])-set(g.ID)
            for name in ['ll','loo']:
                stat=z.ID.map(g.set_index('ID')[name]).fillna(0.).to_numpy()
                q=prior*np.exp(-stat);q=q/q.sum()
                rows.append(dict(**info,test=name,missing=' '.join(sorted(missing)),nfpp=prior[near].sum(),fpp=1.-prior[good].sum(),
                    outside_other=q[near].sum(),outside_false=1.-q[good].sum(),outside_eb=q[z.scenario.str.contains('EB')].sum()))
                if name=='ll' and pars==('emp',True,'base'):
                    k=z.assign(conditional=q).groupby('ID')[['prob','conditional']].sum().reset_index()
                    details.extend({**base,**r}for r in k.to_dict('records'))
    d=pd.DataFrame(rows)
    d.to_csv(OX/f'{t}_{mode}_diagnostic.csv',index=False)
    pd.DataFrame(details).to_csv(OX/f'{t}_{mode}_detail.csv',index=False)
    return d
if __name__=='__main__':
    for spec in sys.argv[1:]:
        token,mode=spec.split(':');t={'A':A,'B':B,'J':J}[token]
        v,s=compute(t,mode)
        print(t,len(s),s.query('label=="base" and cal=="emp" and cond').sort_values('ll')['ID sep ll loo d above_alt below_target'.split()].head(5).round(4).to_string(index=False),flush=True)
        d=scenarios(t,s,mode)
        assert d.missing.eq('').all(),set(d.missing)
        p=d.query('label=="base" and cal=="emp" and cond and test=="ll" and tag=="main"')
        print(p.groupby(['curve','mult','stars','N'])[['fpp','nfpp','outside_other','outside_false']].median().to_string(),flush=True)

