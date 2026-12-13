"""Compare eclipse positions with brighter catalogued signals on the same star.

At each epoch, fit all overlapping templates in detector space, including
nuisance terms per pixel. Joint fits share only an origin on the sky, never
depth between different bodies. Six-minute data require complete, quality-zero
triples. Formal curvature errors are local, and shared systematics are possible.
"""
from multi_residual import *
from scipy.optimize import minimize
from scipy.stats import chi2
from pathlib import Path
import sys
OR=U/'origin';OR.mkdir(exist_ok=True)
@lru_cache(None)
def frame(t,s):
    m=cand(t)
    raw=data(t,s,'tp',True)
    if json.loads(ps.sub(t,s,'tp').with_suffix('.json').read_bytes())['stored']:
        r=ref(t,s,'tp')
    else:
        clean=raw.ok&(abs(delta(raw.t,m.period,m.epoch))>.90*m.days)&~block(t,raw.t,1.85)
        img=np.nanmedian(raw.f[clean].astype(float),axis=0)
        r=ps.fitref(t,s,'tp',img.reshape(raw.shape))
        r.empirical=(r.med-(r.model-r.star*r.f))/r.f
    ok=raw.ok&np.isfinite(raw.pos).all(axis=1)
    return raw,r,ok
def case(t):
    v=known(t)
    m=copy(cand(t));m.label='candidate'
    return v+[m]
def visit(t,s,k,cy,models,mode,trace=False,observed=None):
    raw,r,ok=frame(t,s) if observed is None else observed
    m=models[k]
    tc=m.epoch+cy*m.period;dt=raw.t-tc
    use=ok&(abs(dt)<min(.95,max(.29,3.*m.days)))
    others=[]
    for j,q in enumerate(models):
        if j==k:continue
        sh=delta(raw.t,q.period,q.epoch)
        if mode.endswith('cut'):use&=abs(sh)>.85*q.days
        elif sum(use&(abs(sh)<.5*q.days))>=2:others.append(template(q,sh,raw.dt))
    ii=np.flatnonzero(use)
    if len(ii)<25:return
    cut=np.flatnonzero(np.diff(raw.t[ii])>max(.16,m.days*.95))+1
    ii=min(np.split(ii,cut),key=lambda v:min(abs(dt[v])))
    x=dt[ii];g=template(m,x,raw.dt)
    if len(ii)<20 or (abs(x)>.75*m.days).sum()<9 or (g>.10).sum()<4 or np.sum(g)*raw.dt<.205*m.days:return
    X=basis(x,degree=2 if 'quad'in mode else 1)
    if 'plain'not in mode:X=np.c_[X,raw.pos[ii]-np.mean(raw.pos[ii],axis=0)]
    if 'sky'in mode:X=np.c_[X,raw.sky[ii]-np.mean(raw.sky[ii])]
    for v in others:
        if (v[ii]>.02).sum()>=2:X=np.c_[X,v[ii]]
    X=np.c_[X,-g]
    if np.linalg.matrix_rank(X)<X.shape[1]:return
    H=np.linalg.pinv(X,rcond=1.e-8)
    if np.linalg.norm(H[-1])>1.5:return
    mask=(np.hypot(r.x,r.y)<4.3)&r.good
    mask&=np.isfinite(raw.f[ii]+raw.e[ii]).all(0)&(np.min(raw.e[ii],axis=0)>0.)
    if mask.sum()<12:return
    f=raw.f[ii][:,mask].astype(float);e=raw.e[ii][:,mask].astype(float)
    res=f-X@(H@f)
    w=H[-1]*1.e6/r.f
    loss=w@f
    wres=res*(w/np.sqrt(np.maximum(.15,1.-(X*H.T).sum(1))))[:,None]
    bins=np.floor(x*1440/20.).astype(int)
    hit=np.zeros((bins.max()-bins.min()+1,mask.sum()))
    np.add.at(hit,bins-bins.min(),wres)
    W=np.diag(((e*w[:,None])**2).sum(0))
    C=wres.T@wres;L=hit.T@hit
    meta=dict(tic=t,s=s,k='tp',tc=tc,cy=cy,label=m.label,n=len(ii),nin=sum(g>.1),overlap=len(others),fraction=np.sum(g)*raw.dt/m.days)
    return SimpleNamespace(t=t,s=s,k='tp',tc=tc,r=r,C=C,W=W,L=L,f=loss,mask=mask,x=r.x[mask],y=r.y[mask],M=np.linalg.inv(r.T),
        emp=r.empirical[mask],lib=r.star[mask],meta=meta,trace=(raw.t[ii],wres,X,H,ii) if trace else None)
def create(t,mode,trace=False):
    d={};ms=case(t)
    for s in star(t).secs:
        x=frame(t,s)[0].t
        for j,m in enumerate(ms):
            a=int(np.ceil((np.nanmin(x)-m.epoch-.5*m.days)/m.period));b=int(np.floor((np.nanmax(x)-m.epoch+.5*m.days)/m.period))
            for cy in range(a,b+1):
                u=visit(t,s,j,cy,ms,mode,trace)
                if u is not None:d.setdefault(m.label,[]).append(u)
    return d
def common(groups,cal):
    def fit(x):
        return -sum(stat(u,*x,cal=cal)['ll'] for u in groups)
    z=minimize(fit,np.zeros(2),method='L-BFGS-B',bounds=[(-15,15)]*2,options={'ftol':1.e-11,'eps':1.e-4})
    c=z.x;E,N=np.eye(2)*.12
    H=np.array([[fit(c+x+y)-fit(c-x+y)-fit(c+x-y)+fit(c-x-y)for y in [E,N]]for x in [E,N]])/(4*.12**2)
    V=np.linalg.pinv(H)
    return dict(east=c[0],north=c[1],se=np.sqrt(abs(V[0,0])),sn=np.sqrt(abs(V[1,1])),en=V[0,1],sep=np.hypot(*c),
        peakll=-fit(c),ll=-fit([0.,0.]),gain=fit([0.,0.])-fit(c))
def run(t):
    records=[];allfits=[];tests=[]
    for mode in ['motion','motioncut','sky','quadsky','plain']:
        d=create(t,mode)
        for cov,cal in [('mix','emp'),('frame','emp'),('white','emp'),('mix','lib')]:
            base=dict(tic=t,mode=mode,cov=cov,cal=cal)
            for ky,v in d.items():
                for u in v:
                    prep(u,cov)
                    if cov=='mix'and cal=='emp':records.append(dict(mode=mode,**u.meta,**stat([u])))
            for use in ['all','same','clean']:
                if use!='all' and (mode!='motion' or cov!='mix' or cal!='emp'):continue
                sectors={u.s for u in d['candidate']}
                vs={k:[u for u in v if use=='all' or (u.s in sectors if use=='same' else u.meta['overlap']==0)]for k,v in d.items()}
                vs={k:v for k,v in vs.items() if len(v)}
                if 'candidate' not in vs or len(vs)<2:continue
                est={k:fitpos(v,cal)for k,v in vs.items()}
                for k,v in est.items():
                    allfits.append(dict(**base,use=use,name=k,n=len(vs[k]),**v))
                ctl=[v for k,v in vs.items() if k!='candidate']
                z=common(ctl,cal);a=common(ctl+[vs['candidate']],cal);b=est['candidate']
                for lab,val in [('known',z),('joint',a)]:
                    allfits.append(dict(**base,use=use,name=lab,n=sum(len(g)for g in ctl)+(len(vs['candidate'])if lab=='joint'else 0),**val))
                diff=max(0.,2.*(z['peakll']+b['ll']+b['gain']-a['peakll']))
                tests.append(dict(**base,use=use,de=b['east']-z['east'],dn=b['north']-z['north'],dchi=diff,p_approx=chi2.sf(diff,2),
                    x2_target=2.*b['gain'],x2_known=2.*z['gain'],x2_joint=2.*a['gain']))
    for name,l in [('centroids',allfits),('visits',records),('same',tests)]:
        pd.DataFrame(l).to_csv(OR/f'{t}_{name}.csv',index=False)
    print(t,pd.DataFrame(allfits).query('mode=="motion" and cov=="mix" and cal=="emp" and use=="all"')[['name','n','east','north','se','sn','sep','gain','z']].round(3).to_string(index=False),flush=True)
    print(pd.DataFrame(tests).query('cov=="mix" and cal=="emp"')[['mode','use','de','dn','dchi','p_approx']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for q in sys.argv[1:]:run(dict(J=J,B=B,A=A)[q])
