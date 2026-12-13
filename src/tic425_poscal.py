"""Empirical scatter of spatial offsets in joint sky coordinates.

For each transit isolate the difference image and derivative with respect
to sky displacements. Use per-pixel variances without fitting a covariance
to the same residuals. Compare per-signal positions AFTER freeing the depth.
Bootstrap the pixel residuals in common absolute time blocks, so correlations
among pixels and overlapping events propagate. This is a local check, not
an independent detection nor an absolute PRF calibration.
"""
from tic425_pixels import *
def create(t,mode,trace):
    d=make(mode,coarse)
    return dict(candidate=d[0],catalog=d[1],inner=d[2])
OR=HOME
import numpy as np
from scipy.stats import chi2
from scipy.linalg import block_diag
def design(d,cal='emp',cov='white',base=(0.,0.)):
    e,n=base
    labels=list(d)
    jac=[];visits=[]
    for j,k in enumerate(labels):
        for u in d[k]:
            prep(u,cov)
            a,b=np.eye(2)*.14
            p=lambda c=0.:at(u,*(np.array([e,n])+c),cal=cal)
            X=np.stack([p(),(p(a)-p(-a))/.28,(p(b)-p(-b))/.28],1)
            K=u.Q@X
            V=X.T@K
            t,res,_,_,_=u.trace
            Z=res@K
            visits.append(SimpleNamespace(j=j,s=u.s,n=len(t),t=t,G=V,f=u.f@K,contrib=Z))
    return visits
def fit(v,labels,cent=(0.,0.)):
    n=len(labels)
    G=np.zeros((n,3,3));y=np.zeros((n,3));counts=np.zeros(n,int)
    for u in v:
        G[u.j]+=u.G;y[u.j]+=u.f;counts[u.j]+=1
    C=np.linalg.inv(G)
    b=(C@y[...,None]).squeeze(-1)
    a=b[:,0]
    dp=b[:,1:]/a[:,None]
    # Delta method with observed depth at zero displacement.
    inv=np.zeros((n,2,3));inv[:,:,0]=-dp;inv[:,0,1]=inv[:,1,2]=1.
    inv/=a[:,None,None]
    M=inv@C
    P=block_diag(*[I@c@I.T for I,c in zip(inv,C)])
    pos=dp+np.array(cent)
    scores=np.concatenate([u.contrib@M[u.j].T for u in v])
    row=np.concatenate([np.full(u.n,u.j,int) for u in v])
    t=np.concatenate([u.t for u in v])
    s=np.concatenate([np.full(u.n,u.s,int) for u in v])
    return SimpleNamespace(t=t,s=s,row=row,labels=labels,P=P,n=n,score=scores,pos=pos,amp=a,counts=counts)
def cov_choice(fit,L,seed=172842,steps=12):
    # Cluster sandwich averaged across origins of uniform block grid.
    # Each sign draw would be applied to the entire block incl overlapping visits.
    m=fit
    if L==0:return m.P.copy()
    V=np.zeros_like(m.P)
    for j in range(steps if L<1.e5 else 1):
        b=np.floor(m.t*(1440./L)+(j+.5)/steps) if L<1.e5 else m.s
        _,ix=np.unique(b,return_inverse=True)
        f=np.zeros((np.max(ix)+1,m.n,2))
        np.add.at(f,(ix,m.row),m.score)
        f=f.reshape(len(f),-1)
        V+=f.T@f
    return V/(steps if L<1.e5 else 1)
def test(m,V,target):
    v=np.array([k!='candidate' if target=='known'else k==target for k in m.labels],bool)
    idx=np.flatnonzero(np.repeat(v,2))
    jc=m.labels.index('candidate')
    F=np.tile(np.eye(2),(sum(v),1))
    # Fix the weight independently of deviations between the controls.
    D=np.linalg.inv(m.P[np.ix_(idx,idx)])
    A=np.zeros((2,2*m.n));A[:,idx]=np.linalg.solve(F.T@D@F,F.T@D)
    T=np.zeros_like(A);T[:,jc*2:jc*2+2]=np.eye(2)
    z={}
    for name,K in [('target',T),('reference',A),('offset',T-A)]:
        W=K@V@K.T
        p=K@m.pos.ravel()
        stat=p@np.linalg.pinv(W)@p
        z.update({name+'_'+k:v for k,v in dict(e=p[0],n=p[1],se=W[0,0]**.5,sn=W[1,1]**.5,
                 corr=W[0,1]/(W[0,0]*W[1,1])**.5,dchi2=stat,p_chi2=chi2.sf(stat,2)).items()})
    return z
def run(t):
    store=[];loc=[]
    for mode in ('motion','motioncut','quadsky','sky','plain'):
        d=create(t,mode,True);labels=list(d)
        core={u.s for u in d['candidate']}
        for cal,cov in [('emp','white'),('emp','mix'),('lib','white')]:
            v=design(d,cal,cov)
            for used in ['all','same','tpf','cleanTP','omitEdge']+['drop'+str(j)for j in sorted(core)]:
                if used.startswith('drop') and (mode!='motion' or cal!='emp' or cov!='white'):continue
                vs=[w for w in v if (used=='all' or (used=='same' and w.s in core) or
                    (used=='tpf' and w.s!=13) or (used=='cleanTP' and w.s not in (13,94)) or
                    (used=='omitEdge' and not (w.j==0 and (w.s==94 or (w.s==67 and np.mean(w.t)<3131.)))) or
                    (used.startswith('drop') and w.s!=int(used[4:])))]
                if len({u.j for u in vs})<len(labels):continue
                m=fit(vs,labels)
                for length in [0.,6.,24.,48.,96.,180.,360.,1440.,1.e6]:
                    c=cov_choice(m,length,steps=5)
                    meta=dict(tic=t,mode=mode,use=used,cov=cov,cal=cal,minutes=length)
                    for i,name in enumerate(labels):
                        loc.append(dict(**meta,name=name,amp=m.amp[i],n=m.counts[i],e=m.pos[i,0],north=m.pos[i,1],se=c[2*i,2*i]**.5,sn=c[2*i+1,2*i+1]**.5))
                    for target in ['known']+([k for k in labels if k!='candidate']if len(labels)>2 else []):
                        store.append(dict(**meta,test=target,**test(m,c,target)))
    df=pd.DataFrame(store);df.to_csv(OR/f'location_{int(coarse)}_cal.csv',index=False)
    pd.DataFrame(loc).to_csv(OR/f'location_{int(coarse)}_err.csv',index=False)
    a=df[(df.test=='known')&(df.use=='all')&(df.cal=='emp')&(df['mode']=='motion')&(df.minutes.isin([0.,48.,180.]))]
    print(t,a['cov minutes target_e target_n target_se target_sn reference_e reference_n offset_se offset_sn offset_p_chi2'.split()].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    for coarse in (True,False):run(T)
