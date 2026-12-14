"""Activity covariance stress tests and broad alias likelihood scan for D only."""
from jx_diag import *
def matrix(a,C):
    X=solve_triangular(a.W,a.A,lower=True)
    W=solve_triangular(np.linalg.cholesky(C),np.eye(len(a.t)),lower=True)
    A=W@X;M=np.eye(len(a.t))-A@np.linalg.pinv(A)
    return SimpleNamespace(**dict(vars(a),A=A,M=M,W=W,P=M@W,r=M@W@a.y))
def rotating(x,pk):
    ans=[];a=make(x,'wapiti');dt=x.t[:,None]-x.t[None,:]
    for rot in (4.57,4.5975,4.602):
        for decay in (12.,45.,150.):
            for width in (.4,1.):
                for sigma in (2.5,5.):
                    C=np.diag(x.err*x.err+2.0**2)+sigma**2*np.exp(-.5*(dt/decay)**2-2.*(np.sin(np.pi*dt/rot)/width)**2)
                    m=matrix(a,C);q0=estimate(m,P);q1=estimate(m,1/(S-F));q2=estimate(m,MOON/2)
                    ans.append(dict(rot=rot,decay=decay,smooth=width,sigma=sigma,q_p=q0['Q'],q_sid=q1['Q'],q_lunar=q2['Q'],**transfer(m,pk)))
    return ans
def profile(x,old):
    raw=old['GJ4274'];u=SimpleNamespace(t=raw.t,y=raw.y,err=raw.err,berv=raw.act[:,0],water=raw.act[:,1])
    out=[]
    for a in [make(x,k)for k in ['plain','wapiti','magnetic']]+[make(u,'apero')]:
        f=np.linspace(1/365.,2.15,int(np.ceil(14*np.ptp(a.t)*(2.15-1/365.)))+1)
        v=np.hstack([power(a,paired_basis(a,1/g))for g in np.array_split(f,1+len(f)//1300)])
        mask=np.ones(len(f),bool)
        for rank in range(1,21):
            j=np.where(mask,v,-np.inf).argmax();mask&=abs(f-f[j])>.95/np.ptp(a.t)
            p=1/f[j];q=estimate(a,p)
            assert abs(v[j]-q['Q'])<1e-6
            out.append(dict(mode=a.mode,n=a.n,n_grid=len(f),rank=rank,p=p,q=v[j],amplitude=q['amp'],phase=q['phase'],to_14_T=abs(f[j]-F)*np.ptp(a.t),to_sid_T=abs(f[j]-(S-F))*np.ptp(a.t),to_sidp_T=abs(f[j]-(S+F))*np.ptp(a.t)))
    return out
def coherence(x,pk):
    # Free sine magnitudes in each of the three seasons with shared global known-planet and baseline.
    out=[]
    for k in ('plain','wapiti','magnetic'):
        a=make(x,k)
        for label,p in [('target',P),('sidereal',1/(S-F)),('synodic2',MOON/2)]:
            time=trig(a.t,p)
            shared=change(a,time)
            for geometry in ['three','two']:
                tags=x.season if geometry=='three'else(x.season==2).astype(int)
                terms=np.column_stack([time*(tags==s)[:,None]for s in np.unique(tags)])
                many=change(a,terms)
                gain=shared.r@shared.r-many.r@many.r
                freedom=shared.dof-many.dof;var=(many.r@many.r)/many.dof
                proj=a.P@terms;cov=np.linalg.inv(proj.T@proj)
                coef=cov@proj.T@a.r
                for m in np.unique(tags):
                    v=coef[2*m:2*m+2];d=v/max(np.linalg.norm(v),1e-8);sub=cov[2*m:2*m+2,2*m:2*m+2]
                    out.append(dict(mode=k,period=p,label=label,geometry=geometry,season=int(m),n=int(sum(tags==m)),amp=np.linalg.norm(v),err=np.sqrt(var*d@sub@d),phase=np.arctan2(v[1],v[0])/(2*np.pi)%1,free=freedom,cost=gain/var,p_het=fisher.sf(gain/var/freedom,freedom,many.dof)))
    return out
def run():
    x,pk,o,_,_=source()
    for name,w in [('gp',rotating(x,pk)),('broad',profile(x,o)),('coherence',coherence(x,pk))]:
        print(name,len(w));write_new(name,w)
if __name__=='__main__':run()
