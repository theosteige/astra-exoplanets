"""Quasi-periodic noise stress tests and sampling aliases for the two activity-period peaks."""
from nv_scan import *
from scipy.optimize import minimize
def qp(a,prot,nrot,gamma,kind='main'):
    t=a.t-a.t0;dt=t[:,None]-t
    X,names=nuisance(a,kind)
    E=np.diag(a.err*a.err+.15**2);G=(a.n[:,None]==a.n).astype(float)
    A=np.exp(-.5*(dt/(nrot*prot))**2-gamma*np.sin(np.pi*dt/prot)**2)
    def fit(q,full=False):
        jitter,amp=np.exp(q)
        L=np.tril(cholesky(E+jitter*jitter*G+amp*amp*A,lower=True,check_finite=False))
        u=solve_triangular(L,np.column_stack((X,a.y)),lower=True,check_finite=False)
        Q,R=np.linalg.qr(u[:,:-1],mode='reduced');z=u[:,-1]
        y=z-Q@(Q.T@z)
        obj=y@y+2*np.log(np.diag(L)).sum()+2*np.log(abs(np.diag(R))).sum()
        if not full:return obj
        beta=np.linalg.solve(R,Q.T@z);V=np.linalg.inv(R)
        if not np.allclose(L@y,a.y-X@beta,atol=1e-8):raise ValueError('factorization mismatch')
        return SimpleNamespace(score=obj,L=L,z=z,Q=Q,t=t,res=y,jit=jitter,activity=amp,beta=beta,sig=np.sqrt(np.diag(V@V.T)),names=names,span=np.ptp(t),rank=X.shape[1])
    best=min([minimize(fit,np.log(init),bounds=[(np.log(.03),np.log(50.))]*2,method='L-BFGS-B')for init in ([2.,4.],[4.,.5])],key=lambda r:r.fun)
    return fit(best.x,True)
def alias_summary(a,m,q):
    rows=[]
    p=q['p'];f0=1./p
    def add(label,frequency):
        if frequency<1/3000:return
        z=fixed(m,1/frequency)
        rows.append(dict(id=a.v,anchor=p,label=label,p=1/frequency,rayleigh=abs(f0-frequency)*np.ptp(a.t),
                    sampling_modulus=abs(np.mean(np.exp(2j*np.pi*(frequency-f0)*m.t))),**z))
    for clock in [1.,.9972695663,29.530588,365.2569]:
        for h in [-2,-1,1,2]:
            if clock>2. and abs(h)>1:continue
            add(str(clock)+'_'+str(h),abs(f0+h/clock))
        add('clock_'+str(clock),1/clock)
    if a.v in ROT:
        for rot in [ROT[a.v]]+([68.]if a.v=='v02'else []):
            for h in [1,2,3,4]:add('rotation_'+str(rot)+'_'+str(h),h/rot)
    for r in a.ctrl:
        kp=num(r['pl_orbper'])
        for k in [.5,1.,2.,3.]:
            for h in [-2,-1,0,1,2]:
                v=abs(k/kp+h/.9972695663)
                if abs(v-f0)*m.span<3. and abs(v-1/kp)>1.e-5:add('known_'+r['pl_name']+'_'+str(k)+'_'+str(h),v)
    if a.v=='v01':
        for k in [.25,.3333333333333333,.5,1.,2.]:add('CTOI_14.48_'+str(k),k/14.480392)
    return rows
def run():
    grids=[];selected=[];con=[];tests=[];aliases=[];nogp=[]
    for r,x,_ in registered(ALLOC):
        a=load(r,x);f=period_grid(r,a);main=residual(a)
        y=response(a,main,f)
        aliases.extend(alias_summary(a,main,y))
        if a.v not in ROT:continue
        for rot in [ROT[a.v]]+([68.]if a.v=='v02'else []):
            models=[]
            for nrot in (1.,3.,8.):
                for gamma in (.5,2.,5.):
                    fit=qp(a,rot,nrot,gamma);q=response(a,fit,f)
                    score=dict(id=a.v,rot=rot,nrot=nrot,gamma=gamma,night_jitter=fit.jit,activity_rms=fit.activity,
                        reml_gain=main.score-fit.score,**q,nominal_at_original=fixed(fit,y['p'])['gain'])
                    grids.append(score);models.append((fit,score))
            fit,score=max(models,key=lambda z:z[1]['reml_gain']);selected.append(score)
            label='qp_'+str(rot)
            con.extend(predictors(a,fit,label));tests.extend(null(a,fit,f,score,label,8191))
            print(a.host,rot,*(round(float(score[k]),3)for k in ['nrot','gamma','reml_gain','p','gain','mass','nominal_at_original']))
    for k,v in [('gp',grids),('gp_best',selected),('gp_null',tests),('gp_controls',con),('aliases',aliases)]:write(D/(k+'.csv'),v)
if __name__=='__main__':run()
