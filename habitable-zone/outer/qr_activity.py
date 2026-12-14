"""Model comparison with alternative clocks and a rotation-aware covariance."""
from qr_scan import *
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
        for rot in [ROT[a.v]]+([97.,109.2]if a.v=='q05'else []):
            for h in [1,2,3,4]:add('rotation_'+str(rot)+'_'+str(h),h/rot)
    for r in a.ctrl:
        kp=num(r['pl_orbper'])
        for k in [.5,1.,2.,3.]:
            for h in [-2,-1,0,1,2]:
                v=abs(k/kp+h/.9972695663)
                if abs(v-f0)*m.span<3. and abs(v-1/kp)>1.e-5:add('known_'+r['pl_name']+'_'+str(k)+'_'+str(h),v)
    if a.v in ('q01','q05'):
        P={'q01':2.02,'q05':37.9}[a.v]
        for k in [.25,.5,1.,2.]:add('other_'+str(P)+'_'+str(k),k/P)
    # Compare strong out-of-band aliases against the actual cadence, not only generic clocks.
    field=broad(a,m)
    for z in field:
        if not z['in_hz']:add('broad_'+str(z['rank']),z['f'])
    return rows
def extra_signed(a):
    c=a.ctrl[0]
    if not c['pl_orbtper']:return
    # Counterfactual label diagnostic only. Never substitute for the registered control.
    r=SimpleNamespace(**vars(a));r.ctrl=[dict(c,pl_tranmid=c['pl_orbtper'],pl_orbtper='')]
    for name,b in [('periastron',a),('conjunction',r)]:
        model=residual(b,'signed');s=model.beta[-1]/model.sig[-1]
        yield dict(id=a.v,role='post hoc check',clock=c['pl_name'],epoch=c['pl_orbtper'],interpretation=name,
                   amplitude=model.beta[-1],error=model.sig[-1],z=s,inverse_z=-s)
def run():
    rows=defaultdict(list)
    for r,x,_ in registered(ALLOC):
        a=load(r,x);f=period_grid(a.r,a);main=residual(a);obs=response(a,main,f)
        rows['aliases'].extend(alias_summary(a,main,obs));rows['phase_diagnostic'].extend(extra_signed(a))
        fits=[]
        for rot in [ROT[a.v]]+([97.,109.2]if a.v=='q05'else []):
            for scale in (1.,3.,8.):
                for gamma in (.5,2.,5.):
                    m=qp(a,rot,scale,gamma)
                    z=response(a,m,f);at=fixed(m,obs['p'])
                    row=dict(id=a.v,rotation=rot,life_cycles=scale,gamma=gamma,jitter=m.jit,activity=m.activity,score_diff=main.score-m.score,
                             **z,gain_at_original=at['gain'],amp_at_original=at['k'])
                    fits.append((m,row));rows['gp'].append(row)
        best,q=max(fits,key=lambda v:v[1]['score_diff'])
        rows['gp_best'].append(q)
        checks=null(a,best,f,q,'gp',8191)
        for x in checks:x['bonf3']=min(1.,3.*x['p'])
        rows['gp_nulls'].extend(checks)
        print(a.host,'QP',*[round(x,3)for x in (q['rotation'],q['score_diff'],q['p'],q['gain_at_original'],checks[0]['bonf3'])],flush=True)
    for k,v in rows.items():write(Q/(k+'.csv'),v)
if __name__=='__main__':run()
