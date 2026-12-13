"""Posterior transit fits for HIP 8152. Run at native 2-minute cadence.
Midtimes, period, depth and shape are estimated jointly. Each window has a distinct
linear baseline marginalized under a flat prior. Optional correlated noise via celerite2.
No velocity data enter these estimates. Selected ephemeris mode, conditional errors.
"""
from hip_phot import *
from celerite2 import GaussianProcess,terms,driver
import emcee
import time
from scipy.special import ndtri
from scipy.stats import rankdata
from pathlib import Path
DRAWS=OUT/'chains'
DRAWS.mkdir(parents=True,exist_ok=True)
def quant(x,axis=0):return np.quantile(np.asarray(x),[.025,.16,.50,.84,.975],axis=axis)
def values(z):
    q=quant(z)
    return [q[2],q[2]-q[1],q[3]-q[2],q[0],q[4]]
def rhat(x):
    # rank normalized split Rhat on independent ensemble runs, *not* walkers.
    # Each half-run supplies one chain, with the walker positions pooled per step.
    m,n=x.shape
    def f(y):
        a=rankdata(y).reshape(m,n)
        v=ndtri((a-.375)/(m*n+.25));w=np.mean(np.var(v,axis=1,ddof=1));b=np.var(v.mean(1),ddof=1)
        return np.sqrt((n-1)/n+b/w)
    return max(f(x),f(abs(x-np.median(x))))
class Fit:
    def __init__(self,name):
        self.name=name
        lab='long'
        for k in ['b','c','short']:
            if name.startswith(k+'_'):lab=k
        self.lab=lab
        self.gp='gp' in name
        self.circ='circ' in name
        self.floatld='qld' in name
        self.ecc='ecc' in name
        self.ldu,self.ldv=.319,.265
        self.s=getseg(lab,extra='four' in name,span=(.9 if 'wide' in name else None),
                      degree=2 if 'quad' in name else 1,field=('SAP_FLUX' if 'sap' in name else 'PDCSAP_FLUX'))
        if lab=='long' and any(x in name for x in ('hybrid','fast','qlp')):
            from hip_newseg import replace
            self.s=replace(self.s,name,2 if 'quad' in name else 1)
        self.s=[s for s in self.s if f'omit{s.sec}' not in name]
        first=pd.read_csv(OUT/'first_native_fits.csv')
        v=first[(first.label==lab)&(first.extra==int('four' in name))&(first.field==('SAP_FLUX' if 'sap' in name else 'PDCSAP_FLUX'))].iloc[0]
        self.E0=v.epoch;self.P0=v.period
        self.x=np.concatenate([s.t-(self.E0+s.cycle*self.P0) for s in self.s])
        self.cy=np.concatenate([np.full(s.n,s.cycle,dtype=float) for s in self.s])
        self.tt=np.hstack([s.x-s.x.min()+j*70 for j,s in enumerate(self.s)])
        self.ix=np.hstack([np.full(s.n,i) for i,s in enumerate(self.s)])
        self.X=np.vstack([s.X for s in self.s])
        self.y=np.hstack([s.y for s in self.s])
        self.err=np.hstack([s.err for s in self.s])
        self.s2=self.err**2
        self.group=np.cumsum([0]+[s.n for s in self.s[:-1]])
        self.noise0=np.hstack([np.full(s.n,i) for i,s in enumerate(self.s)])
        self.sec=np.unique([s.sec for s in self.s]);self.idx=np.searchsorted(self.sec,np.hstack([np.full(s.n,s.sec) for s in self.s]))
        self.pnames=['t0','p','k','impact','u','v']
        if self.circ or self.ecc:self.pnames+=['M','R']
        else:self.pnames+=['dur']
        if self.ecc:self.pnames+=['ecos','esin']
        self.pnames+=['lnerr_'+str(i) for i in self.sec]
        if self.gp:self.pnames+=['lnamp','lnrho']
        self.np=len(self.pnames)
        self.d0=.26 if lab=='long' else EPH[lab][2]
        self.init=v
        self.nsub=3 if 'high' not in name else 7
        self.maxcy=max(1,np.max(abs(self.cy)))
        self.use=abs(self.x)<.97*self.d0
        self.x0=self.x[self.use];self.cyc=self.cy[self.use]
        self.stellar=(.91,.06,.95,.04) if 'a23' in name else (.838,.042,.958,.039)
        self.ldprior=.075 if 'wideLD' not in name else .17
    def initialize(self,nwalk,rng):
        s=self.init;v=self.stellar
        k0={'long':.026,'b':.024,'c':.024,'short':.013}[self.lab]
        b0={'long':.405,'b':.65,'c':.35,'short':.41}[self.lab]
        seed=[]
        while len(seed)<nwalk:
            x=[s.epoch+rng.normal(0,.0030),s.period+rng.normal(0,.8*s.e_period),k0*rng.uniform(.94,1.06),max(.01,abs(b0+rng.normal(0,.12))),self.ldu+rng.normal(0,.04),self.ldv+rng.normal(0,.04)]
            if self.circ or self.ecc:x+=[rng.normal(v[0],v[1]*.7),rng.normal(v[2],v[3]*.7)]
            else:x+=[rng.normal(s.durh/24.,.005)]
            if self.ecc:x+=[rng.normal(0,.035),rng.normal(0,.035)]
            x+=list(rng.normal(.025,.04,len(self.sec)))
            if self.gp:x+=[rng.normal(np.log(90.),.8),rng.normal(np.log(.11),.7)]
            if np.isfinite(self.logp(np.array(x))):seed.append(x)
        return np.array(seed)
    def mean(self,m):
        # Sum through grouped BLAS GEMM for diagonal blocks via reduceat.
        return np.add.reduceat(m,self.group,axis=0)
    def likelihood(self,r,lnerr,noise,explicit=False):
        # Integrate over independent intercept and slope (optionally quadratic)
        # in every window. Gap > 68d between independent GP blocks, rho <=1.0 d.
        eit=np.exp(2.*lnerr)
        v=self.s2*eit[self.idx]
        Y=np.column_stack([r,self.X])
        if self.gp:
            amp,rho=np.exp(noise)
            gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
            gp.compute(self.tt,diag=v)
            if not explicit:
                driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
                v=gp._d
        if explicit:
            val=0.
            for i,s in enumerate(self.s):
                m=self.ix==i
                V=np.diag(v[m])
                if self.gp:V+=gp.kernel.get_value(self.tt[m,None]-self.tt[m][None,:])
                L=cholesky(V,lower=True)
                A=solve_triangular(L,Y[m],lower=True)
                B=A.T@A;cov=B[1:,1:]
                val+=B[0,0]-B[0,1:]@np.linalg.solve(cov,B[1:,0])+2*np.log(np.diag(L)).sum()+np.linalg.slogdet(cov)[1]
            return -.5*val
        # Sum each block separately. We never conflate nuisance coefficients between transits.
        Z=Y.T
        B=np.stack([self.mean((z/v)[:,None]*Y) for z in Z],axis=1)
        A=B[:,1:,1:];b=B[:,1:,0:1]
        cost=(B[:,0,0]-(B[:,0:1,1:]@np.linalg.solve(A,b))[:,0,0]).sum()
        ldet=np.log(v).sum()+np.linalg.slogdet(A)[1].sum()
        return -.5*(cost+ldet)
    def logp(self,x,explicit=False):
        t0,p,k,b,u,v=x[:6]
        if not (.002<k<.15 and 0<b<1.+k and u>0 and u+v<1. and u+2*v>0):return -np.inf
        if not (abs(t0-self.E0)<.32*self.d0 and abs(p-self.P0)<=self.d0*.44/self.maxcy):return -np.inf
        lp=-.5*(((u-self.ldu)/self.ldprior)**2+((v-self.ldv)/self.ldprior)**2) if not self.floatld else 0.
        j=7
        if self.circ or self.ecc:
            m,r=x[6:8];j=8
            if not (.5<m<1.3 and .55<r<1.45):return -np.inf
            M,dM,R,dR=self.stellar
            lp-=.5*(((m-M)/dM)**2+((r-R)/dR)**2)
            aa=scaleas(p,m,r)
            d=duration(p,k,b,aa)
            if self.ecc:
                h,g=x[j:j+2];j+=2
                e=np.hypot(h,g)
                if e>.45:return -np.inf
                lp-=.5*(e/.08)**2
                # Local velocity approximation, exact circular limit.
                d*=np.sqrt(1.-e*e)/(1.+g)
                lp+=np.log((1.+g)/(1.-e*e))
        else:d=x[6]
        if not .25*self.d0<d<1.68*self.d0:return -np.inf
        le=x[j:j+len(self.sec)];j+=len(le)
        if np.any(abs(le)>.75):return -np.inf
        lp-=.5*le@le/.15**2
        if self.gp:
            la,lr=x[j:]
            if not -2.<la<8. or not np.log(.0125)<lr<0.:return -np.inf
            lp-=.5*((la-np.log(75.))/1.35)**2
        r=self.y.copy()
        times=self.x0-((t0-self.E0)+(p-self.P0)*self.cyc)
        # All accepted transits must lie fully inside the fast evaluation slice.
        # Revert to full window for exceptional shifts.
        if np.max(abs((t0-self.E0)+(p-self.P0)*self.cyc))+.5*d+.001<.97*self.d0:
            r[self.use]-=transit(times,p,k,b,d,u,v,n=self.nsub)
        else:r-=transit(self.x-((t0-self.E0)+(p-self.P0)*self.cy),p,k,b,d,u,v,n=self.nsub)
        return lp+self.likelihood(r,le,x[j:],explicit=explicit)
def posterior(obj,x,seed):
    a=pd.DataFrame(x,columns=obj.pnames)
    p=a.p.to_numpy();k=a.k.to_numpy();b=a.impact.to_numpy()
    rng=np.random.default_rng(seed)
    if obj.circ or obj.ecc:
        aa=scaleas(p,a.M.values,a.R.values)
        a['dur']=duration(p,k,b,aa)
        if obj.ecc:
            a['ecc']=np.hypot(a.ecos,a.esin)
            a['dur']*=np.sqrt(1.-a.ecc**2)/(1.+a.esin)
    else:
        M,dM,R,dR=obj.stellar
        a['M']=rng.normal(M,dM,len(a));a['R']=rng.normal(R,dR,len(a))
    d=a.dur.to_numpy()
    a['hrs']=d*24.
    a['k2_ppm']=k**2*1e6
    a['depth_ppm']=1.e6*(1.-batman._quadratic_ld._quadratic_ld(np.ascontiguousarray(b),float(np.median(k)),.32,.265,1))*k**2/np.median(k)**2
    # The inexpensive estimate here is replaced by native batman on the retained draws.
    a['Rp']=k*a.R*695700./6378.1
    a['as']=np.sqrt(b*b+((1.+k)**2-b*b)/np.sin(np.pi*d/p)**2)
    a['rho_circ']=a['as']**3/(4.20832**3*p**2)
    a['a_AU']=np.cbrt(a.M*(p/365.25)**2)
    a['i_circ']=np.degrees(np.arccos(b/a['as']))
    a['ingmin']=.5*(d-p/np.pi*np.arcsin(np.sqrt(np.maximum(0,((1.-k)**2-b*b)/(a['as']**2-b*b)))))*1440.
    a['g']=np.cbrt(a.rho_circ/(a.M/a.R**3))
    a['T30']=a.t0-53*a.p if obj.lab=='long' else a.t0
    a['logp_model']=0.
    if obj.gp:
        a['amp']=np.exp(a.lnamp);a['rho_h']=24.*np.exp(a.lnrho)
    return a
def run(name,walk=40,steps=2300,burn=900,reps=4,seed=19231):
    obj=Fit(name)
    print(name,'n',len(obj.x),'ndim',obj.np,'events',[(s.sec,s.cycle) for s in obj.s],flush=True)
    results=[];diags=[];statsrows=[];t0=time.time()
    for r in range(reps):
        key=seed+211*r
        np.random.seed(key)
        rng=np.random.default_rng(key)
        pos=obj.initialize(walk,rng)
        if r==0:
            a,b=obj.logp(pos[0]),obj.logp(pos[0],True)
            print('Cholesky check',a-b,flush=True)
            assert abs(a-b)<.00001
        sm=emcee.EnsembleSampler(walk,obj.np,obj.logp,moves=[(emcee.moves.StretchMove(a=1.75),.7),(emcee.moves.DEMove(),.3)])
        sm.run_mcmc(pos,steps,progress=False)
        ac=sm.get_autocorr_time(discard=burn,tol=0)
        z=sm.get_chain(discard=burn)
        diags.extend(z[:2*(len(z)//2)].reshape(2,-1,obj.np))
        post=posterior(obj,sm.get_chain(discard=burn,flat=True,thin=4),key+55)
        post['logp_model']=sm.get_log_prob(discard=burn,flat=True,thin=4)
        post['depth_ppm']=[(1.-batman._quadratic_ld._quadratic_ld(np.array([b]),k,u,v,1)[0])*1.e6 for b,k,u,v in zip(post.impact,post.k,post.u,post.v)]
        post['ensemble']=r
        statsrows.append(dict(ensemble=r,seed=key,walkers=walk,steps=steps,burn=burn,tau_max=max(ac),accept=sm.acceptance_fraction.mean(),**{'tau_'+n:v for n,v in zip(obj.pnames,ac)}))
        results.append(post)
        post.to_parquet(DRAWS/f'{name}_rep{r}.parquet',index=False)
        print(name,r,'seconds',round(time.time()-t0,2),'accept',round(sm.acceptance_fraction.mean(),3),'maxTau',round(max(ac),1),post[['p','k','impact','hrs','Rp']].median().round(6).values,flush=True)
    pd.DataFrame(statsrows).to_csv(DRAWS/f'{name}_diagnostics.csv',index=False)
    a=pd.concat(results,ignore_index=True)
    dx=np.stack(diags)
    fits=[]
    for col in a:
        if col=='ensemble':continue
        z=dict(case=name,par=col,**dict(zip(['median','lo','hi','q025','q975'],values(a[col]))))
        if col in obj.pnames:
            z['Rhat']=rhat(dx[:,:,obj.pnames.index(col)])
            z['ESS_est']=reps*(steps-burn)*walk/np.mean([s['tau_'+col] for s in statsrows])
        fits.append(z)
    q=pd.DataFrame(fits)
    q.to_csv(DRAWS/f'{name}_params.csv',index=False)
    print(q[q.par.isin(['t0','p','Rp','k','hrs','impact','amp','rho_h','rho_circ','g'])].round(7).to_string(index=False))
def load(name):return pd.concat([pd.read_parquet(p) for p in sorted(DRAWS.glob(name+'_rep*.parquet'))],ignore_index=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
