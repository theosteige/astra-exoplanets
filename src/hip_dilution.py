"""Adversarial profiles of diluted eclipses versus the four observed events.

The eclipsed object may contribute any fraction of the aperture flux. Model
one common shape with arbitrary projected speed and, optionally, separate
flux amplitudes for odd and even eclipses. Ratios above 1 represent the
smaller star being covered. Matching *both* eclipses would require both
members to be consistent. This is a profile comparison, not an FPP.
"""
from hip_chain import *
from scipy.optimize import minimize,lsq_linear
import sys
DLD=OUT/'shape'
DLD.mkdir(exist_ok=True)
KGRID=[.025,.026,.027,.03,.035,.04,.05,.06,.075,.09,.10,.12,.15,.2,.25,.3,.4,.5,.6,.75,.9,.99,1.,1.1,1.2,1.4,1.7,1.99,2.5,3.,4.,5.,7.,10.]
class Profile:
    def __init__(self,tag='hybrid',noisemode='free',limb='free',parity=False,deg=1):
        self.name=tag+'_'+noisemode+'_'+limb+('_odd' if parity else '')+('_quad' if deg==2 else '')
        self.parity=parity
        self.free=noisemode=='free';self.ld=limb
        o=self.o=Fit(tag+'_gp'+('_quad' if deg==2 else ''))
        a=load(tag+'_gp')
        self.E=float(a.t0.median());self.P=float(a.p.median())
        self.le=np.array([a['lnerr_'+str(j)].median() for j in o.sec])
        self.A,self.r=float(a.amp.median()),float(a.rho_h.median()/24)
        if noisemode=='high':self.A,self.r=200.,.075
        if noisemode=='white':self.A=1.e-4
        self.dt=o.x+o.E0-self.E+(o.P0-self.P)*o.cy
        self.odd=(o.cy%2!=0).astype(int)
        self.include=abs(self.dt)<.31
        self.include_dt=self.dt[self.include];self.include_cy=o.cy[self.include]
        self.fixed=self.prepare(self.A,self.r) if not self.free else None
    def prepare(self,A,r):
        o=self.o
        gp=GaussianProcess(terms.Matern32Term(sigma=A,rho=r))
        gp.compute(o.tt,diag=o.s2*np.exp(2*self.le[o.idx]))
        Y=np.column_stack([o.y,o.X])
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
        root=1./np.sqrt(gp._d)
        Y*=root[:,None]
        # Orthonormal nuisance bases in independent windows.
        a=Y[:,0].copy();U=np.zeros_like(o.X)
        for j in range(len(o.s)):
            m=slice(o.group[j],o.group[j]+o.s[j].n)
            x=Y[m,1:]
            U[m]=np.linalg.qr(x,mode='reduced')[0]
            a[m]-=U[m]@(U[m].T@a[m])
        t=Y[:,1:].T;Z=np.stack([o.mean(y[:,None]*Y[:,1:]) for y in t],axis=1)
        logdet=np.log(gp._d).sum()+np.linalg.slogdet(Z)[1].sum()
        return gp,root,U,a,a@a,logdet
    def evaluate(self,x,k,detail=False):
        o=self.o
        # Parameterize anchors at S107 and S30. Uniform projected velocity
        # would also give nearly identical profiles for circular P or 2P.
        e=self.E+x[0]*.005
        p=self.P+(x[0]-x[1])*.005/53.
        b=(1.+k)*x[2]
        d=.25+x[3]*.025
        root=x[4];u=2.*root*x[5];v=root-u
        prior=.5*(((u-.319)/.075)**2+((v-.265)/.075)**2) if self.ld=='host' else 0.
        A,r=self.A,self.r
        if self.free:
            A,r=np.exp(x[6:])
            prior+=.5*((x[6]-np.log(75.))/1.35)**2
            setup=self.prepare(A,r)
        else:setup=self.fixed
        gp,wt,U,y,cost0,logdet=setup
        mask=np.zeros_like(y);dt=self.include_dt-((e-self.E)+(p-self.P)*self.include_cy)
        mask[self.include]=transit(dt,p,k,b,d,u,v,n=3)
        if not np.all(np.isfinite(mask)):return 1.e12
        # Apply the exact same linear whitening transform to the eclipse.
        W=mask.copy()[:,None]
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,W,W)
        W=W[:,0]*wt
        coef=o.mean(W[:,None]*U)
        W-=np.sum(U*coef[o.ix],axis=1)
        a=o.mean(W*y);z=o.mean(W**2)
        if self.parity:
            groups=self.odd[o.group]
            a=np.bincount(groups,weights=a);z=np.bincount(groups,weights=z)
        else:
            a,z=np.atleast_1d(a.sum()),np.atleast_1d(z.sum())
        flux=np.clip(a/np.maximum(z,1.e-8),0.,1.)
        gain=np.sum(2.*a*flux-z*flux**2)
        loss=.5*(cost0-gain+logdet)+prior
        if detail:
            m=mask*(flux[self.odd] if self.parity else flux[0])
            check=-o.likelihood(o.y-m,self.le,np.log([A,r]))+prior
            assert abs(check-loss)<1.e-4,(loss,check)
            return dict(k=k,b=b,dur=d*24,t0=e,p=p,u=u,v=v,A=A,r=r,loss=loss,prior=prior,lnL0=-.5*(cost0+logdet),
                        gain=gain,frac_even=flux[0],frac_odd=flux[-1],delta_mag=-2.5*np.log10(max(np.mean(flux),1.e-12)),
                        max_loss_ppm=-m.min(),ingmin=720*d*(1.-np.sqrt(max(0.,((1.-k)**2-b*b)/((1.+k)**2-b*b)))))
        return loss
    def bounds(self):
        b=[(-9.,9.),(-9.,9.),(.00001,.995),(-5.,8.8),(.00001,.9999),(.00001,.99999)]
        if self.free:b+=[(-2.,8.),(np.log(.0125),0.)]
        return b
    def run(self,kseq,starts=5):
        tic=time.monotonic()
        rows=[];last=None
        for k in kseq:
            noise=[np.log(self.A),np.log(self.r)] if self.free else []
            guess=[[0.,0.,.22,.1,.55,.26]+noise,[-1.6,-.3,.6,1.,.25,.7]+noise,
                   [.25,.1,.001,min(6.,5.*k),.035,.22]+noise,
                   [.3,2.2,.82,1.4,.45,.2]+noise,[-2.5,1.,.22,3.,.05,.5]+noise]
            if last is not None:guess.insert(0,last)
            def local(init):
                return minimize(self.evaluate,np.asarray(init),args=(k,),bounds=self.bounds(),method='L-BFGS-B',
                                options={'maxiter':150,'maxls':40,'ftol':2.e-12,'eps':1.e-5,'gtol':5.e-5})
            ans=[local(x) for x in guess[:starts]]
            best=min(ans,key=lambda z:z.fun);last=best.x
            r=self.evaluate(best.x,k,True)
            rows.append(dict(profile=self.name,**r,nfev=sum(x.nfev for x in ans),converged=best.success,reached=sum(x.fun<best.fun+.1 for x in ans),nstart=len(ans)))
            x=pd.DataFrame(rows);x['delta']=x.loss-x.loss.min()
            print(self.name,k,'logdiff',round(x.delta.iloc[-1],2),'f',round(r['frac_even'],6),
                  'b',round(r['b'],2),'t',round(r['dur'],2),'amp',round(r['A'],1),'reached',rows[-1]['reached'],round(time.monotonic()-tic,1),flush=True)
            x.to_csv(DLD/(self.name+'.csv'),index=False)
        return x
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag=='demo':
            Profile('hybrid','fixed').run([.027,.1,.2,.5,.99,1.,2.,5.],3)
            continue
        obj=Profile(*tag.split(':')[:3],parity='odd' in tag,deg=2 if 'quad' in tag else 1)
        obj.run(KGRID,4 if obj.free else 6)

