"""Adversarial 2P tests of the most direct stellar alternatives to HIP 8152 P40.
Profiles only. More freedom than a physical binary fit. Finite integration.
Units: k smaller/larger radius. f1 is larger star's share of *all* aperture
light. Times are BJD_TDB - 2457000. Does not read the velocity fit.
"""
from hip_dilution import Profile,DLD,transit,driver
from scipy.integrate import quad
from scipy.optimize import minimize
import numpy as np,pandas as pd,sys,time
# The relaxed impact bound is 0.998, declared in the tests log.
K=[.025,.027,.03,.035,.04,.055,.075,.10,.13,.16,.2,.25,.3,.4,.5,.65,.8,.9,1.]
def independent(z,k,u,v):
    # 1D ring integration, independent of batman's analytic expressions.
    def arc(r):
        if z==0:return 2*np.pi if r<=k else 0.
        if z+r<=k:return 2*np.pi
        if abs(z-r)>=k:return 0.
        return np.arccos(np.clip((z*z+r*r-k*k)/(2*r*z),-1.,1.))*2
    def fun(r):
        h=1.-np.sqrt(1.-r*r)
        return r*arc(r)*(1.-u*h-v*h*h)
    loss=quad(fun,0.,1.,points=[p for p in [abs(k-z),k+z] if 0<p<1.],epsabs=1.e-10)[0]
    return -1.e6*loss/(np.pi*(1.-u/3.-v/6.))
def check():
    vals=[]
    for k in [.025,.08,.5,.99,1.,1.001,1.25,2.,4.,10.,40.]:
        for u,v in [(.32,.25),(.003,.86),(.99,-.485)]:
            s=np.linspace(max(0.,k-1.01),k+1.1,121)
            x=81./(2*np.pi)*np.arcsin(s/(1+k)*np.sin(.25*np.pi/81.))
            f=transit(x,81.,k,0.,.25,u,v,n=1)
            g=np.array([independent(r,k,u,v) for r in s])
            vals.append(dict(k=k,u=u,v=v,max_abs_ppm=np.max(np.abs(f-g)),scaled_ppm=np.max(np.abs(f-g))*min(1.,.00081/min(1.,k*k))))
    tab=pd.DataFrame(vals)
    tab.to_csv(DLD/'double_integral_check.csv',index=False)
    print('quadrature max ppm',tab.max_abs_ppm.max(),'scaled',tab.scaled_ppm.max())
    assert tab.scaled_ppm.max()<.25
class Binary(Profile):
    def __init__(self,tag='hybrid',noise='fixed',mode='geom',deg=1):
        super().__init__(tag,noise,'free',True,int(deg))
        self.mode=mode
        self.name='double_'+self.name+'_'+mode
        self.rate=np.array([1.,-1.])
        self.eid=[np.nonzero((self.odd==i)&self.include)[0] for i in (0,1)]
        self.g=self.odd[self.o.group]
    def calc(self,x,k,swap,detail=False):
        e=self.E+.008*x[0]
        p=self.P+.008*(x[0]-x[1]+x[2])/53.
        delta=.008*x[2] # applies to odd eclipses. Free to allow e cos omega.
        kk=np.array([k,1./k])[::1-2*swap]
        if self.mode=='loose':
            m=np.array([x[3],x[4]])
            dur=.25+.025*x[5:7]
            j=7
        else:
            # Maximum of the two impact parameters in units of R1+R2.
            # v_perp ~ (1 +/- e sin omega) v0. Exact conjunction separation
            # is deliberately *not* imposed. Both events must exist.
            h=.1*x[4]
            vrel=1.+h*self.rate
            m=(1.-abs(h))*x[3]/vrel
            ratio=np.sqrt(1.-m*m)/vrel
            dur=(.25+.025*x[5])*ratio/np.sqrt(np.prod(ratio))
            if dur.max()>.45 or dur.min()<.09:
                return 30000.+1.e5*(max(0.,dur.max()-.45)+max(0.,.09-dur.min()))
            j=6
        u=2.*x[j:j+4:2]*x[j+1:j+4:2]
        v=x[j:j+4:2]-u
        b=m*(1.+kk)
        A,r=self.A,self.r;prior=0.
        if self.free:
            A,r=np.exp(x[-2:]);prior=.5*((x[-2]-np.log(75.))/1.35)**2
            setup=self.prepare(A,r)
        else:setup=self.fixed
        gp,wt,U,y,cost0,logdet=setup
        raw=np.zeros_like(y)
        for i in (0,1):
            ix=self.eid[i]
            if abs(e-self.E)+abs(self.P-p)*53.+abs(delta)+dur[i]*.5+.002>.31:
                ix=np.nonzero(self.odd==i)[0]
            dt=self.dt[ix]-((e-self.E)+(p-self.P)*self.o.cy[ix]+i*delta)
            raw[ix]=transit(dt,2*p,kk[i],b[i],dur[i],u[i],v[i],n=3)
        if not np.isfinite(raw).all():return 1.e10
        W=raw.copy()[:,None]
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,W,W)
        W=W[:,0]*wt
        coef=self.o.mean(W[:,None]*U)
        W-=np.sum(U*coef[self.o.ix],axis=1)
        a=np.bincount(self.g,weights=self.o.mean(W*y),minlength=2)
        z=np.bincount(self.g,weights=self.o.mean(W**2),minlength=2)
        frac=np.clip(a/np.maximum(z,1.e-18),0.,1.)
        if frac.sum()>1.:
            r0=np.clip((a[0]-a[1]+z[1])/z.sum(),0.,1.)
            frac=np.array([r0,1.-r0])
        gain=np.sum(2.*a*frac-z*frac**2)
        loss=.5*(cost0+logdet-gain)+prior
        if detail:
            f1,f2=frac[::1-2*swap]
            final=raw*frac[self.odd]
            ctl=-self.o.likelihood(self.o.y-final,self.le,np.log([A,r]))+prior
            assert np.abs(ctl-loss)<.0001,(ctl,loss)
            # Check the small-K clock parameterization and velocity assumptions.
            return dict(profile=self.name,k=k,swap=swap,loss=loss,prior=prior,gain=gain,lnL0=-.5*(cost0+logdet),
                 t_even=e,p_half=p,odd_offset_min=1440.*delta,even_dur=dur[0]*24,odd_dur=dur[1]*24,even_b_norm=m[0],odd_b_norm=m[1],
                 esin=(.1*x[4] if self.mode!='loose' else np.nan),even_u=u[0],even_v=v[0],odd_u=u[1],odd_v=v[1],
                 f_large=f1,f_small=f2,f_total=frac.sum(),delta_mag=-2.5*np.log10(max(frac.sum(),1.e-10)),
                 J=f2/max(k*k*f1,1.e-16),even_ppm=-final[self.odd==0].min(),odd_ppm=-final[self.odd==1].min(),A=A,r=r)
        return loss
    def box(self):
        lim=[(-6.,6.),(-6.,6.),(-9.,9.),(.0001,.998)]
        if self.mode=='loose':lim+=[(.0001,.998),(-5.,7.),(-5.,7.)]
        else:lim+=[(-6.,6.),(-5.,7.)]
        lim+=[(.0001,.99999),(.0001,.99999)]*2
        if self.free:lim+=[(-2.,8.),(np.log(.0125),0.)]
        return lim
    def run_binary(self,ks=K,starts=4):
        t0=time.time()
        self.parity=False
        def reference(x):
            return self.evaluate(x[:-1],x[-1])
        nb=super().bounds()+[(.018,.099)]
        noise=[np.log(self.A),np.log(self.r)] if self.free else []
        ref=[]
        for b,u,q in [(.001,.4,.23),(.4,.65,.25),(.7,.1,.5)]:
            a=minimize(reference,[0.,0.,b,0.,u,q]+noise+[.027],method='L-BFGS-B',bounds=nb,
                       options=dict(ftol=1.e-13,maxiter=180,eps=1.e-6))
            ref.append(a)
        sol=min(ref,key=lambda x:x.fun);refrow=self.evaluate(sol.x[:-1],sol.x[-1],True)
        pd.DataFrame([refrow]).to_csv(DLD/(self.name+'_single.csv'),index=False)
        print('ref',self.name,refrow['loss'],refrow['k'],flush=True)
        self.parity=True
        rows=[];last={}
        for k in ks:
            for swap in (0,1):
                seeds=[]
                if swap in last:seeds.append(last[swap])
                for b,h,root,q,dc,shift in [(.15,.018,.3,.33,0.,0.),(.15,-.018,.04,.24,.55,.17),(.63,.06,.67,.34,1.,-.30),(.46,-.09,.4,.25,1.5,.5),(.001,-.015,.21,.02,.05,.01)]:
                    a=[0.,0.,shift,b]+([b,dc,dc] if self.mode=='loose' else [10.*h,dc])+[root,q]*2+noise
                    seeds.append(a)
                def go(x):
                    return minimize(self.calc,x,args=(k,swap),method='L-BFGS-B',bounds=self.box(),
                                    options=dict(ftol=2.e-12,maxiter=180,eps=1.e-5,maxls=38,gtol=1.e-5))
                ans=[go(x) for x in seeds[:starts]]
                best=min(ans,key=lambda x:x.fun)
                last[swap]=best.x
                row=self.calc(best.x,k,swap,True)
                rows.append(dict(**row,dlnL=row['loss']-refrow['loss'],nfev=sum(x.nfev for x in ans),
                                 converged=best.success,close=sum(x.fun-best.fun<.1 for x in ans),ntry=len(ans)))
                print(self.name,k,swap,'penalty',round(rows[-1]['dlnL'],2),'flux',round(row['f_total'],5),
                      'J',round(row['J'],2),'dur',round(row['even_dur'],2),round(row['odd_dur'],2),
                      'close',rows[-1]['close'],round(time.time()-t0,1),flush=True)
                pd.DataFrame(rows).to_csv(DLD/(self.name+'.csv'),index=False)
        return pd.DataFrame(rows)
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag=='check':check();continue
        if tag=='demo':Binary().run_binary([.03,.1,.35,.8,1.],3);continue
        Binary(*tag.split(':')).run_binary()

