"""Physical check for an 81.5 d binary hidden in the HIP 8152 aperture.

Illustrative mean main-sequence grid. One flux fraction for the whole EB.
Band surface brightness from solar PHOENIX models through TESS, orbital speed
from the masses, no third body's velocity imposed in the fits. Inclination,
e*sin(omega), small secondary time offset and an overall linear clock are free.
Appropriate only for a pair of ordinary stars; no compact remnants.
"""
from hip_two_eclipses import *
from hip_imaging import PC
from astropy.constants import GM_sun,R_sun
from math import pi,sqrt
from scipy.stats import norm
from pathlib import Path
class Pair(Binary):
    def __init__(self,tag='hybrid',mode='fixed',limb='standard',ceiling=1.,deg=1):
        super().__init__(tag,mode,'geom',deg)
        self.limb=limb;self.ceiling=float(ceiling)
        self.out='dwarfs_'+tag+'_'+mode+'_'+limb+'_'+str(self.ceiling)
        self.cat=pd.read_csv(PC/'main_sequence.csv')
        self.cat['Lum']=self.cat.r**2*self.cat['T']
        self.rows=list(self.cat.itertuples())
        base=DLD/(self.name+'_single.csv')
        self.loss0=float(pd.read_csv(base).loss.iloc[0])
        self.rel=self.o.x+(self.o.E0-self.E)+(self.o.P0-self.P)*self.o.cy
        self.cyo=self.o.cy+(self.odd*0)
        self.ids=[np.nonzero(self.odd==j)[0] for j in (0,1)]
        self.short=[ix[abs(self.rel[ix])<.32] for ix in self.ids]
        self.noise=[np.log(self.A),np.log(self.r)] if self.free else []
        self.nlimb=4 if limb=='free' else 0
    def pair(self,a,b,swap=0):
        r,s=self.rows[a],self.rows[b]
        assert r.r>=s.r
        m=r.m+s.m
        p=2.*self.P
        sma=(m*GM_sun.value*(p*86400./(2*pi))**2)**(1./3.)/R_sun.value
        v=sma*R_sun.value*2*pi/(p*86400.)/1.e3
        f=s.Lum/(r.Lum+s.Lum)
        order=slice(None,None,1-2*swap)
        self.s1=r;self.s2=s;self.swap=swap
        self.k=s.r/r.r;self.kk=np.array([self.k,1./self.k])[order]
        self.rel_light=np.array([1.-f,f])[order]
        self.sma=sma;self.rsum=(r.r+s.r)/sma
        self.v=v;self.d0=p/pi*self.rsum
        return r,s
    def calc_pair(self,x,detail=False,view=False):
        m=x[3];h=x[4]*.1
        st=sqrt(1.-h*h)
        psi=(1.-abs(h))*m
        ci=self.rsum*psi/(1.-h*h)
        if ci>=.7:return 1.e12
        b=psi/(1.+h*self.rate)
        # Near edge-on local orbital motion, neglect e*cos(omega) for the
        # speed, include it implicitly in the fitted small eclipse spacing.
        dur=self.d0*st*np.sqrt(1.-b*b)/(1.+h*self.rate)
        if self.nlimb:
            u=2.*x[5:9:2]*x[6:9:2];v=x[5:9:2]-u
        elif self.limb=='uniform':u=v=(0.,0.)
        else:u,v=(.32,.32),(.25,.25)
        A,r=self.A,self.r;prior=0.
        if self.free:
            A,r=np.exp(x[-2:]);prior=.5*((x[-2]-np.log(75.))/1.35)**2
            setup=self.prepare(A,r)
        else:setup=self.fixed
        gp,wt,U,y,cost0,logdet=setup
        e=.008*x[0];dp=.008*(x[0]-x[1]+x[2])/53.
        delta=.008*x[2]
        raw=np.zeros_like(y)
        p=self.P+dp
        for i in (0,1):
            ix=self.short[i] if abs(e)+abs(dp)*53.+abs(delta)+dur[i]*.5+.002<=.32 else self.ids[i]
            dt=self.rel[ix]-(e+self.cyo[ix]*dp+i*delta)
            raw[ix]=self.rel_light[i]*transit(dt,2*p,self.kk[i],b[i]*(1.+self.kk[i]),dur[i],u[i],v[i],n=3)
        if not np.isfinite(raw).all():return 1.e12
        W=raw.copy().reshape(-1,1)
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,W,W)
        W=W.ravel()*wt
        W-=np.sum(U*self.o.mean(W[:,None]*U)[self.o.ix],axis=1)
        a=W@y;z=W@W
        f=max(0.,min(self.ceiling,a/max(z,1.e-14)))
        gain=(2*a-f*z)*f
        loss=.5*(cost0+logdet-gain)+prior
        if view:return raw*f
        if detail:
            cross=-self.o.likelihood(self.o.y-f*raw,self.le,np.log([A,r]))+prior
            assert abs(cross-loss)<1.e-4,(cross,loss)
            vrel=self.v*sqrt(1.-ci*ci)/st
            Klarge=vrel*self.s2.m/(self.s1.m+self.s2.m)
            r=self.s1;s=self.s2
            def bright(t,key):
                return t.r**2*getattr(t,key)
            return dict(tag=self.out,large=r.spec,small=s.spec,id_big=r.Index,id_small=s.Index,
                swap=self.swap,k=self.k,J=s.T/r.T if hasattr(r,'T') else (s.Lum/r.Lum)/self.k**2,
                r1=r.r,r2=s.r,m1=r.m,m2=s.m,teff1=r.teff,teff2=s.teff,
                f_total=f,f_large=f*self.rel_light[self.swap],f_small=f*self.rel_light[1-self.swap],
                ratio_green=bright(s,'green')/bright(r,'green'),ratio_red=bright(s,'red')/bright(r,'red'),
                even_ppm=-f*raw[self.ids[0]].min(),odd_ppm=-f*raw[self.ids[1]].min(),
                even_hr=dur[0]*24.,odd_hr=dur[1]*24.,m=m,h=h,b_even=b[0]*(1.+self.kk[0]),b_odd=b[1]*(1.+self.kk[1]),
                k_large=Klarge,k_small=vrel-Klarge,incl=np.rad2deg(np.arccos(ci)),sma_Rsun=self.sma,
                e107=e+self.E,p_half=p,odd_min=delta*1440.,u0=u[0],u1=u[1],v0=v[0],v1=v[1],A=A,rho_h=np.exp(x[-1])*24 if self.free else self.r*24,
                loss=loss,prior=prior,delta=loss-self.loss0,lnL0=-.5*(logdet+cost0))
        return loss
    def limits(self):
        b=[(-7.,7.),(-7.,7.),(-10.,10.),(.0001,.999),(-6.,6.)]
        if self.nlimb:b+=[(.0001,.99999),(.0001,.99999)]*2
        if self.free:b+=[(-2.,8.),(np.log(.0125),0.)]
        return b
    def one(self,i,j,swap,nstart=2,prior=None):
        self.pair(i,j,swap)
        m=sqrt(max(0.,1.-(.30/self.d0)**2))
        seeds=[]
        if prior is not None:
            e=(prior.e107-self.E)/.008;g=prior.odd_min/1440./.008
            seeds.append([e,e+g-(prior.p_half-self.P)*53./.008,g,prior.m,prior.h*10.])
        seeds+=[[0.,0.,0.,max(.015,m),.12],[-.9,.25,-.55,.10,-.7],[.25,.0,.15,.68,.62],
                [-1.25,-.45,-1.0,.9,-.25],[1.,-.5,2.,.38,.5],[.25,.25,.01,.012,-.03]]
        def local(seed):
            extra=[.53,.31,.53,.31] if self.nlimb else []
            return minimize(self.calc_pair,seed+extra+self.noise,method='L-BFGS-B',bounds=self.limits(),
                options=dict(maxiter=130,eps=1.e-5,maxls=32,ftol=9.e-12,gtol=.00005))
        fits=[local(v) for v in seeds[:nstart]]
        z=min(fits,key=lambda v:v.fun)
        row=self.calc_pair(z.x,True)
        row.update(nfev=sum(v.nfev for v in fits),success=z.success,close=sum(v.fun-z.fun<.1 for v in fits),starts=len(fits))
        return row
    def grid(self,mode='all',seed=22155):
        t=time.monotonic();result=[];dest=PC/(self.out+'_'+mode+'.csv')
        if mode in ['mini','all','check']:
            if mode=='mini':ids=[0,5,10,12,13,14,18,24,32,38,44,50,56]
            elif mode=='check':ids=[0,13,14,32]
            else:ids=list(range(len(self.rows)))
            inputs=[(i,j,swap,None) for i in ids for j in ids if self.rows[j].r<=self.rows[i].r and (i==j or self.rows[i].r>self.rows[j].r or i>j) for swap in ([0,1] if i!=j else [0])]
            nstart=2
            if mode=='all' and dest.exists():
                result=pd.read_csv(dest).to_dict('records')
                done={(v['id_big'],v['id_small'],v['swap']) for v in result}
                inputs=[s for s in inputs if s[:3] not in done]
        else:
            root='dwarfs_hybrid_fixed_standard_'+(str(self.ceiling) if mode=='capped' else '1.0')
            path=PC/(root+'_'+('mini' if mode=='quick' else 'all')+'.csv')
            a=pd.read_csv(path)
            # Best in each k interval, overall, and the M-star spectral track
            # even when none of those fits is competitive with the primary.
            match1=a.teff1.between(3350,3800)&a.k_large.between(23.,29.)
            match2=a.teff2.between(3350,3800)&a.k_small.between(23.,29.)
            q=pd.concat([a.nsmallest(40,'delta'),a[match1|match2].nsmallest(24,'delta'),
                         a[a.teff1<4000].nsmallest(10,'delta'),a[~a.success].nsmallest(12,'delta'),
                         a.nsmallest(16,'k'),a.sort_values('delta').groupby((a.k*10).astype(int)).head(3)]).drop_duplicates()
            inputs=[(r.id_big,r.id_small,r.swap,r) for r in q.itertuples()]
            nstart=5
        dto=len(result);np.random.default_rng(seed).shuffle(inputs)
        print('start',self.out,mode,len(inputs),'cached',dto,flush=True)
        for ct,(i,j,swap,last) in enumerate(inputs):
            res=self.one(i,j,swap,nstart,last)
            result.append(res)
            if ct%50==0 or ct+1==len(inputs):
                a=pd.DataFrame(result)
                tmp=dest.with_suffix('.temp')
                a.to_csv(tmp,index=False);tmp.replace(dest)
                print('progress',self.out,len(a),round(time.monotonic()-t,2),round(a.delta.min(),3),round(res['delta'],3),flush=True)
        z=pd.DataFrame(result).sort_values('delta')
        cols='large small swap k J f_total even_hr odd_hr k_large k_small delta success'.split()
        print(z[cols].head(4).round(4).to_string(index=False))
        return z
if __name__=='__main__':
    for spec in sys.argv[1:]:
        p=spec.split(':')
        Pair(*p[1:]).grid(p[0])

