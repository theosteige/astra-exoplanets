"""What hypothetical stellar orbits would have been difficult to see?
Custom finite sensitivity tests motivated by Wood et al. 2021, not a run of
MOLUSC and not a validation probability for the planet candidate.
"""
from hip_rv import data,build,OUT
from hip_imaging import PC,curve,source,centers
from astropy.time import Time
from astropy.constants import au,GM_sun
from scipy.stats import qmc
import numpy as np, pandas as pd
from functools import lru_cache
import sys,time,json
WIDE=PC/'bound'
WIDE.mkdir(exist_ok=True)
M1=.838
R1=.958
PAR=9.787149
BANDS='g832 g562 w832 w562 pbr'.split()
FREQ=np.sqrt(GM_sun.value/au.value**3)*(365.25*86400)
AUYR=au.value/(365.25*86400.)
TWOPI=2.*np.pi
@lru_cache(None)
def stellar_grid():
    h=pd.read_csv(PC/'main_sequence.csv')
    r=pd.read_csv(PC/'photons.csv').merge(pd.read_csv(PC/'gaia_colors.csv'),on=['teff','logg'])
    def surf(key,teff,logg):
        t={lg:np.interp(teff,d.teff,np.log(d[key])) for lg,d in r.sort_values('teff').groupby('logg')}
        g=list(t.keys())
        return np.exp([np.interp(l,g,s)for s,l in zip(np.stack(list(t.values())).T,logg)])
    h['Gapp']=surf('Gapp',h.teff,h.logg)
    h=h.groupby('m').median(numeric_only=True).reset_index()
    host=r[(r.teff==5600)&(r.logg==4.5)].iloc[0]
    return h,host
def light(m,law='twin'):
    h,host=stellar_grid()
    bands=['T','green','Gapp']+BANDS
    d={};q=m/M1
    for k in bands:
        # Raw empirical main sequence. The inferred primary is somewhat brighter
        # than the mean field star of its mass. A second law joins smoothly at q=1.
        logr=np.log(h[k]*h.r**2/(host[k]*R1**2))
        x=np.interp(m,h.m,logr)
        if law=='twin':
            x=x-np.interp(M1,h.m,logr)*np.clip((q-.70)/.30,0.,1.)**2
        r=np.minimum(1.,np.exp(x))
        d[k]=-2.5*np.log10(r) if k in BANDS else r/(1.+r)
    return d
def draw(power,seed,circular):
    x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(power)
    a=np.exp(np.log(.3)+x[:,0]*np.log(1000./.3))
    # Angles are defined in the sky-plane basis (east,north,away).
    return np.c_[a,.08+(M1-.08)*x[:,1],(0. if circular else .9)*x[:,2],x[:,3]*2.-1.,TWOPI*x[:,4:7]]
class Orbits:
    def __init__(self,M):
        self.M=M
        a,m,e,c,w,O,an=(j[:,None] for j in M.T)
        self.n=FREQ*np.sqrt((m+M1)/a**3)
        self.a=a;self.e=e;self.L=an
        self.j=np.sqrt(1.-e*e);self.b=m/(M1+m)
        so=np.sin(O);co=np.cos(O);sw=np.sin(w);cw=np.cos(w)
        self.u=[cw*co-sw*so*c,cw*so+sw*co*c,sw*np.sqrt(1.-c*c)]
        self.v=[-sw*co-cw*so*c,-sw*so+cw*co*c,cw*np.sqrt(1.-c*c)]
    def evaluate(self,t,sky=True,verify=False):
        M=(self.L+(t-2019.5)*self.n+np.pi)%TWOPI-np.pi
        E=M+.85*self.e*np.sign(M)
        for _ in range(7):E-=(E-self.e*np.sin(E)-M)/(1.-self.e*np.cos(E))
        co=np.cos(E);s=np.sin(E)
        if verify:assert abs(E-self.e*s-M).max()<5.e-12
        if sky:
            # Relative offset in mas, in tangent-plane coordinates on sky.
            x=self.a*(co-self.e)*PAR;y=self.a*self.j*s*PAR
            return self.u[0]*x+self.v[0]*y,self.u[1]*x+self.v[1]*y
        # Relative line-of-sight velocity in m/s.
        return self.n*self.a*AUYR*(-self.u[2]*s+self.v[2]*co*self.j)/(1.-self.e*co)
def ty(t):return Time(np.array(t)+2457000.,format='jd',scale='tdb').jyear
@lru_cache(None)
def setup():
    # Actual archive times. Separate instrument offsets, known ephemerides
    # and both proposed planetary signals can absorb some of a stellar orbit.
    rv=data()
    x,cols=build(rv,'sbcL')
    sigma=np.hypot(rv.err,np.where(rv.inst=='HIRES',5.,3.)).to_numpy()
    Q=np.linalg.qr(x/sigma[:,None],mode='reduced')[0]
    P=np.linalg.qr(x,mode='reduced')[0]
    y=rv.rv.to_numpy()/sigma
    r=y-Q@(Q.T@y)
    # Three imaging epochs, in the same order as the keys below.
    obs=pd.read_csv(PC/'epochs.csv').set_index('key')
    ti=Time(obs.loc[['g','w','p'],'date'].to_list(),format='isot',scale='utc').tdb.jyear
    s=pd.read_csv(PC/'illustrative_scans.csv')
    pa=np.deg2rad(s.pa.to_numpy());sc=np.stack([np.sin(pa),np.cos(pa)],axis=1)
    t=Time(s.btjd.to_numpy()+2457000.,format='jd',scale='tdb')
    tau=t.tcb.jyear-2017.5
    primary=source()
    p=(s[['ea','no']].to_numpy()-tau[:,None]*np.array([primary.pmra,primary.pmdec]))/PAR
    wt=np.sqrt(s.wt.to_numpy()/s.wt.sum())
    D=np.c_[sc,sc*tau[:,None],(p*sc).sum(1)]
    H=np.linalg.qr(D*wt[:,None],mode='reduced')[0]
    # Smoothed HGCA epochs based on the reported central times. Use a
    # simple uniformly weighted 34-month Gaia and 3.3-year Hipparcos window.
    tg=2016.+np.linspace(-17./12.,17./12.,30)
    th=1991.35+np.linspace(-1.65,1.65,34)
    return ty(rv.t),sigma,Q,P,r,ti,t.tdb.jyear,sc,wt,H,tg,th
def eval_batch(M,laws=('twin','field'),verify=False):
    s=Orbits(M)
    tr,sig,Q,P,r,ti,ts,sc,wt,H,tg,th=setup()
    orb=s.evaluate(tr,False,verify)
    V=orb/sig;V-=V@Q@Q.T
    v2=np.sum(V*V,axis=1)
    vy=V@r
    un=orb-orb@P@P.T
    rms=np.sqrt(np.mean(un**2,axis=1))
    # Use actual projected separation on each night of imaging.
    ei,ni=s.evaluate(ti,True,verify)
    arc=np.hypot(ei,ni)*.001
    limits={}
    for key in BANDS:
        u=curve(key)
        sep=arc[:,dict(g=0,w=1,p=2)[key[0]]]
        # No claimed sensitivity beyond the published field or within the
        # innermost quoted *non-zero* separation (especially Palomar).
        lo=u[u[:,0]>0.,0].min()
        limits[key]=np.where((sep>=lo)&(sep<=u[-1,0]),np.interp(sep,u[:,0],u[:,1]),-99.)
    # Along-scan positional deviations after best five-parameter astrometry.
    e,n=s.evaluate(ts,True,verify)
    y=(sc[:,0]*e+sc[:,1]*n)*wt
    asr=np.linalg.norm(y-y@H@H.T,axis=1)
    eg,ng=s.evaluate(tg,True,verify)
    eh,nh=s.evaluate(th,True,verify)
    def pm(c,d):
        xx=tg-tg.mean()
        return ((c@xx)/(xx@xx)-(c.mean(1)-d.mean(1))/(tg.mean()-th.mean()))
    vx=pm(eg,eh);vy0=pm(ng,nh)
    m=M[:,1];b=s.b[:,0]
    result={}
    for law in laws:
        flux=light(m,law)
        im=np.max(np.array([limits[k]-flux[k] for k in BANDS]),axis=0)
        # Center of light limit for single-line RV and photocenter. Since
        # the star cannot be brighter than the primary in this grid, the
        # centroid convention is usually more permissive. Retain both.
        c=flux['green']-b;u=flux['Gapp']-b
        dcent=c*c*v2-2*c*vy;dstar=b*b*v2+2*b*vy
        delta=np.minimum(dcent,dstar)
        ascat=asr*np.abs(u);pma=np.hypot(vx,vy0)*np.abs(u)
        dr=np.minimum(np.abs(c),b)*rms
        imsel=im<0.
        rvsel=delta<25.
        astro=(ascat<.3)&(pma<.5)
        modest=(im<1.)&(dr<10.)&(ascat<1.)&(pma<1.5)
        out=pd.DataFrame(dict(a=M[:,0],m=m,e=M[:,2],cosi=M[:,3],q=m/M1,period=TWOPI/s.n[:,0],peri=M[:,0]*(1.-M[:,2]),
            f=flux['T'],dg=flux['green'],phot_factor=np.abs(u),frac_g=flux['Gapp'],im=im,sep=arc[:,0],sep_p=arc[:,2],sep_g=np.hypot(eg.mean(1),ng.mean(1))*.001,
            rv_change=delta,rv_rms=dr,al=ascat,hg=pma,image=imsel,rv=rvsel,ast=astro,both=imsel&rvsel,
            all3=imsel&rvsel&astro,loose=modest,no_hg=imsel&rvsel&(ascat<.3),no_al=imsel&rvsel&(pma<.5),
            no_rv=imsel&astro,no_im=rvsel&astro,phys=imsel&(dstar<25.)&(asr*b<.3)&(np.hypot(vx,vy0)*b<.5)))
        if verify:
            assert (out[['a','f','m','al','hg','rv_rms','im','rv_change']].isna().sum().sum()==0)
            assert np.all(out.rv_change>-np.dot(r,r)-1.e-5)
        result[law]=out
    return result
def check():
    p=draw(12,1941,False)
    z=eval_batch(p,verify=True)
    r=p.copy();r[:,2]=0.;r[:,3]=0.
    v=Orbits(r)
    a=v.evaluate(np.array([2019.5]),False,True)
    t0=v.evaluate(np.array([2019.5-1.e-5,2019.5+1.e-5]),True,True)
    de,dn=(np.diff(y,axis=1)/2.e-5*AUYR/PAR for y in t0)
    assert np.allclose(np.sqrt(a*a+de*de+dn*dn),v.a*v.n*AUYR,rtol=1.e-6)
    r[:,3]=1.
    assert np.max(abs(Orbits(r).evaluate(np.array([2016.]),False)))==0.
    assert np.isclose(light(np.array([M1]))['T'][0],.5)
    print('units, convergence, finite differences, face-on RV and equal-light endpoint OK',flush=True)
    print('m f_T f_green f_G')
    m=np.array([.08,.12,.2,.3,.4,.5,.6,.7,.8,.825,.838])
    d=light(m)
    print(np.c_[m,d['T'],d['green'],d['Gapp']].round(5))
def table(d,law,mode):
    stats=[]
    def one(k,m):
        q=d[m];n=len(q)
        if not n:return
        x=dict(mode=mode,law=law,test=k,n=n,atmedian=q.a.median())
        for y in 'image rv ast both all3 loose no_hg no_al no_rv no_im phys'.split():
            x[y]=int(q[y].sum())
        stats.append(x)
    one('all',np.ones(len(d),bool))
    for left,right in [(.3,1.),(1.,3.),(3.,10.),(10.,30.),(30.,100.),(100.,300.),(300.,1000.)]:
        k=(d.a>=left)&(d.a<right)
        one(f'{left}-{right} AU',k)
        one(f'{left}-{right} AU 2..45%',k&(d.f>=.02)&(d.f<=.45))
    for left,right in [(0.,.0008),(.0008,.002),(.002,.01),(.01,.02),(.02,.08),(.08,.25),(.25,.45),(.45,.5001),(.0008,.45),(.02,.45),(.08,.45),(.02,.51)]:
        one(f'{left}-{right} light',(d.f>=left)&(d.f<right))
    one('bright wide', (d.f>=.02)&(d.f<.45)&(d.peri>2.))
    for label,sel in [('Palomar',d.sep_p<=9.857),('outer',d.sep_p>9.857),('Gaia5',d.sep_g<5.),('Gaia1',d.sep_g<1.)]:
        for left,right in [(0.,.0008),(.0008,.002),(.002,.01),(.01,.02),(.02,.08),(.08,.25),(.25,.45),(.45,.5001),(.0008,.45),(.02,.45),(.08,.45),(.02,.51)]:
            one(f'{label} {left}-{right}',sel&(d.f>=left)&(d.f<right))
    z=pd.DataFrame(stats)
    return z
def run(power,seed,circular,save=True):
    t=time.monotonic()
    a=draw(power,seed,circular)
    ds={'twin':[],'field':[]}
    mode='circle' if circular else 'ecc'
    for i in range(0,len(a),3072):
        part=eval_batch(a[i:i+3072])
        for key,d in part.items():ds[key].append(d)
        if i%196608==0:print(mode,i,'elapsed',round(time.monotonic()-t,2),flush=True)
    out=[]
    for key in ds:
        d=pd.concat(ds[key],ignore_index=True)
        v=table(d,key,mode);out.append(v)
        d['index']=d.index
        sel=d.loose|d.all3
        q=d[sel].copy()
        for j,k in enumerate(['a','m','e','cosi','w','Omega','M0']):
            if k not in q:q[k]=a[sel,j]
        if save:
            q.to_parquet(WIDE/f'{mode}_{key}_retained.parquet',index=False)
            sparse=d.iloc[::17].copy()
            sparse.to_parquet(WIDE/f'{mode}_{key}_sample.parquet',index=False)
        print(v[v.test.isin(['all','0.02-0.45 light','0.08-0.45 light','0.45-0.5001 light'])].to_string(index=False))
    if save:
        pd.concat(out).to_csv(WIDE/f'summary_{mode}.csv',index=False)
        (WIDE/f'meta_{mode}.json').write_text(json.dumps(dict(power=power,seed=seed,mode=mode),indent=2))
    print(mode,'seconds',time.monotonic()-t,flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':check()
        elif arg=='small':run(14,731271,False,False)
        else:
            i,j,k=arg.split(':');run(int(i),int(j),k=='circle')

