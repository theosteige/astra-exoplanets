"""Conditional velocity upper limits. No measured planet mass."""
from fit import *
from math import pi
from astropy.constants import M_sun,M_jup,G as Grav
from scipy.special import logsumexp
from scipy.integrate import cumulative_trapezoid
HOME=ROOT/'checks'
# From src/tic197_gaia.py
C=2.*np.pi*Grav.value/86400.*M_sun.value

def amplitude(p,m,r,e=0.,sini=1.):
    return np.cbrt(C/p)*r/(m+r)**(2./3.)*sini/np.sqrt(1.-e*e)*.001

def kepler(t,p,t0,e,om):
    # Velocity phase consistent with transit u = pi/2 (edge-on).
    E0=np.arctan2(np.sqrt(1.-e*e)*np.cos(om),e+np.sin(om))
    mean=E0-e*np.sin(E0)+2.*pi*(t[None,:]-t0)/p
    wr=(mean+pi)%(2.*pi)-pi
    ex=wr+np.sign(wr)*.75*e
    for j in range(13):
        ex-=(ex-e*np.sin(ex)-wr)/(1.-e*np.cos(ex))
    assert np.max(abs(ex-e*np.sin(ex)-wr))<1e-8
    return ((np.cos(ex)-e)*np.cos(om)-np.sqrt(1.-e*e)*np.sin(ex)*np.sin(om))/(1.-e*np.cos(ex))+e*np.cos(om)

def data():
    g=pd.read_csv(HOME/'mass/gaia.csv')
    g=g[g.valid&np.isfinite(g.bjd_tdb+g.rv+g.rv_error)&(g.rv_error>0)]
    c=pd.read_csv(HOME/'chiron/epochs.csv')
    d=pd.read_csv(HOME/'chiron/orderboot.csv').delta
    return g,c,float(d.median()),float(d.std())
# From src/tic425_mass.py
JM=float((M_jup/M_sun).value)

def geometry(tag='rotation',n=8192,seed=189999):
    g,c,meas,err=data()
    et=ensemble(tag).sample(n,random_state=seed,replace=True).reset_index(drop=True)
    t=np.r_[g.bjd_tdb.to_numpy()-2457000.,c.btjd.to_numpy()]
    WAV=[];K=[]
    for s in '012':
        p=et['period'+s].values;e=et['ecc'+s].values
        om=np.arctan2(et['esin'+s].values,et['ecos'+s].values)if 'esin'+s in et else np.zeros(len(p))
        rv=kepler(t,p[:,None],et['epoch'+s].to_numpy()[:,None],e[:,None],om[:,None])
        WAV.append(np.column_stack([rv[:,:len(g)],rv[:,-1]-rv[:,-4:-1].mean(axis=1)]))
        K.append(amplitude(p,et.mstar.to_numpy(),JM,e,np.sin(np.deg2rad(et['inclination'+s].values))))
    y=np.r_[g.rv.to_numpy()-g.rv.mean(),meas]
    sig=np.r_[g.rv_error.to_numpy(),err]
    dt=np.r_[t[:len(g)]-t[:len(g)].mean(),t[-1]-t[-4:-1].mean()]/365.25
    return np.array(WAV),np.array(K),et.mstar.to_numpy(),dt,y,sig

def loglike(inps,gjit=.15,floor=.1,outer=None,trend=0.,nuis=.02,diff=0.):
    W,K,M,dt,obs,es=inps
    N=W.shape[1];j=0 if outer is None else outer
    y=obs.copy();y[-1]+=diff
    # Analytically integrate out the free Gaia offset. The remaining
    # nuisance amplitudes have independent, signed zero-centered normals.
    iv=1/(es**2+np.r_[np.full(len(ou:=obs[:-1]),gjit**2),floor**2])
    w=iv.copy();w[-1]=0.
    P=np.diag(iv)-np.outer(w,w)/w.sum()
    if trend>0.:
        v=P@dt;P-=np.outer(v,v)/(dt@v+1./trend**2)
    Z=np.stack([W[j],np.broadcast_to(y,W[j].shape)],axis=1)
    G=(Z@P)@Z.transpose(0,2,1)
    det=0.
    if nuis>0.:
        D=np.stack([W[i]for i in range(3)if i!=j],axis=1)*nuis
        C=D@P@D.transpose(0,2,1)+np.eye(2)
        B=Z@P@D.transpose(0,2,1)
        G-=B@np.linalg.inv(C)@B.transpose(0,2,1)
        det=np.linalg.slogdet(C)[1]
    l0=-.5*(G[:,1,1]+det)
    g=G[:,0,0];c=G[:,0,1]
    mm=np.unique(np.r_[np.linspace(0,2,161),np.linspace(2.,20.,181),np.geomspace(20.,150.,101),[.025,.1,.3,.5,1.,2.,5.,10.,13.,20.,50.,80.]])
    a=K[j]
    xs=[]
    for start in range(0,len(mm),24):
        m=mm[start:start+24,None]
        dk=a*m*((M+JM)/(M+m*JM))**(2./3.)
        xs.extend(logsumexp(l0+dk*c-.5*dk**2*g,axis=1)-logsumexp(l0))
    x=np.array(xs)
    A=cumulative_trapezoid(np.exp(x-x.max()),mm,initial=0.)
    A/=A[-1]
    v=np.interp([.50,.90,.95,.99,.997],A,mm)
    pars=np.percentile(c/g,[16,50,84])
    r=dict(m50=v[0],m90=v[1],m95=v[2],m99=v[3],m997=v[4],K1=np.median(a),k0=pars[1],sk=np.median(g**-.5),
       floor=floor,gjit=gjit,trend=trend,nuis=nuis,diff=diff,j=j,mle=mm[np.argmax(x)],n=N)
    r.update({'ll'+str(t):np.interp(t,mm,x)for t in [1,3,5,10,13,20,50,80]})
    return r,pd.DataFrame(dict(m=mm,lnL=x,cdf=A))


def limits(h):
    global ensemble
    _,a,_=posterior(h)
    ensemble=lambda name:a
    obs=geometry()
    saved=pd.read_csv(HOME/'mass/summary_rotation.csv')
    for row in saved.itertuples():
        result,curve=loglike(obs,gjit=row.gjit,floor=row.floor,outer=row.j,trend=row.trend,nuis=row.nuis,diff=row.diff)
        require(abs(row.m95-result['m95'])<.0001,'velocity mismatch '+row.test)
        if row.test in ['gaia','tenth','third','one','freeK']:
            print(f"{row.test:7s}   conditional 95% ceiling {result['m95']:.2f} Jupiter masses")
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        f.setup(d)
        limits(f.Fold())
