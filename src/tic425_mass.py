"""Conditional mass sensitivity of sparse nonprecision Doppler data.

The direct-host approximation assumes a single moving spectrum. The
two-night velocity difference uses explicit extra floors. A flat positive
mass convention is provided for sensitivity only, with *no* claim of a
mass measurement. Also show likelihood ratios, with and without a linear
RV trend. Never combine these results as independent odds with validation.
"""
from tic425_joint import ensemble,JT,T,HOME,R
from tic197_gaia import amplitude,kepler
from astropy.constants import M_jup,M_sun
from scipy.special import logsumexp
from scipy.integrate import cumulative_trapezoid
import pandas as pd,numpy as np,sys
F=HOME/'mass';F.mkdir(exist_ok=True)
JM=float((M_jup/M_sun).value)
def data():
    x=pd.read_csv(R/f'bright/external/rv_gaia_{T}.csv')
    g=x[x.valid&np.isfinite(x.bjd_tdb+x.rv+x.rv_error)&(x.rv_error>0.)].copy()
    c=pd.read_csv(HOME/'chiron/epochs.csv')
    r=pd.read_csv(HOME/'chiron/orderboot.csv')
    return g,c,float(r.delta.median()),float(r.delta.std())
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
def run(tag):
    h=geometry(tag);w,k,m,t,y,s=h
    print('CHIRON diff (km/s)',y[-1],s[-1],'K(Jupiter)',np.median(k,axis=1),'times',t[-1],flush=True)
    print('dv/K',np.percentile(w[:,:,-1],[1,50,99],axis=1))
    trials={'gaia':dict(floor=1.e5,gjit=0.,nuis=0.),'gaia06':dict(floor=1.e5,gjit=.6),'tenth':{},
        'third':dict(floor=.3),'one':dict(floor=1.),'telluric':dict(diff=.070),'negative':dict(diff=-.070),
        'strong':dict(floor=.3,nuis=.1,gjit=.5),'slow':dict(floor=.3,trend=.2),
        'drift':dict(floor=.3,trend=1.e3),'freeK':dict(floor=.3,trend=1.e3,nuis=10.),
        'other1':dict(floor=.1,outer=1),'other2':dict(floor=.1,outer=2)}
    rows=[];dfs=[]
    for label,opts in trials.items():
        r,df=loglike(h,**opts)
        rows.append(dict(tag=tag,test=label,**r));dfs.append(df.assign(test=label))
    a=pd.DataFrame(rows);a.to_csv(F/f'summary_{tag}.csv',index=False)
    pd.concat(dfs).to_csv(F/f'grid_{tag}.csv',index=False)
    print(a[['tag','test','k0','sk','m95','m99','ll5','ll13','ll80']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    for t in sys.argv[1:]:run(t)
