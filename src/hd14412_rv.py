"""Fixed-photometry radial velocity test. Never count two HARPS reductions twice."""
from hd14412_fit import *
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp,ndtr
from scipy.stats import norm
from tic197_gaia import amplitude
from astropy.constants import M_earth,M_sun
K1=float(amplitude(origin(0).p,.84,(M_earth/M_sun).value)*1000.)
def readrv(tag):
    x=pd.read_parquet(R/'rv_search'/f'{tag}.parquet')
    return x[x.tic==T].sort_values('t').copy()
def residualize(x,y,err,jitter):
    ww=1./np.hypot(jitter,err)
    w=x*ww[:,None]
    q,r=np.linalg.qr(w,mode='reduced')
    keep=abs(np.diag(r))>1e-10
    q=q[:,keep]
    A=np.eye(len(q))-q@q.T
    P=A*ww[:,None]*ww
    return P,-.5*y@P@y+np.log(ww).sum()-np.log(abs(np.diag(r)[keep])).sum()
def calc(d,cols=(),clock=None,phases=512):
    d=d.dropna(subset=['t','v','err','ins']+list(cols)).copy()
    z=pd.get_dummies(d.ins,dtype=float).values
    X=np.c_[z,*[(d[c].to_numpy()-np.median(d[c]))/d[c].std()for c in cols]] if cols else z
    Y=d.v.to_numpy()
    y=Y-z@np.linalg.lstsq(z,Y,rcond=None)[0]
    err=d.err.to_numpy()
    t=d.t.to_numpy()
    if clock is None:clock=body(0)
    phi=(t-clock.epoch)*(2.*np.pi/clock.period)
    B=-np.sin(phi);C=np.cos(phi)
    def cost(l):
        H,ll=residualize(X,y,err,np.exp(l))
        return -ll
    jitter=np.exp(minimize_scalar(cost,bounds=(-5,4),method='bounded').x)
    H,ll=residualize(X,y,err,jitter)
    V=np.c_[B,C];info=V.T@H@V;co=V.T@H@y
    pars=np.linalg.solve(info,co)
    s0=1/np.sqrt(info[0,0]);k0=co[0]/info[0,0];kq=np.sqrt(np.diag(np.linalg.inv(info)))
    rnd=np.arange(phases)*2.*np.pi/phases
    a=np.c_[np.cos(rnd),np.sin(rnd)]
    sc=a@co/np.sqrt(np.sum((a@info)*a,axis=1))
    return dict(n=len(t),rms=y.std(),jitter=jitter,K=k0,dK=s0,snr=k0/s0,mass=k0/K1,dm=s0/K1,
                K95=k0+s0*norm.isf(.05*ndtr(k0/s0)),rank=np.mean(sc>=sc[0]-.00001),
                Kfree=pars[0],dKfree=kq[0],quad=pars[1],dquad=kq[1],zfree=np.sqrt(co@pars),span=t.max()-t.min())
def compare(samples_in=None):
    b=[]
    def row(src,key,d,arr):
        for c in arr:
            if not all(k in d and d[k].count()>9 and d[k].std()>0 for k in c):continue
            s=calc(d,c)
            b.append(dict(src=src,series=key,columns=','.join(c)if c else'offset',**s))
    if samples_in is None:
        for name in ('bank_mlc','bank_drs','rv_nights'):
            d=readrv(name)
            row(name,'full',d,[(),('t',),('t','berv'),('t','shk'),('t','shk','berv'),('t','Halpha','CRX','dLW')])
            if name!='rv_nights':
                d['season']=np.floor((d.t-150.)/365.25).astype(int)
                dv=d.assign(ins=d.ins+'_'+d.season.astype(str))
                row(name,'season',dv,[(),('shk',)])
                for season in sorted(d.season.unique()):row(name,'drop'+str(season),d[d.season!=season],[('t',)])
            else:
                for key,v in d.groupby('ins'):row(name,key,v,[(),('t',)])
    else:
        for key,d in samples_in.items():
            row('harada',key,d,[(),('t',),('t','shk')])
    z=pd.DataFrame(b);tag='harada' if samples_in is not None else'harps'
    z.to_csv(HOME/f'rv_{tag}.csv',index=False)
    print('Ms=.84 Kearth',K1)
    print(z[['src','series','columns','n','jitter','K','dK','snr','K95','rank','quad','dquad']].round(3).to_string(index=False))
if __name__=='__main__':compare()
