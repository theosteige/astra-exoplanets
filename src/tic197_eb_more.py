"""Confront competing stellar models with data outside the fitted windows.

The extra-eclipse likelihood is computed locally per predicted visit. Its
role is diagnostic, especially for variable eclipse durations whose windows
change. It is not a full likelihood of the complete time series. RV cases
range from single primary to flux-weighted velocity and a free scatter.
"""
from tic197_gaia import rvdata,amplitude,kepler
from tic197_aux import AUX,OUT,sample
from scipy.special import logsumexp,softmax
from pathlib import Path
import pandas as pd,numpy as np,json
E=OUT/'eclipses'
def rv(d,star,branch,mode='all',sigma=1.):
    t,y,r=rvdata(star,mode)
    y=y-np.mean(y)
    flip=branch.startswith(('occult','flip'))
    mult=2 if branch.startswith(('pair','flip')) else 1
    p=mult*d.P.values
    ecc=d.e.values;w=d.w.values
    ph=kepler(t,p[:,None],d.epoch.values[:,None],ecc[:,None],w[:,None])
    cosi=(d.b/d.a).values*(1.+ecc*np.sin(w))/(1.-ecc**2)
    sini=np.sqrt(1.-cosi*cosi)
    k=amplitude(p,d.m1.values,d.m2.values,ecc,sini)
    model=ph*k[:,None]*(-1 if flip else 1)
    frac=d.f.values if not flip else 1.-d.f.values
    reduced=frac-(1.-frac)*d.m1.values/d.m2.values
    # If the velocity were blurred completely the constraint is irrelevant.
    def ratio(Y):
        Y=np.atleast_2d(Y)
        l=[]
        for jit in ([0.] if sigma==0. else np.arange(0.,8.001,.25)):
            v=r*r+jit*jit
            a=1./v
            c=(-.5*(np.log(v).sum()+np.log(a.sum()))-
               (.5*(jit/sigma)**2 if sigma else 0.)-
               (np.log(2.) if sigma and jit in (0.,8.) else 0.))
            q=np.sum(Y*Y*a[None,:],axis=1)-(Y@a)**2/a.sum()
            l.append(c-.5*q)
        return logsumexp(l,axis=0)
    nul=ratio(y)
    out={'K':k,'Kblend':k*reduced,'gain_primary':ratio(y[None,:]-model)-nul,'gain_blend':ratio(y[None,:]-model*reduced[:,None])-nul}
    return pd.DataFrame(out)
def mlog(x):return logsumexp(x)-np.log(len(x))
def quant(x,w):
    j=np.argsort(x);c=np.cumsum(w[j])-.5*w[j]
    return np.interp([.05,.5,.95],c,x[j])
def table():
    rows=[];vel=[]
    for f in sorted(E.glob('*.json')):
        i=json.loads(f.read_text());b=i['branch'];place=i['place']
        two=b.startswith(('pair','flip'))
        base=dict(run=i['seed'],ap=i['sample'],place=place,branch=b,logZ=i['logZ'],se=i['err'])
        for a in (['two']if two else ['images','filtered','sap']):
            if two:
                dr=sample(f,8312007,8192);n=len(dr)
                u=pd.DataFrame(dict(idx=dr.idx.values,legal=True,n=0,full=0,gain=0.,depth=np.nan,visible=True))
            else:
                paths=sorted(AUX.glob(f.stem+'_'+a+'_*.parquet'))
                if not paths:continue
                u=pd.read_parquet(paths[-1]);n=len(u)
                tab=pd.read_parquet(f.with_suffix('.parquet'));dr=tab.iloc[u.idx]
            ok=u.legal.to_numpy()
            u=u[ok].reset_index(drop=True);d=dr[ok].reset_index(drop=True)
            ll=u.gain.values;seen=(u.n>0).values
            w=softmax(ll)
            f0=d.light.to_numpy()
            key=dict(**base,curve=a,n=n,legal=len(u),visible=int(u.visible.sum()),covered=int(seen.sum()),full=int((u.full>0).sum()),
                nbad=int(sum(ll< -5.)),ngood=int(sum(ll>5.)),med_gain=np.median(ll),best_gain=np.max(ll),
                med_ppm=np.nan if two else np.median(u.depth),logmean=mlog(ll),eff=1./(w@w),logmean_clip=mlog(np.minimum(0.,ll)),
                q5=quant(f0,w)[0],light50=quant(f0,w)[1],q95=quant(f0,w)[2],prior50=np.median(f0),
                high=w@(d.e.values>.5),few=w@(f0<.01),small=w@(f0<.0217),faint=w@(f0<.0018))
            rows.append(key)
            if place not in ('directA','directB') or a not in ('images','two'):continue
            for mode,sigma in [('all',0.),('all',1.),('all',3.),('clean',1.)]:
                z=rv(d,place[-1],b,mode,sigma)
                for label in ['primary','blend']:
                    g=z['gain_'+label].values
                    ks=z.K.values if label=='primary'else z.Kblend.values
                    vel.append(dict(**base,mode=mode,jitter=sigma,line=label,n=len(u),medK=np.median(ks),p05=np.quantile(ks,.05),p95=np.quantile(ks,.95),
                        med=np.median(g),nweak=sum(g> -5.),best=max(g),logmean=mlog(g),bothbest=max(g+ll),both=mlog(g+ll)))
    r=pd.DataFrame(rows);z=pd.DataFrame(vel)
    r.to_csv(E/'outside.csv',index=False);z.to_csv(E/'velocities.csv',index=False)
    print(r[r.curve=='images'][['place','branch','run','legal','visible','covered','nbad','med_ppm','med_gain','best_gain','logmean','eff','prior50','light50','high']].round(3).to_string(index=False))
    print(z[(z.jitter==1.)&(z['mode']=='all')][['place','branch','line','medK','nweak','best','logmean','bothbest']].round(2).to_string(index=False))
if __name__=='__main__':table()
