"""Control stars only. No target time series is read by this program."""
from pathlib import Path
from functools import partial
import numpy as np
import pandas as pd
from epic211_archive import TOP,R,sha,put,emit
W=TOP/'wise211'
OUT=R/'infrared'
P=[W/'data/l1b_controls_all_epochs_blind.parquet',W/'results/blind_l1b_controls_loo.csv',
   TOP/'ultra211/results/ucd_contrasts_mass_age.csv',OUT/'CONTROL.md',Path(__file__).resolve()]
def pairs():
    h=pd.read_csv(P[1]).set_index('source_id')
    assert len(h)==37 and h.index.is_unique and 660995883467817472 not in h.index
    d=pd.read_parquet(P[0])
    assert not d.source_id.eq(660995883467817472).any()
    u=d[(d.l1b_catalog=='neowiser_p1bs_psd')&d.source_id.isin(h.index)&
        (d.qual_frame>0)&(d.qi_fact>=.9)&(d.saa_sep>=5.)&(d.nb==1)&
        d.moon_masked.astype(str).str.startswith('00')&d.cc_flags.astype(str).str.startswith('00')&
        (d.w1sat.fillna(0)==0)&(d.w2sat.fillna(0)==0)&d.ph_qual.eq('AA')].copy()
    u=u.sort_values(['source_id','mjd']).reset_index(drop=True)
    bands=['w1mpro','w2mpro']
    assert not u.duplicated(['source_id','mjd']).any()
    dw=u[bands]-u.groupby('source_id')[bands].transform('median')
    a=dw.to_numpy()
    assert np.isfinite(a).all()
    common=np.full_like(a,np.nan)
    for idx in u.groupby('mjd').indices.values():
        n=len(idx)
        if n<7:continue
        others=idx[np.where(~np.eye(n,dtype=bool))[1]].reshape(n,n-1)
        common[idx]=np.median(a[others],axis=1)
    u['keep']=np.isfinite(common).all(axis=1)
    f=10**(-.4*np.column_stack((a-common,a)))
    out=[]
    for sid,s in u[u.keep].groupby('source_id'):
        if abs(h.loc[sid,'w1']-11.1)>.8:continue
        t=s.mjd.to_numpy()
        z=f[s.index]
        sep=np.diff(t)*86400.
        for j in np.flatnonzero((sep>=9.)&(sep<=14.)):
            center=t[j:j+2].mean()
            w=np.abs(t-center)
            base=(w>3./24.)&(w<=2.)
            if base.sum()<5:continue
            response=z[j:j+2].mean(axis=0)/np.median(z[base],axis=0)
            out.append([sid,h.loc[sid,'w1'],center,int(base.sum()),*response])
    return pd.DataFrame(out,columns=['source_id','w1','mjd','nref','f1','f2','r1','r2'])
def contrasts():
    c=pd.read_csv(P[2])
    x=c[c.mass_msun.between(.060,.140)].copy()
    f=lambda name:1./(1.+10.**(.4*x['d'+name+'_nom']))
    x['optical']=f('Kp')
    for name in ['W1','W2']:x[name]=.001224*f(name)/x.optical
    x['combined']=.7*x.W1+.3*x.W2
    return x.loc[x.optical>=.001224,['age_gyr','mass_msun','optical','W1','W2','combined']]
def run():
    z=pairs();c=contrasts()
    best=c.loc[c.combined.idxmax()]
    n=z.source_id.nunique()
    weight=1./(n*z.groupby('source_id').source_id.transform('size').to_numpy())
    assert np.isclose(weight.sum(),1.)
    frac=lambda b:float(weight@b)
    def median(x):
        j=np.argsort(x,kind='stable')
        return float(x[j][np.searchsorted(np.cumsum(weight[j]),.5)])
    scenarios=[('achromatic',d,d)for d in [0.,.001224,.01,.02,.03,.05,.1]]+[('most_red',best.W1,best.W2)]
    out=[]
    fit=[]
    for test,key,mix in [('joint','f',.70),('no_frame','r',.70),('W1','f',1.),('W2','f',0.)]:
        f=z[[key+'1',key+'2']].to_numpy()*[mix,1-mix]
        dep=1-f.sum(axis=1)
        mid=median(dep)
        mad=1.4826*median(abs(dep-mid))
        assert mad>0.
        fit.append([test,mid,mad,np.sqrt(frac((dep-mid)**2))])
        for label,b1,b2 in scenarios:
            h={'test':test,'injection':label,'w1':b1,'w2':b2,'signal':mix*b1+(1-mix)*b2}
            for direction,name in [(1,'dip'),(-1,'bright')]:
                v=1.-f@(1-direction*np.array([b1,b2]))
                h[name]=frac(direction*(v-mid)>3*mad)
                h[name+'_median']=median(direction*(v-mid))
            out.append(h)
    power=pd.DataFrame(out)
    ref=power[power.test=='joint'].set_index('signal')
    null=ref.loc[0.]
    red=ref[ref.injection=='most_red'].iloc[0]
    flags=dict(nstars=n>=10,npairs=len(z)>=100,
               null=max(null.dip,null.bright)<.02,
               recovered=min(red.dip,red.bright)>=.80)
    info=dict(nstars=n,npairs=len(z),nfeasible=len(c),gates={k:bool(v)for k,v in flags.items()},
              allow_separate_test=bool(all(flags.values())),largest=best.to_dict(),
              inputs={str(p.relative_to(TOP)):sha(p)for p in P},outputs={})
    for tag,frame in [('controls',z),('contrasts',c),('recovery',power),
                      ('precision',pd.DataFrame(fit,columns=['test','median','mad_sigma','rms']))]:
        path=OUT/(tag+'.csv')
        put(path,frame.to_csv(index=False,float_format='%.13g').encode())
        info['outputs'][path.name]=sha(path)
    put(OUT/'feasibility.json',emit(info))
    print(n,len(z),flags,fit[0],flush=True)
    print(ref[['dip','bright']].round(4).to_string())
if __name__=='__main__':
    assert __debug__
    run()
