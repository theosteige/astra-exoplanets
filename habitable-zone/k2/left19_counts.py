"""Count rates, Gaia color and sky metadata on the 31 already released C12 visits only."""
import io,json,gzip,sys
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from left19_data import authorize,source,access,ARCH,FOLD,RUN
from block19_catalog import emit,pin
from acquire import sha
from nearby_catalog import guard
from triplet_guards import AGES,pack
OUT=FOLD/'challenge'
PARENT='3df73aa8aca8d48accf908b291dadfefc7976c7705b2b44f3cf227d811ac1307'
SIGN='cf5ed3ea94317836619987cb8c04f6b326223ae38ec1b6e1ed2d25eadb655c99'
def permitted():
    authorize(PARENT)
    b=(FOLD/'sha256.json').read_bytes()
    assert sha(b)==SIGN
    for k,h in json.loads(b).items():assert sha(Path(k).read_bytes())==h
    v=pd.read_csv(RUN/'static.csv');z=pd.read_csv(RUN/'sample.csv')
    y=v[v.epic.isin(z.epic)&v.train.eq(12)].copy()
    assert len(y)==31 and y.test.eq(19).all()
    assert set((e,12)for e in y.epic)=={k for k in source()if k[1]==12}
    return y

def raw(e):
    d,m=access(e,12,'PDC',False)
    assert m['epic']==e and m['campaign']==12 and m['registration']==PARENT
    return d,m

def rates():
    rows=[]
    for w in permitted().itertuples():
        e=w.epic
        d,m=raw(e)
        data=gzip.decompress((ARCH/f'{e}_12_PDC.gz').read_bytes())
        assert sha(data)==m['sha256']
        with fits.open(io.BytesIO(data),memmap=False)as f:
            p=f[0].header;h=f[1].header
            assert p['KEPLERID']==e and p['CAMPAIGN']==12
            g=(d['SAP_QUALITY']==0)&np.isfinite(d['SAP_FLUX'])&(d['SAP_FLUX']>0.)
            a,b=np.nanmedian(d['SAP_FLUX'][g]),np.nanmedian(d['PDCSAP_FLUX'][g])
            f0=h.get('FLFRCSAP',np.nan)
            c0=h.get('CROWDSAP',np.nan)
            rec=dict(epic=e,tid=w.tid,channel=p['CHANNEL'],file_Kp=p.get('KEPMAG',np.nan),catalog_Kp=w.mag,
              G=w.G,tm=w.tm,color=w.color,CROWDSAP=c0,FLFRCSAP=f0,n_raw=g.sum(),
              med_sap=a,med_pdc=b,target_rate=a*c0/f0,flux13=w.flux13,nearest=w.nearest)
            rows.append(rec)
    x=pd.DataFrame(rows)
    for t in ('med_sap','med_pdc','target_rate'):
        x[t+'_mag']=-2.5*np.log10(x[t])
    return x

def calibrate(x):
    out=[]
    for w in x.itertuples():
        # Exclude this star from every zeropoint and color fit.
        y=x[x.epic.ne(w.epic)&x.flux13.lt(.1)].dropna(subset=['target_rate_mag','G','color','catalog_Kp']).copy()
        y['color_delta']=abs(y.color-w.color)
        group=y.nsmallest(6,'color_delta')
        for t in ('med_sap','med_pdc','target_rate'):
            col=t+'_mag';rate_mag=getattr(w,col)
            for tag,d in [('all',y),('red6',group)]:
                main=d[d.color.between(1.7,4.7)&d.G.between(10.,18.)].copy()
                # Robust target-rate versus apparent magnitude and color fits.
                for ref in ('catalog_Kp','G','tm'):
                    offset=main[ref]-main[col]
                    zp=offset.median();observed=rate_mag+zp
                    intercept=np.empty(3);intercept.fill(np.nan)
                    if len(main)>=4:
                        z=main.color.to_numpy();v=offset.to_numpy()
                        dx=z[:,None]-z[None,:];dy=v[:,None]-v[None,:]
                        ids=np.abs(dx)>.05
                        k=np.nanmedian(dy[ids]/dx[ids])
                        b=np.nanmedian(v-k*z)
                        s=1.4826*np.nanmedian(np.abs(v-k*z-b))
                        intercept=(b,k,s)
                    b,k,s=intercept
                    target=getattr(w,ref)
                    out.append(dict(epic=w.epic,field=tag,rate=t,ref=ref,actual=target,
                      n=len(main),lo=main.color.min(),hi=main.color.max(),extrapolate=not main.color.min()<=w.color<=main.color.max(),
                      zp=zp,mad=1.4826*(offset-zp).abs().median(),pred_mag=observed,delta_mag=observed-target,
                      light_fraction=10.**(-.4*(observed-target)),B=b,K=k,scatter=s,
                      color_pred=rate_mag+b+k*w.color,color_delta=rate_mag+b+k*w.color-target))
    return pd.DataFrame(out)

if __name__=='__main__':
    x=rates();o=calibrate(x)
    emit(OUT/'rates.csv',x);emit(OUT/'photometric_scale.csv',o)
    print(x.sort_values('color',ascending=False).head(7).round(4).to_string(index=False))
    print(o[o.epic.eq(246404954)&o.rate.eq('target_rate')].round(4).to_string(index=False))
