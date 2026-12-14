"""Estimate useful signal levels with an empirical K2SFF noise reference."""
from pathlib import Path
import numpy as np
import pandas as pd
from acquire import D
from nearby_catalog import pin
from audit_superstamps import OUT
from neighbors_superstamps import assigned
from rank_k2 import bounds


def rank():
    z=assigned()
    g=pd.read_csv(OUT/'neighbors.csv',dtype={'source_id':str})
    i=pd.read_csv('findings/singlefold/inventory.csv')
    m=pd.read_csv(D/'stellar.csv',usecols=['epic','GAIAmag'])
    ref=i.merge(m,on='epic').dropna(subset=['GAIAmag'])
    items=[]
    for r in z.itertuples():
        sep=np.hypot((g.ra-r.ra)*np.cos(np.radians(r.dec)),g.dec-r.dec)*3600.
        own=g.source_id==r.Gaia
        assert own.sum()==1 and sep[own].iloc[0]<.005
        dist=sep[~own].to_numpy()
        flux=10.**(-.4*(g.phot_g_mean_mag[~own].to_numpy()-r.g))
        nearest=dist.min(initial=32.4)
        far=sum(flux[dist<15.]);near=sum(flux[dist<8.])
        mk=r.Kmag+5.*np.log10(r.plx)-10.
        R=1.9515-.3520*mk+.01680*mk**2
        M=10**sum(c*(mk-7.5)**j for j,c in enumerate([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]))
        T=r.Teff if np.isfinite(r.Teff)else r.teff
        L=R**2*(T/5772.)**4
        hz=[365.256*(L/v)**.75/M**.5 for v in bounds(T)]
        n=ref.iloc[np.argsort(np.abs(ref.GAIAmag-r.g))[:45]]
        sigma=n.sigma_sff.median()
        lower=n.sigma_sff.quantile(.25)
        horizon=125. if r.c16 and r.c18 else 74.
        hold=79. if r.c16 else 50.
        central=1.815*R*(hz[1]/M)**(1./3.)
        # Fixed reduction profile. Duty, chord length and shape loss enter as
        # an approximate fractional reduction in usable transit information.
        depth1=1.e6/(109.076*R)**2
        score=depth1/(sigma*(1.+near))*np.sqrt(.52*horizon/hz[1]*central/.49)
        test=score*np.sqrt(hold/horizon)
        basic=(r.Gaia==r.GAIA and r.ruwe<1.30 and r.plx/r.err>8. and 4.8<=mk<=10.0 and
               .085<R<=.57 and .08<M<=.64 and 2550<=T<3900 and 0.<L<.085 and hz[0]<45 and
               nearest>5. and near<.20 and far<.65)
        items.append(dict(epic=r.epic,tid=r.tid,Gaia=r.Gaia,ra=r.ra,dec=r.dec,field=r.field,
            c5=r.c5,psf5=r.psf_file,c16=r.c16,c18=r.c18,teff=T,radius=R,mass=M,lum=L,
            G=r.g,MK=mk,prv=hz[0],prg=hz[1],pem=hz[3],nearest=nearest,flux8=near,flux15=far,
            sigma25=lower,sigma50=sigma,referenceG=n.GAIAmag.median(),SNR1=score,SNR1test=test,
            SNR16=score*1.6**2,SNR25=score*2.5**2,SNR25test=test*2.5**2,
            quality=basic,projected=basic and score*6.25>=6. and test*6.25>=3.5))
    return pd.DataFrame(items).sort_values(['projected','SNR1'],ascending=False,na_position='last')


if __name__=='__main__':
    m=rank()
    print(m.groupby('field')[['quality','projected']].sum())
    print(m[m.quality]['epic tid field c5 c16 c18 G MK radius prv nearest flux8 flux15 SNR16 SNR25 SNR25test'.split()].head(18).round(3).to_string(index=False))
    pin(OUT/'sensitivity.csv',m.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode())
