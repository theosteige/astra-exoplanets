"""Local frequency of possible field interlopers by flux, before any eclipse.
This is NOT a background-eclipse probability, a completeness correction, or a
prior for companions bound to either star. Missing colors evaluated separately.
"""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import chi2
from scipy.special import softmax
D=Path('results/tic197591675')
CENTER=(326.819295,-40.56763)
def load():
    v=pd.read_csv('data/gaia/197591675_scene.csv.gz')
    v['sep']=3600.*np.hypot((v.ra-CENTER[0])*np.cos(np.deg2rad(CENTER[1])),v.dec-CENTER[1])
    x=v.phot_bp_mean_mag-v.phot_rp_mean_mag
    # Stassun et al. 2019, TIC-8 color transformation. Approximate at DR4,
    # no correction for reddening is applied here. Missing colors: G-0.6.
    t=v.phot_g_mean_mag+.0324473-.633923*x+.0891337*x*x-.00522555*x**3
    v['trusted']=x.between(-.2,3.5)&t.notna()
    v['t']=np.where(v.trusted,t,v.phot_g_mean_mag-.6)
    v['ratio']=10.**(-.4*(v.t-11.2348))
    return v
def report():
    v=load()
    print('field',len(v),'uncertain',sum(~v.trusted),'missing G',sum(v.phot_g_mean_mag.isna()))
    print(v.nsmallest(5,'sep')[['source_id','sep','phot_g_mean_mag','t','ratio','trusted']].round(4).to_string(index=False))
    # Remove the inner region so that the two target stars do not contribute
    # to the chance-alignment rate. Use smaller subfields for sensitivity.
    rows=[]
    for radius in (.19,.13,.09):
        x=v[v.sep.between(30.,radius*3600.)]
        area=np.pi*((3600.*radius)**2.-30.**2)
        for fl in [.0013,.0018,.0025,.0036,.005,.01,.015,.0217,.03,.05,.10,.20]:
            mag=11.2348-2.5*np.log10(fl)
            n=(x.ratio>=fl).sum()
            upper=chi2.ppf(.975,2*(n+1))/2.
            brack=np.sum(((x.ratio>=fl)&x.trusted)|(~x.trusted))
            for sep in [.5,1.,1.5,2.,3.,5.,8.,10.,15.]:
                scale=np.pi*sep**2/area
                rows.append(dict(field=radius,inner=30.,area=area,light=fl,lim=mag,n=n,nall=len(x),nloose=brack,arcsec=sep,
                    mean=n*scale,poisson=-np.expm1(-n*scale),high95_count=upper*scale,allowmissing=brack*scale))
    r=pd.DataFrame(rows)
    r.to_csv(D/'sky'/'surface_density.csv',index=False)
    print(r[(r.field==.19)&r.arcsec.isin([1.,3.,8.])&r.light.isin([.0018,.01,.0217,.05])][['light','lim','arcsec','n','nloose','mean','high95_count','allowmissing']].round(7).to_string(index=False))
    src=D/'plates'/'sm'
    k=pd.read_csv(src/'finite_injections.csv')
    k=k.assign(s5=k.sig>5,s3=k.sig>3,half=k.rec>.5)
    h=k.groupby(['star','sky','amp','r']).agg(n=('ang','size'),n5=('s5','sum'),n3=('s3','sum'),n50=('half','sum'),rmin=('rec','min'),r50=('rec','median'),rmax=('rec','max'),smin=('sig','min'),smax=('sig','max')).reset_index()
    h.to_csv(src/'angle_summary.csv',index=False)
    print(h[(h.star=='A')&h.sky&(h.amp>.02)].round(3).to_string(index=False))
if __name__=='__main__':report()
