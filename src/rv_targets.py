"""Separate TESS+archival-RV cohort, selected on coverage and catalog only."""
from pathlib import Path
import pandas as pd,numpy as np
R=Path("results")
RV=Path("data/rv")
def make():
    z=pd.read_parquet('data/index/local.parquet')
    h=pd.read_parquet(RV/'harps.parquet')
    h=h[(h.ins_mode=='HAM')&(h.drs_ccf_rvc.notna())&h.drs_dvrms.between(.05,5.)].copy()
    h['night']=h.drs_bjd.astype('int64')
    counts=h.groupby('main_id_simbad').night.nunique()
    c=pd.read_parquet(RV/'cls6.parquet')
    c=c[c.e_RVel.between(.01,5.)].copy();c['night']=c.BJD.astype(int)
    cn=c.groupby('CPS').night.nunique()
    z['new']=~(z.external|z.known|z.eumemic|z.tschudi)
    z=z[(z.sep<1.5)&(z.ruwe<1.45)&(z.wd_prob<.10)&(z.ipd_frac_multi_peak<4)&(z.n>=2)&(z.gcns_prob>.75)&z.mk.between(1.75,10)&z.color.between(.5,4.3)].copy()
    z['hn']=np.where(z.harps_sep<2.5,z.harps_name.map(counts).fillna(0.),0.)
    z['cn']=np.where(z.cls_sep<3.,z.cls_CPS.map(cn).fillna(0.),0.)
    z=z[~z.tic.isin(pd.read_parquet("results/metrics2091.parquet",columns=["tic"]).tic)]
    n=z.hn+z.cn
    z=z[(n>=28)|((z.late96>=1)&(n>=18))].copy()
    z=z.sort_values(['sep','n'],ascending=[True,False]).drop_duplicates('source_id')
    z['rvn']=z.hn+z.cn
    # Stellar mass/radius approximations are used for the search duration grid
    # only. Prefer literature CLS values, then crude solar-scaled dwarfs above
    # Mann's calibrated range. Assign measured priors once a peak is selected.
    for col in ['mass','rad']:
        cls=z['cls_'+col+'_cls']
        z[col]=np.where((z.cn>0)&cls.between(.09,2.25),cls,
          np.where(z.mk>4.5,z[col].clip(.1,.78),
           np.interp(z.mk,[1.75,2.55,3.28,4.,4.5],[1.30,1.15,1.,.815,.676]if col=='mass'else[1.58,1.24,1.,.787,.71])))
    z['score']=np.log(z.rvn)+.35*np.log(z.n)-1.15*np.log(z.rad)+.75*(z.new)+.6*(z.late96>0)-.28*(z.ntce>0)
    z=z.sort_values("score",ascending=False)
    z.to_csv(R/'rv_targets.csv',index=False)
    print(z.groupby(['new',z.ntce>0]).n.agg(['size','sum']))
    print('total',len(z),sum(z.n),'both',sum((z.cn>0)&(z.hn>0)))
    print(z[['tic','hn','cn','n','ntce','tmag','mk','rad','mass']].head(7).to_string(index=False))
if __name__=='__main__':make()
