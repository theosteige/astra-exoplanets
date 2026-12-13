"""Retrospective pass over previously analyzed stars. Require untouched external confirmation."""
from select_stars import *
from math import sqrt
from pathlib import Path
def cross():
    d=pd.read_parquet(IDX/'local.parquet')
    priors=pd.read_csv(BASE/'results/search_cohorts.csv')
    d=d.loc[d.tic.isin(priors.tic)&(d.mk.between(4.45,10.35))&d.color.between(1.39,4.9)&(d.mass.between(.075,.85))&~d.known].drop_duplicates('tic')
    d=calc(d)
    print('Retrospective pool',len(d),flush=True)
    q=pd.read_csv(BASE/'results/visits_rank.csv')
    names=['tic','ts','lum','mass','prv','pem','n','td','prg','ruwe','secmax','ntce']
    u=q.merge(d[names],on='tic')
    u['dr']=u.hours/(u.td*(u.period/u.prg)**(1/3))
    u['rp']=np.sqrt(u.pdc_ddep*1.e-6)*109.076*u.rad
    u['S']=u.lum/((u.period/365.256)**(4/3)*u.mass**(2/3))
    u=u.loc[u.period.between(u.prv*.81,u.pem*1.18)&u.dr.between(.32,1.48)&u.rp.between(.2,3.2)]
    u['qual']=np.minimum(u.pdc_lnz,u.step_lnz)+np.minimum(u.sap_lnz,u.pdc_lnz)*.35+np.minimum(u.pdc_ln1,u.step_ln1)*.9-1.7*(u.pdc_nev==2)
    u=u.sort_values('qual',ascending=False)
    print('old screen',u.groupby(['sign','av']).tic.nunique())
    u.to_csv(OUT/'prior_visits.csv',index=False)
    keep='tic period hours tmag rp S dr pdc_nev pdc_lnz pdc_ln1 sap_lnz step_lnz qual tce'.split()
    print(u[(~u.av)&(u.sign==1)].drop_duplicates('tic').head(14)[keep].round(3).to_string(index=False),flush=True)
    m=pd.read_parquet(BASE/'results/main_metrics.parquet')
    print(m.columns.tolist(),flush=True)
    v=m.merge(d[names],on='tic')
    v=v[v.period.between(v.prv*.81,v.pem*1.18)]
    v.to_parquet(OUT/'prior_peaks.parquet',index=False)
    print(len(v),v.tic.nunique(),flush=True)
    print(v[(v.sign==1)&(v.nevt>=3)&(v.dr.between(.41,1.3))&(v.chi<2.3)&(v.z>v.opp)].sort_values('z',ascending=False).drop_duplicates('tic').head(6).round(4).to_string(index=False))
if __name__=='__main__':cross()
