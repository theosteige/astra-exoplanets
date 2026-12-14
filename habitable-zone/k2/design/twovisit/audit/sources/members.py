"""Two role strata, no access to TESS under either one."""
from pathlib import Path
import numpy as np,pandas as pd,json
from singlefold_catalog import guard,table
from acquire import sha
from block19_catalog import emit
P=Path('tmp/twovisit')
S={212006149,212095962,211725796}
def run():
    dt={'epic':str,'tid':str,'Gaia':str,'train':str,'test':str}
    u=pd.read_csv(P/'guarded.csv',dtype=dt)
    z=pd.read_csv(P/'guard.csv')
    guards=json.loads((P/'inputs.json').read_bytes())['guards']
    base=[k for k in guards if k not in ('FFIinitial','peers')]
    assert u.group_clear.sum()==12 and len(u)==len(z)==22
    ids=set(str(e)for e in S)
    for i,r in u.iterrows():
        allowed=[]
        if int(r.center)==212006149:allowed=['FFIused']
        if int(r.center)in (212095962,211725796):allowed=['survey','hybrid','past_nearby']
        if allowed:assert set(r.exclusions.split('|'))==set(allowed)
        n=[k for k in base if k not in allowed]
        near=min(z.loc[i,k+'_arcsec']for k in n)
        ok=not any(z.loc[i,k+'_duplicate']or z.loc[i,k] or z.loc[i,k+'_arcsec']<max(400.,guards[k]['limit'])+r['pad'] for k in n)
        u.loc[i,'nominal_external']=near
        u.loc[i,'stratum']='K2_only_prior_TESS'if allowed else 'isolated'
        u.loc[i,'admit']=bool(ok and r.idproof and not r.prior_tic and pd.isna(r.prior)and pd.notna(r.alternate_product)and r.ntic==1 and r.epochcheck<2.)
    u.admit=u.admit.astype(bool)
    u['group_admit']=u.admit.groupby(u.component).transform('all')
    assert (u.group_admit==(u.group_clear|u.center.isin(S))).all()
    src=Path('../ttv/remnant/field_guard.csv')
    b=table(src);keys=(None,None,'GaiaDR3','ra16','dec16')
    for k in 'ra16 dec16 pmra pmdec'.split():b[k]=pd.to_numeric(b[k],errors='coerce')
    test=[]
    for k in (-17.5,-16.,0.,1.5,5.,11.,13.):
        a=b.copy()
        a.ra16+=k*b.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(b.dec16)))
        a.dec16+=k*b.pmdec.fillna(0.)/3.6e6
        test.append(a)
    d,_,v=guard(u.copy(),pd.concat(test,ignore_index=True),keys,400.,(-1.5,0.,16.,17.5,23.,27.,29.))
    assert not v.any()
    u['remnant_near']=d
    u['remnant_sha']=sha(src.read_bytes())
    u['TESS']='forbidden'
    u['other_external']='forbidden'
    a=u[u.group_admit]
    assert len(a)==16
    x=pd.read_csv(P/'directions.csv',dtype=dt)
    y=a[a.primary].merge(x[['epic','r','mass','t','L','prv','prg','pmg','pem','blend','q10','q16','q25','strong16','strong25']],on='epic',validate='one_to_one')
    assert len(y)==11 and y.epic.is_unique
    emit(P/'strata.csv',u);emit(P/'accepted.csv',a);emit(P/'eleven.csv',y)
    print(y.groupby('stratum').agg(n=('epic','size'),min_sep=('nominal_external','min'),q10=('q10','sum'),q16=('q16','sum'),q25=('q25','sum')).round(3))
    print('latest',len(b),min(d),sha((P/'eleven.csv').read_bytes()))
if __name__=='__main__':run()
