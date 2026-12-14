"""Partition by prior TESS-only footprint while preserving all K2 and other exclusions."""
from pathlib import Path
import numpy as np,pandas as pd,json
from block19_catalog import emit
from acquire import sha
R=Path('tmp/interlock')
TESS={'survey','hybrid','FFIused','past_nearby','past_other_near','TESSprior','earlier'}
def main():
    dt={'epic':str,'tid':str,'Gaia':str,'train':str,'test':str}
    u=pd.read_csv(R/'guarded.csv',dtype=dt);z=pd.read_csv(R/'guard.csv')
    g=json.loads((R/'inputs.json').read_bytes())['guards']
    base=[k for k in g if k not in ('FFIinitial','peers')]
    assert TESS<=set(base) and len(u)==len(z)==151 and len(g)==131
    assert u.epic.is_unique and not z.peers_duplicate.any() and not u.prior.notna().any()
    keep=[k for k in base if k not in TESS]
    u['protected_nearest']=z[[k+'_arcsec'for k in keep]].min(axis=1)
    u['non_TESS_issues']=['|'.join(k for k in keep if r[k]or r[k+'_duplicate']or r[k+'_arcsec']<max(400.,g[k]['limit'])+pad)
        for pad,r in zip(u['pad'],z.to_dict('records'))]
    u['TESS_only']=['|'.join(sorted(set(str(s).split('|'))&TESS))for s in u.exclusions]
    assert (u.loc[u.prior_tic,'TESS_only'].str.contains('earlier')&u.loc[u.prior_tic,'TESS_only'].str.contains('TESSprior')).all()
    u['admit']=u.non_TESS_issues.eq('')&u.idproof&u.prior.isna()&(u.ntic==1)&(u.epochcheck<2.)&u.alternate_product.notna()
    u['group_admit']=u.admit.groupby(u.component).transform('all')
    u['TESS']='forbidden';u['other_external']='forbidden'
    assert (u.group_admit|~u.group_clear).all()
    u['stratum']=np.select([~u.group_admit,u.group_clear],['excluded','isolated'],default='K2_only_TESS_footprint')
    v=pd.read_csv(R/'directions.csv',dtype=dt)
    y=u[u.primary].merge(v[['epic','r','mass','t','L','prv','prg','pmg','pem','blend','q10','q16','q25','strong16','strong25','teff16','teff25','timed16','timed25','earlier','n','n_power']],on='epic',validate='one_to_one')
    a=u[u.group_admit];b=y[y.group_admit].sort_values(['q16','q25'],ascending=False)
    print('admit',len(a),'science',len(b),'prior_tic',sum(a.prior_tic),'n masks',len(g))
    print(y.groupby('stratum').agg(n=('epic','size'),q10=('q10','sum'),q16=('q16','sum'),q25=('q25','sum'),strong16=('strong16','sum'),teff16=('teff16','sum'),teff25=('teff25','sum'),timed16=('timed16','sum'),timed25=('timed25','sum')).round(4).to_string())
    print(b.groupby(['train','test']).agg(n=('epic','size'),q16=('q16','sum'),q25=('q25','sum')).round(3))
    print('min outside',a.protected_nearest.min(),'non-D',b.earlier.min())
    print('high-power pre filtering',b.head(10)[['epic','tid','r','prv','q16','q25','strong16','n','train','test','TESS_only']].round(4).to_string(index=False))
    for k,data in [('strata',u),('accepted',a),('prospective',b)]:
        file=R/(k+'.csv')
        emit(file,data)
        print(file,sha(file.read_bytes()))
if __name__=='__main__':main()
