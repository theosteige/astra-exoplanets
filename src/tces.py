"""Canonical public SPOC threshold-crossing events for independent novelty and ephemeris checks."""
from sector import *
def run():
    files=sorted((D/'tce').glob('*.gz'))
    tabs=[]
    cols='tceid ticid tce_plnt_num sectors lastUpdate tce_period tce_period_err tce_time0bt tce_time0bt_err tce_duration tce_depth tce_depth_err tce_num_transits tce_model_snr tce_prad tce_sradius tce_slogg tce_steff tce_max_mult_ev tce_max_sngle_ev tce_bin_oedp_stat tce_impact tce_dicco_msky tce_dicco_msky_err tce_ditco_msky tce_ditco_msky_err tce_albedo tce_ptemp tce_full_conv tcet_period tcet_time0bt'.split()
    for name in files:
        r=pd.read_csv(name,comment='#',usecols=lambda k:k in cols)
        r['table']=name.name
        r['begin'],r['end']=[int(n) for n in re.findall(r'-s(\d{4})',name.name)]
        tabs.append(r)
    v=pd.concat(tabs,ignore_index=True)
    v=v.rename(columns={'ticid':'tic'})
    v.columns=[c.replace('tce_','') for c in v.columns]
    v.to_parquet(D/'events.parquet',index=False)
    print('events',len(v),'directions',v.tic.nunique(),len(files),'tables')
    print('multisector',v[v.begin.ne(v.end)]['table'].nunique(),'spans',v[v.begin.ne(v.end)]['end'].unique())
    print(v[['period','time0bt','depth','duration','model_snr','max_mult_ev','dicco_msky','prad','sradius','slogg']].quantile([0,.1,.5,.9,1.]).round(3).to_string())
    t=pd.read_csv('results/known.csv')
    new=v[~v.tic.isin(t.tic)]
    u=new[(new.period>0.35)&(new.period<50)&(new.duration>.4)&(new.depth>30)&(new.depth<3000)&(new.model_snr>7)&(new.num_transits>=2)&(new.prad<6)&(new.slogg>4)]
    print('new unclassified threshold events',len(u),u.tic.nunique(),'stars, two or more',np.sum(u.tic.value_counts()>=2))
    u.to_csv('results/events_unmatched.csv',index=False)
if __name__=='__main__':run()
