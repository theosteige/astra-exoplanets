"""Extend the locked main search with geometric FFI visits and one-sector stars.

All new products at a particular target and sector have the same allocation.
Selections use target and public catalogue metadata only.
"""
from footprint import project
from select_stars import *
import datetime
HY=OUT/'hybrid'
def load_singles():
    d=pd.read_parquet(IDX/'local.parquet')
    done=pd.read_csv(BASE/'results/search_cohorts.csv')
    master=pd.read_csv(OUT/'stars.csv',dtype={'reserve':str}).fillna({'reserve':''})
    busy=d.tic.isin(done.tic)|d.tic.isin(master.tic)|d.tic.isin(pd.read_csv(Path(__file__).resolve().parents[1]/'outer'/'target_list.csv').tic)
    valid=(d.n==1)&d.rad.between(.084,.553)&d.mk.between(4.5,10.45)&d.color.between(1.66,4.9)&d.mass.between(.075,.65)&(d.ipd_frac_multi_peak<=4)&(d.ruwe<1.44)&(d.gcns_prob>.5)&(d.k_msig_2mass<.12)&(d.wd_prob<.2)&(d.sep<1.8)&(abs(d.phot_g_mean_mag-d.tmag-.45*d.color)<.7)&(d.tmag<16.4)
    skip=d.known|d.eumemic|d.external|d.tschudi|d.transit_hosts|busy|d.source_id.isin(d[busy].source_id)
    sub=d.loc[valid&~skip].sort_values('sep').drop_duplicates('source_id').copy()
    x=calc(sub)
    x['group']='single'
    x['sectors']=x.secmin.astype(str)
    x['reserve']=x.sectors
    x['auto']=x.ntce>0
    x['score']=np.log(np.minimum(x.zs,17.))
    return master,x[list(master.columns)]
def main():
    HY.mkdir(exist_ok=True,parents=True)
    if (HY/'split.json').exists():raise RuntimeError('Existing frozen split. Use a new working directory.')
    a,b=load_singles();print('main',len(a),'single',len(b),flush=True)
    t=pd.concat([a,b],ignore_index=True)
    assert t.tic.is_unique and t.source_id.is_unique
    f=pd.read_csv(OUT/'footprint.csv.gz')
    if (HY/'single_geometry.parquet').exists():
        g=pd.read_parquet(HY/'single_geometry.parquet')
        assert set(g.tic).issubset(set(b.tic))
    else:
        g=project(b)
        g.to_parquet(HY/'single_geometry.parquet',index=False)
    g['overlap']=g.duplicated(['tic','sector'],keep=False)
    g=g.sort_values('edge',ascending=False).drop_duplicates(['tic','sector'])
    g=g.merge(b[['tic','secmin']],on='tic',how='inner')
    g['mode']=np.where(g.sector==g.secmin,'reserved','ffi')
    # Edge buffer avoids most predicted camera overlaps, uncertain pointing and cutout truncation.
    v=pd.concat([f,g],ignore_index=True)[list(f.columns)]
    z=v[(v['mode']=='ffi')&(v.edge>4.)&~v.overlap].sort_values(['tic','sector']).copy()
    live=z.groupby('tic').sector.agg(list).to_dict()
    train=[];test=[]
    for u in t.itertuples():
        ss=live.get(u.tic,[])
        # Preserve both endpoint times whenever feasible in the discovery data.
        # Pair stars with only one new visit reserve that whole FFI epoch for testing.
        allsec=sorted(set(ss)|set(map(int,u.sectors.split())))
        assert len(allsec)==len(ss)+u.n
        ntest=max(1,round(len(ss)*.21)) if u.group=='pair' else (round(len(ss)*.20) if len(ss)>=5 else 0)
        ntest=min(ntest,len(ss))
        if u.group=='control':ntest=len(ss)
        targets=[allsec[round(j*(len(allsec)-1)/(ntest+1))] for j in range(1,ntest+1)]
        av=ss.copy();test_sec=[]
        for goal in targets:
            q=min(av,key=lambda x:abs(x-goal))
            av.remove(q);test_sec.append(q)
        train.append(av);test.append(sorted(test_sec))
    t['ffi_train']=train;t['ffi_test']=test
    t['nf']=t.ffi_train.apply(len);t['nh']=t.ffi_test.apply(len)
    t['ntrain']=t.n-t.reserve.str.split().str.len()+t.nf
    t['ntest']=t.nh+t.reserve.str.split().str.len()
    t=t[(t.nf+t.nh>0)&(t.ntest>0)&((t.ntrain>=2)|((t.ntrain==1)&(t.prv<=15.)))].copy()
    # Prioritize stars with signal margin and more than one new visit.
    t['priority']=np.log(np.minimum(20.,t.zs*np.sqrt(t.ntrain/t.n)))+.28*np.log(np.minimum(8,t.ntrain))+.24*(t.ntrain>=3)+.24*(t.ntest>=2)+.11*(t.ntest>=3)+.08*(t.tmag<13.45)-.1*(t.ruwe>1.2)-.025*t.nf-.15*t.auto-.18*(t.ntrain==1)
    mp=t.set_index('tic').ffi_test.to_dict();z=z[z.tic.isin(mp)].copy()
    z['reserved']=[u.sector in mp[u.tic]for u in z.itertuples()]
    z=z.drop(columns=['overlap','mode'])
    assert not z.duplicated(['tic','sector']).any()
    for name in ['ffi_train','ffi_test']:t[name]=t[name].apply(lambda a:' '.join(map(str,a)))
    t=t.sort_values(['priority','tic'],ascending=[False,True])
    v2=HY/'visits.csv.gz';cat=HY/'stars.csv.gz'
    for w,loc in [(t,cat),(z,v2)]:
        loc.write_bytes(gzip.compress(w.to_csv(index=False,lineterminator='\n').encode(),compresslevel=6,mtime=0))
    rep=t.groupby('group').agg({'tic':'size','nf':'sum','nh':'sum','ntrain':'sum','ntest':'sum'}).T.to_dict()
    for group in ['pair','split','single']:assert rep[group]['tic']>0
    assert (t.ntest>0).all() and (t.ntrain>0).all()
    print(rep,flush=True)
    report=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),counts=rep,files={p.name:sha(p)for p in [cat,v2]},parent_inputs={p.name:sha(p)for p in [OUT/'stars.csv',OUT/'visits.csv.gz',OUT/'sample.lock.json',IDX/'local.parquet']},code={p:sha(Path(__file__).resolve().parent/p) for p in ['hybrid_design.py','footprint.py','select_stars.py']},policy='2-minute sector assignments unchanged. Single-sector sample reserves its only 2-minute visit. The FFI sectors marked reserved are sealed for every reduction of the photons. Require a hashed forecast before test access. Predicted visibility does not guarantee useful data. An earlier TCE spanning an event may spoil independence.')
    (HY/'split.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
