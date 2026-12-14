"""Static NASA and TESS-index joins for cool confirmed planet hosts. No epoch data."""
from nv_roster import hz
from nv_base import *
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
Y=Path('innerhosts')
def static():
    Y.mkdir(exist_ok=True)
    if (Y/'allocation.json').exists():raise ValueError('sealed')
    base='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    cols='pl_name,hostname,hd_name,hip_name,tic_id,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_tmag,st_teff,st_rad,st_mass,st_rotp,st_age,pl_orbper,pl_orbpererr1,pl_rade,pl_bmasse,sy_pnum,discoverymethod,rv_flag,tran_flag,ttv_flag,pl_refname'
    query='SELECT '+cols+' FROM ps WHERE default_flag=1 AND st_teff BETWEEN 2600 AND 4700 AND st_rad<=0.85 AND pl_orbper IS NOT NULL AND tic_id IS NOT NULL'
    q=Y/'primary.csv.gz';f=Y/'primary.json'
    if not f.exists():
        d,b=get(base,dict(query=query,format='csv'),60)
        if d.get('status')==200 and b.startswith(b'pl_name,hostname'):
            q.write_bytes(gzip.compress(b,mtime=0));d['static']=dig(q)
        jwrite(f,d)
    print('NASA',json.loads(f.read_bytes()).get('status'),q.stat().st_size if q.exists()else 0)
def join():
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if (Y/'allocation.json').exists():raise ValueError('sealed')
    f=Y/'primary.csv.gz'
    if not f.is_file()or dig(f)!=json.loads((Y/'primary.json').read_bytes())['static']:raise ValueError('catalogue')
    t=pd.read_csv(f);t['tic']=t.tic_id.str.replace(r'^TIC\s+','',regex=True).astype(int)
    t=t[(t.pl_orbper>0)&(t.tic>0)&(t.st_mass>.075)&(t.st_rad>=.085)].copy()
    a=t.sort_values('pl_orbper').drop_duplicates('tic').copy()
    edges=np.array([hz(r.st_rad,r.st_mass,r.st_teff)for r in a.itertuples()])
    for j,key in enumerate(['pin','prg','pmg','pout']):a[key]=edges[:,j]
    a['periods']=a.tic.map(t.groupby('tic').pl_orbper.apply(lambda v:' '.join(map(str,sorted(v)))))
    a['has_transit']=a.tic.isin(t[t.tran_flag==1].tic)
    a['inner']=a.pl_orbper<a.pin
    a['other_inner']=a.pl_orbper<a.prg
    a=a[a.other_inner&(a.pin<125.)].copy()
    print('planet hosts',len(t),t.tic.nunique(),'potential inner',len(a),'transiting',a.has_transit.sum())
    entries=[]
    for p in sorted((H/'data/index').glob('s????.parquet')):
        entries.extend(pq.read_table(p,columns=['tic','sector','release'],filters=[('tic','in',list(a.tic))],use_threads=False).to_pylist())
    s=pd.DataFrame(entries).drop_duplicates()
    if s.duplicated(['tic','sector']).any():raise ValueError('release conflict')
    a['sectors']=a.tic.map(s.groupby('tic').sector.apply(lambda v:' '.join(map(str,sorted(v)))))
    a['n']=a.tic.map(s.groupby('tic').size()).fillna(0).astype(int)
    groups=['target_list.csv','late/stars.csv','kbridge/eligible.csv','mearth/stars.csv.gz','cheops/tess.csv','mt/stars.csv','giant/visits.csv','community/stars.csv','ttv/stars.csv','tx/stars.csv','latecool/roles.csv','ultrafaint/roster.csv','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../astra-exoplanets/habitable-zone/revisit/allocation.csv.gz','../ttv/ffi_footprint.csv','../ttv/ridge/roster.csv','../astra-exoplanets/habitable-zone/frontier/stars.csv.gz']
    veto=defaultdict(list);stats=[]
    for k in groups+['prior-cohorts']:
        path=Path(k)if k!='prior-cohorts'else H/'results/search_cohorts.csv'
        tt=pd.read_csv(path,usecols=['tic']);both=set(a.tic)&set(pd.to_numeric(tt.tic,errors='coerce').dropna().astype(int))
        for tic in both:veto[tic].append(k)
        stats.append(dict(group=k,rows=len(tt),hash=dig(path),overlap=len(both)))
    a['direct']=a.tic.map(lambda tic:'|'.join(veto[tic]));a=a.sort_values(['n','sy_tmag'],ascending=[False,True])
    write(Y/'inputs.csv',stats);write(Y/'sectors.csv.gz',s.to_dict('records'));write(Y/'hosts.csv.gz',a.to_dict('records'))
    q=a[(a.direct=='')&(a.n>=3)]
    print(len(q),'nominal untapped, with inner',sum(q.inner),'transiting',sum(q.has_transit))
    print(q[['hostname','tic','n','sy_tmag','st_rad','pl_orbper','pin','prg']].round(3).head(36).to_string(index=False))
if __name__=='__main__':static();join()
