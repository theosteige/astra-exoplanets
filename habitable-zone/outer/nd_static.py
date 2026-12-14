"""Higher-cadence public archive opportunity. No epoch fields or velocity access."""
from nv_base import *
from nv_roster import hz,K
import pyarrow as pa,pyarrow.csv as pc,pyarrow.parquet as pq
from sj_dates import angle
ND=Path('neid4')
BASE=Path('../rv_neid')
BA="Barnard's star";LA='GJ 411';NE='GJ 3929';SF='GJ 3378'
LOOK={BA:(787,325554331,4472832130942575872,'Barnard star|Barnards star|Gl 699|GJ699|Gl699|GJ 699|J17578+046|NAME Barnards star|V2500 Oph|HIP 87937|G 140-24|BD+04 3561a'),
      LA:(497,166646191,762815470562110464,'GJ411|Gl411|Gl 411|HD 95735|HD  95735|HIP 54035|Lalande 21185|J11033+359|TIC 353969903|G 119-52|95735'),
      NE:(704,188589164,1372215976327300480,'GJ3929|Gl3929|G 180-18|J15583+354|TOI-2013'),
      SF:(245,322347050,999747822484300800,'GJ3378|Gl3378|G 192-13|J06011+595')}
def clustermap():
    path=BASE/'catalog/neid_enriched_pool_ge15n.csv'
    keys='cluster_id best_name simbad_neid qobject object_hdr sciobj all_names ra_deg dec_deg n_exp_total n_exp_clean n_nights_clean n_hr_exp n_hr_nights n_he_exp n_he_nights n_hr_seasons hard_block_unspent_rv prior_exact_neid prior_non_neid_rv prior_transit_list is_hard_blocked nearest_block_arcsec nea_hostname'.split()
    v=pc.read_csv(path,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=keys,column_types={k:pa.string()for k in keys})).to_pylist()
    return {int(z['cluster_id']):z for z in v if int(z['cluster_id'])in {v[0]for v in LOOK.values()}}
def starlist():
    dest=ND/'stars.csv';ND.mkdir(exist_ok=True)
    if dest.exists()or (ND/'time_lock.json').exists():raise ValueError('prior')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);loc=H/'data/index/local.parquet'
    clusters=clustermap();nea=read('quiet/defaults.csv.gz');refs=read('quiet/refs.csv.gz')
    m=BASE/'protocol/protocol_and_split_lock.json'
    if dig(m)!='bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6':raise ValueError('NEID')
    pool=json.loads(m.read_bytes());last={x['cluster_id']for key in ('targets','pre_rv_exclusions')for x in pool[key]}
    if last&set(clusters):raise ValueError('older NEID assigned')
    stars=[];audit=[]
    for host,(cid,tic,src,aliases)in LOOK.items():
        sky=pq.read_table(loc,columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak'.split(),filters=[('tic','=',tic),('source_id','=',src)],use_threads=False).to_pylist()
        model=[r for r in nea if r['hostname']==host]
        if len(sky)!=1 or {z['tic_id']for z in model}!={'TIC '+str(tic)}:raise ValueError('ID')
        row=sky[0];q=clusters[cid];n=model[0]
        if q['prior_exact_neid']or q['nea_hostname']!=host:raise ValueError('target')
        y={k:n[k]for k in 'hostname st_mass st_rad st_teff st_rotp sy_dist hd_name hip_name sy_vmag sy_gaiamag'.split()}
        radii=hz(num(y['st_rad']),num(y['st_mass']),num(y['st_teff']));p=np.sqrt(radii[0]*radii[-1])
        y.update(tic=tic,source_id=src,cluster=cid,aliases=aliases,tm=row['name_2mass']or'',target_name=host,ra=row['ra16'],dec=row['dec16'],sy_pmra=row['pmra'],sy_pmdec=row['pmdec'],**{k:v for k,v in row.items()if k not in ('name_2mass','tic','source_id')})
        y.update(pin=radii[0],pgh=radii[1],pmg=radii[2],pout=radii[3],K3=K(3.,p,num(y['st_mass'])),K10=K(10.,p,num(y['st_mass'])),periods=' '.join(z['pl_orbper']for z in model))
        def closest(ra,dec):
            return min((float(angle(y,num(ra),num(dec),t)),t)for t in [1991.25,1997.,2000.,2007.,2011.,2015.5,2016.,2018.,2020.,2021.,2022.,2023.,2024.,2025.,2026.])
        d,t=closest(q['ra_deg'],q['dec_deg']);a,b=closest(n['ra'],n['dec'])
        if not max(d,a)<20.:raise ValueError('position '+str((host,d,a)))
        audit.append(dict(host=host,d_neid=d,anchor_neid=t,d_nea=a,anchor_nea=b,**q))
        print(host,tic,cid,np.round([d,t,a,b,y['pin'],y['pout'],y['K3']],3))
        stars.append(y)
    write(dest,stars);write(ND/'guard_cluster.csv',audit)
    write(ND/'published.csv.gz',[z for z in nea+refs if z['hostname']in LOOK])
if __name__=='__main__':starlist()
