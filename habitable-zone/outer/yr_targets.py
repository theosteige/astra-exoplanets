"""Catalog-only potential complementary precision studies, including formal exclusions."""
from yr_counts import *
from nv_roster import hz,K
import pyarrow as pa,pyarrow.parquet as pq
SOURCES={
 'GJ 625':('J/A+A/706/A98/tablea1','Gl 625|J16254+543|HIP 80459|GJ625|Gl625'),
 'LHS 3844':('J/A+A/710/A311/rvcrires','TOI-136|TOI 136|LHS3844'),
 'LTT 3780':('J/other/Sci/377.1211/ltt3780r','TOI-732|LP 729-54|J10185-117|LTT3780'),
 'HD 147379':('J/A+A/678/A90/hd147379','Gl 617 A|GJ 617 A|Gl617A|J16167+672S|HIP 79755|HD147379'),
 'TOI-1685':('J/other/Sci/377.1211/toi1685r','PM J04343+4302|J04343+430'),
 'TOI-1468':('J/A+A/666/A155/tableb3','LSPM J0106+1913|J01066+192'),
 'TOI-521':('J/A+A/705/A260/toi521i',''),
 'TOI-2095':('J/A+A/677/A182/tablec1',''),
 'HD 285968':('J/ApJ/801/79/table2','GJ 176|Gl 176|HIP 21932|GJ176|Gl176'),
 'Wolf 359':('J/AJ/166/260/table6','CN Leo|Gl 406|GJ 406|J10564+070|Gl406|GJ406')}
def make():
    a=read('quiet/defaults.csv.gz');ref=read('quiet/refs.csv.gz')
    cat=read(YR/'catalogs.csv')
    products={x['path']:int(x['n'])for x in cat}
    rows=[];meta=[]
    for k,(f,b)in SOURCES.items():
        s=[r for r in a if r['hostname']==k];r=s[0]if s else {}
        par={p:r.get(p,'')for p in 'hostname ra dec sy_pmra sy_pmdec st_mass st_rad st_teff st_rotp sy_dist hd_name hip_name sy_vmag sy_gaiamag'.split()}
        desc='NASA default'
        if k=='Wolf 359':
            w=pq.read_table('../rv_neon/data/carmenes_objects.parquet',columns='carmenes_id name mass radius teff p_rot ra dec'.split(),filters=[('carmenes_id','=','J10564+070')],use_threads=False).to_pylist()
            if len(w)!=1:raise ValueError(k)
            z=w[0];par.update(hostname=k,st_mass=z['mass'],st_rad=z['radius'],st_teff=z['teff'],st_rotp=z['p_rot'])
            tic='365006789';gaia='3864972938605115520';desc='CARMENES catalog'
        else:
            tic=r['tic_id'].split()[-1];gaia=r['gaia_dr3_id'].split()[-1]
        if k in ('HD 285968','HD 147379'):
            v=next(q for q in ref if q['hostname']==k and q['st_rad']and q['st_teff']and q['st_mass']and(k!='HD 147379'or q['st_mass']=='0.580000'))
            par.update({w:v[w]for w in ['st_mass','st_rad','st_teff','st_rotp']})
            desc=v['pl_refname']
        sky=pq.read_table(H/'data/index/local.parquet',columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak'.split(),filters=[('source_id','=',int(gaia)),('tic','=',int(tic))],use_threads=False).to_pylist()
        if len(sky)>1:raise ValueError('duplicate TIC')
        v=sky[0]if sky else {}
        if v:meta.append(v)
        if k=='Wolf 359':par.update(ra=v['ra16'],dec=v['dec16'],sy_pmra=v['pmra'],sy_pmdec=v['pmdec'])
        m=num(par['st_mass']);p=hz(num(par['st_rad']),m,num(par['st_teff']));g=np.sqrt(p[0]*p[3])
        par.update(tic=tic,source_id=gaia,catalog=f,rows=products[f],aliases=b,pin=p[0],pgh=p[1],pmg=p[2],pout=p[3],K3=K(3.,g,m),K10=K(10.,g,m),periods=' '.join(q['pl_orbper']for q in s),
            tm=v.get('name_2mass',k),ra16=v.get('ra16',par['ra']),dec16=v.get('dec16',par['dec']),pmra=v.get('pmra',par['sy_pmra']),pmdec=v.get('pmdec',par['sy_pmdec']),target_name=k,catalog_match=int(bool(v)),parameters=desc)
        rows.append(par)
        print(k,tic,par['catalog_match'],np.round([*p,par['K3']],2))
    write(YR/'stars.csv',rows);write(YR/'tic.csv',meta)
    write(YR/'models.csv.gz',[v for v in a+ref if v['hostname']in SOURCES])
if __name__=='__main__':
    if (YR/'time_lock.json').exists():raise ValueError('locked')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);make()
