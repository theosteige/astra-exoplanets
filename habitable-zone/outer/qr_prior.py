"""Time-only projected identifiers of prior spectroscopy. Do not read velocity columns."""
from qr_viz import *
from nv_guard import vec
from nv_disjoint import project
import pyarrow.parquet as pq
TARGETS=['GJ 3988','GJ 1151','KOBE-1','TOI-5789','Gl 725 A','G 264-012','GJ 536','HD 176986','GJ 3998','Wolf 1069']
def records(path,fields):
    return pq.read_table(path,columns=fields.split(),use_threads=False).to_pylist()
def guard():
    if (Q/'time_lock.json').is_file():raise FileExistsError
    target={r['host']:r for r in read(Q/'hosts.csv')if r['host']in TARGETS}
    assert len(target)==len(TARGETS) and not any(x['k2']for x in target.values())
    xyz=np.array([vec(num(target[k]['ra']),num(target[k]['dec']))for k in TARGETS])
    rows=[];counts=[]
    def emit(k,source,inst,epoch):
        d=num(epoch)
        if not np.isfinite(d)or not 2440000<d<2462000:return
        rows.append(dict(host=k,source=source,instrument=inst,bjd_proxy=round(d,9)))
    def bypos(path,aa,dd,cols,source):
        z=records(path,aa+' '+dd+' '+cols)
        v=vec(np.array([num(x[aa])for x in z]),np.array([num(x[dd])for x in z]))
        pairs=[]
        for i,anchor in enumerate(xyz):
            for j in np.flatnonzero(v@anchor>np.cos(300/206265.)):pairs.append((TARGETS[i],z[j]))
        counts.append(dict(archive=source,fields=aa+' '+dd+' '+cols,n=len(z),matches=len(pairs)))
        return pairs
    dr=Path('../rv_neon/data')
    car={x['carmenes_id']:k for k,x in bypos(dr/'carmenes_catalog_hz.parquet','ra','dec','carmenes_id','CARMENES DR1')}
    for x in records(dr/'carmenes_rvs.parquet','object bjd'):
        if x['object']in car:emit(car[x['object']],'neon','CARMENES',x['bjd'])
    dj=Path('../rv_coord/data')
    had={x['Target']:k for k,x in bypos(dj/'hades_stellar_params.parquet','ra','dec','Target','HADES')}
    for x in records(dj/'hades_bjd_meta_only.parquet','Target BJD'):
        if x['Target']in had:emit(had[x['Target']],'coord-HADES','HARPS-N',2400000.+x['BJD'])
    for src,inst in [('eso_p3_harps_post2017_meta','HARPS'),('eso_p3_espresso_meta','ESPRESSO')]:
        for k,x in bypos(dj/(src+'.parquet'),'s_ra','s_dec','t_min','ESO-inventory-'+inst):
            # Conservatively remove all potentially touched southern exposure nights.
            emit(k,'ESO-inventory',inst,num(x['t_min'])+2400000.5)
    for path in sorted(Path('../rv_south/catalog').glob('eso_p3*meta.parquet')):
        inst='NIRPS'if 'nirps'in path.name else 'HARPS'
        for k,x in bypos(path,'s_ra','s_dec','t_min','south-inventory-'+inst):
            emit(k,'southern-inventory',inst,num(x['t_min'])+2400000.5)
    d=H/'data/rv'
    for k,x in bypos(d/'harps.parquet','tel_targ_alpha','tel_targ_delta','drs_bjd mjd_obs','HARPS'):
        t=num(x['drs_bjd']);emit(k,'previous','HARPS',t if t>2440000 else num(x['mjd_obs'])+2400000.5)
    for k,x in bypos(d/'rvbank2/table4.parquet','RAJ2000','DEJ2000','BJD','HARPS-bank'):emit(k,'previous-bank','HARPS',x['BJD'])
    cps={x['CPS']:k for k,x in bypos(d/'cls2.parquet','_RA','_DE','CPS','CLS')}
    for x in records(d/'cls6.parquet','CPS BJD'):
        if x['CPS']in cps:emit(cps[x['CPS']],'CLS','HIRES',x['BJD'])
    for p in sorted(Path('../rv_infrared/data').rglob('*725*.csv')):
        for r in project(p,['drsobjn','bjd']):emit('Gl 725 A','infrared-725AB','SPIRou',r['bjd'])
    for x in read(D/'parts.csv'):
        if x['host']in target:raise ValueError('overlap with NV')
    write(Q/'historical.csv.gz',rows);write(Q/'historical_sources.csv',counts)
    print([(k,len(set((x['instrument'],int(x['bjd_proxy']))for x in rows if x['host']==k)))for k in TARGETS])
if __name__=='__main__':guard()
