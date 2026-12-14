"""Instrument and product ID intersections with the southern and near-IR experiments."""
from nv_base import *
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
def project(f,subset):
    with f.open()as h:fields=next(h).strip().split(',')
    cols=[x for x in subset if x in fields]
    if not cols:raise ValueError(f.name)
    return pacsv.read_csv(f,convert_options=pacsv.ConvertOptions(include_columns=cols,column_types={x:'string' for x in cols}),read_options=pacsv.ReadOptions(use_threads=False)).to_pylist()
def cadc():
    ref=D/'cadc_ids.csv'
    if not ref.exists():
        q="SELECT DISTINCT o.target_name,p.productID FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID=p.obsID WHERE o.collection='CFHT' AND o.instrument_name='SPIRou' AND p.productID LIKE '%v' AND p.dataRelease <= '2026-12-13' AND o.target_name IN ('TOI4438','TOI-4438','TOI-1452','TOI1452')"
        d,b=get('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),50)
        if d.get('status')!=200 or b'productID'not in b[:90]:raise ValueError('CADC metadata')
        ref.write_bytes(b);jwrite(D/'cadc_ids.json',d)
    x=read(ref);print('CADC product counts',Counter(y['target_name'] for y in x),flush=True)
    return {re.sub('[a-z]$','',y['productID'])for y in x}
def norm(s):return re.sub('[^0-9A-Z]','',str(s).upper())
def run():
    dest=D/'overlap.json'
    if dest.exists():raise FileExistsError
    ids=cadc();records=[];damaged=[];hits=[];seen=set();isets=[]
    rows=read(D/'tables.csv')[:4];claims=json.loads((D/'claims.json').read_bytes())
    aliases={norm(a)for r in rows for a in [r['host'],*claims[r['host']]['host'].split(', ')]if len(norm(a))>4}
    for f in sorted(Path('../rv_infrared/data').rglob('*.csv')):
        q=project(f,['object','drsobjn','uri','t_uri','v_uri'])
        names={r.get('object')or r.get('drsobjn')for r in q}-{None,''}
        labels={norm(x)for x in names}
        obs={x for r in q for x in re.findall(r'(\d{6,9})[tv]\.fits',str(r))};seen.update(obs)
        if not obs:damaged.append(f.name)
        if obs&ids or labels&aliases:hits.append(f.name)
        records.append(dict(project='rv_infrared',file=f.name,n=len(q),unique=len(obs),matched=len(obs&ids),names=sorted(names),sha256_projection=sha(json.dumps(q,sort_keys=True).encode())))
    if damaged:print('unmapped',damaged)
    south={};src=Path('../rv_south')
    for path in sorted((src/'catalog').glob('eso_p3*meta.parquet')):
        q=pq.read_table(path,columns=['dp_id','target_name','s_ra','s_dec'],use_threads=False).to_pylist()
        for x in q:
            south[x['dp_id']]=x
    dist=np.inf;unmapped=0
    for f in sorted((src/'data').rglob('*.csv')):
        q=project(f,['dp_id','instrument'])
        pts=[south[r['dp_id']]for r in q if r['dp_id']in south]
        unmapped+=len(q)-len(pts);instruments=sorted(set(x['instrument']for x in q))
        if not set(instruments)<={'HARPS','NIRPS'}:raise ValueError(instruments)
        if not pts:continue
        ra=np.radians([x['s_ra']for x in pts]);de=np.radians([x['s_dec']for x in pts])
        minimum=min(np.arccos(np.clip(np.sin(de)*np.sin(float(z['dec'])*np.pi/180.)+np.cos(de)*np.cos(float(z['dec'])*np.pi/180.)*np.cos(ra-float(z['ra'])*np.pi/180.),-1.,1.)).min()*206265. for z in rows)
        dist=min(dist,minimum)
        if minimum<300:hits.append(f.name)
        records.append(dict(project='rv_south',file=f.name,n=len(q),matched_positions=len(pts),instruments=instruments,min_arcsec=minimum,sha256_projection=sha(json.dumps(q,sort_keys=True).encode())))
    a=dict(utc=now(),files=records,conflicts=hits,cadc_count=len(ids),prior_cadc=len(seen),cadc_common=sorted(seen&ids),south_min_arcsec=dist,south_unresolved=unmapped,unmapped_infrared=damaged)
    print(len(records),'files',len(seen),'SPIRou IDs',len(seen&ids),'overlap',dist,'arcsec southern minimum',unmapped,'unmapped',hits)
    if not hits and not damaged:jwrite(dest,a)
if __name__=='__main__':run()
