"""TIC 8 original astrometry and DR2 identifiers. Compare immutable IDs as decimal strings."""
from dp_buckets import *
def get_cat():
    a=read(DST/'south.csv');rows=sum([read(DST/f'bucket{j}.csv')for j in range(3)],[])
    h=H/'data/index/local.parquet';c=H.parent/'data/derived/gcns.parquet'
    g=pq.read_table(c,columns='source_id ra dec parallax pmra pmdec name_2mass phot_g_mean_mag ruwe'.split(),use_threads=False)
    assert pa.types.is_int64(g.schema.field('source_id').type)
    source=g['source_id'].to_pylist();assert len(source)==len(set(source))==331312
    by=defaultdict(list)
    for v in source:by[str(int(float(v)))].append(v)
    wanted=set(int(y['source_id']) for y in rows)|{5412250540681250560}
    ids=[k for k,u in enumerate(source)if u in wanted]
    catalog=g.take(pa.array(ids)).to_pylist()
    cols='tic source_id ra16 dec16 ra dec tmag name_2mass pmra pmdec'.split()
    lc=pq.read_table(h,columns=cols,filters=[('source_id','in',sorted(wanted))],use_threads=False).to_pylist()
    m=DST/'gcns.json';f=DST/'gcns.csv';z=DST/'tic_local.csv'
    print('missing',[(x['target_name'],x['gaia_source_id'])for x in a if x['gaia_source_id']not in set(str(int(float(y['source_id'])))for y in lc)])
    if m.exists()or z.exists()or f.exists():raise ValueError('existing')
    write(f,catalog);write(z,lc)
    counts=Counter(len(x)for x in by.values())
    jwrite(m,dict(gcns=dig(c),local=dig(h),total=len(source),buckets=len(by),multiplicities=counts,outputs={p.name:dig(p)for p in (f,z)}))
def tic(ids):
    m=DST/'tic8.json';f=DST/'tic8.csv'
    if m.exists() or f.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('sealed')
    cols='ID GAIA ra dec Tmag pmRA pmDEC TWOMASS disposition duplicate_id'.split()
    data=dict(service='Mast.Catalogs.Filtered.Tic.Rows',params=dict(columns=','.join(cols),filters=[dict(paramName='ID',values=ids)]),format='json',pagesize=80,page=1)
    d,b=get('https://mast.stsci.edu/api/v0/invoke',dict(request=json.dumps(data,separators=(',',':'))),55)
    if d.get('status')==200:
        t=json.loads(b,parse_float=str,parse_int=str);a=t.get('data',[])
        if len(a)==len(ids) and sorted(x['ID']for x in a)==ids and all(set(x)==set(cols)for x in a):
            write(f,a);d.update(output=dig(f),count=len(a))
            print([x for x in a if x['ID']in ('34068865','34068883','391039604')])
        else:print('TIC shape',len(a),list(a[0])if a else t.get('status'))
    print(d.get('status'),d.get('count'))
    jwrite(m,d)
if __name__=='__main__':
    get_cat()
    ids=sorted(x['tic']for x in read(DST/'tic_local.csv'))
    tic(ids)
