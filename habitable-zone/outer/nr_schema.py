"""Schema-only documentation, instrument names and static DR4 cross-check."""
from nr_public import *
from co_query import query
from co_safety import columns,project
def schema():
    lock();p=N/'eso_schema.csv';m=N/'eso_schema.json'
    if not p.exists():
        q="SELECT table_name,column_name,datatype,description,unit FROM TAP_SCHEMA.columns WHERE table_name='ivoa.ObsCore'"
        d,a=query(q,1000)
        if not a:print('schema empty',d.get('status'));return
        write(p,a);jwrite(m,dict(d,output=dig(p)))
    print([r['column_name']for r in read(p)if any(x in r['column_name'].lower()for x in ('obs_','data_','instrument','t_min','s_ra','em_','proc','exp'))])
def cross():
    lock()
    f=Path('../rv_neon/data/holdout_dace/J02002+130.parquet')
    ids=['instrument_name'];table=project(f,ids)
    z=Counter(q['instrument_name']for q in table);print(z)
    jwrite(N/'dace.json',dict(utc=now(),location=str(f),projection=ids,categories=dict(z),digest=sha(json.dumps(table,sort_keys=True).encode())))
def dr4():
    lock()
    a=selected()
    col=','.join(read(SP/'public/dr4.csv.gz')[0].keys())
    sql='SELECT '+col+' FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(r['source_id']for r in a)+')'
    x=getstatic('dr4','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',QUERY=sql,FORMAT='csv'))
    out=[]
    for v in x:
        r,=[q for q in a if q['source_id']==v['source_id']]
        sep=dist(sky(v),pos(r,num(v['ref_epoch'])))
        out.append(dict(star=r['target_name'],dr4=r['source_id'],sep=sep,ruwe3=r['ruwe'],ruwe4=v['ruwe'],ipd4=v['ipd_frac_multi_peak'],bad=v['unreliable_astrometry'],plx4=v['parallax'],dpm=np.hypot(num(r['pmra'])-num(v['pmra']),num(r['pmdec'])-num(v['pmdec']))))
    write(N/'astrometry.csv',out);print([(w['star'],w['ruwe4'],w['bad'])for w in out])
if __name__=='__main__':cross();schema();dr4()
