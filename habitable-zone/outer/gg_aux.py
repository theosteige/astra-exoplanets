"""Late positions and aggregate counts in HARPS-N pre-existing locks. No observation times."""
from gg_prior import *
from gp_dates import GUARDS
def run():
    q=U/'late.json'
    if (U/'time_lock.json').exists()or q.exists():raise ValueError('locked')
    params=Path('../ttv/innerguard/pairs.csv')
    if dig(params)!='d9699424d777e04f59e701b555c0568e00198295cab0410b290e7600ffa52e8b':raise ValueError('Kepler guard change')
    cols=['KIC','ra','dec']
    g=pc.read_csv(params,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={x:pa.string()for x in cols})).to_pylist()
    star,=read(U/'stars.csv')
    sep=min(float(angle(star,num(x['ra']),num(x['dec']),ep))for x in g for ep in (1991.,2000.,2016.,2026.,2028.))
    if sep<=400. or len(g)!=35:raise ValueError('late positions')
    prior=[]
    for tag,table,key,t,n,label_n in [('prongC2_harpn_temporal_lock','dace_harpn_meta','target_catname','split_mjd',2896,16),('prongD_hades_lock','hades_bjd_meta_only','Target','split_bjd',3431,32)]:
        rel='rv_coord/locks/'+tag+'.json';src=R/rel
        if dig(src)!=GUARDS[rel]:raise ValueError('role')
        rows=json.loads(src.read_bytes())['stars']
        labels={x[key]:x[t]for x in rows}
        file='rv_coord/data/'+table+'.parquet'
        col=pq.read_table(R/file,columns=[key],filters=[(key,'in',sorted(labels))],use_threads=False)[key].to_pylist()
        if len(col)!=n or len(labels)!=label_n or set(labels)!=set(col)or 'GJ649'in labels:raise ValueError('prior labels')
        prior.append(dict(registry=rel,sha=dig(src),key=key,limits=labels,t=t,n=n,table=file,counts=dict(Counter(col))))
    jwrite(q,dict(utc=now(),innerguard=dict(source=str(params),sha=dig(params),fields=cols,n=len(g),minimum=sep),other_HN=prior))
    print('late',sep,[(r['n'],len(r['limits']))for r in prior])
if __name__=='__main__':run()
