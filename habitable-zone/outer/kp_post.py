"""Aggregate coverage after the announced KPF L2 archive rollout. No per-observation queries."""
from kp_retry import *
def run():
    authorized(META)
    if (P/'recent.json').exists():raise FileExistsError
    names=[x['targname']for x in read(P/'nights.csv')]
    assert all(re.fullmatch('[a-zA-Z0-9_+ .-]+',k)for k in names)
    assert all(x['targname']not in names or not x['excluded']for x in read(P/'pool.csv'))
    ids=','.join("'"+k+"'"for k in names)
    sql="SELECT targname,count(*) as n,count(distinct date_obs) as nights,max(mjd_obs)-min(mjd_obs) as span FROM koa_kpf WHERE "+COND+" and mjd_obs>=60775 and targname in ("+ids+") GROUP BY targname"
    meta,rows=query(sql,50)
    if not rows:raise ValueError('missing archive aggregate')
    if any(set(row)!={'targname','n','nights','span'}or row['targname']not in names for row in rows):raise ValueError('query fields')
    a=sorted(rows,key=lambda x:-int(x['nights']))
    path=P/'recent.csv';write(path,a)
    jwrite(P/'recent.json',dict(meta,source='https://koa.ipac.caltech.edu/news.html',cut='2025-04-10',extracted=dig(path),sample_count=len(names)))
    print(len(rows),[(v['targname'],v['nights'],round(num(v['span'])))for v in a[:8]])
if __name__=='__main__':run()
