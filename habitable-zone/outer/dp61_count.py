"""61 Vir public static night counts, no product IDs, no times, no velocity values."""
from dp_static import *
from co_query import query
def work():
    p=DP/'eso_counts.csv';m=DP/'eso_static.json'
    if m.exists()or p.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('stop')
    key='instrument_name,obs_collection,target_name'
    columns=key+',count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec'
    where="dataproduct_type='spectrum' AND calib_level>=2 AND obs_release_date IS NOT NULL AND obs_release_date<='2026-12-13' AND 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',199.598,-18.315,0.032))"
    sql='SELECT '+columns+' FROM ivoa.ObsCore WHERE '+where+' GROUP BY '+key
    d,r=query(sql,limit=300)
    if r:
        if any(set(t)!=set('instrument_name obs_collection target_name n nights span ra dec'.split())for t in r):raise ValueError('fields')
        write(p,r);d['summary']=dig(p)
        print('ESO',len(r),[(x['instrument_name'],x['target_name'],x['n'],x['nights'])for x in r])
    jwrite(m,dict(sql=sql,**d))
if __name__=='__main__':work()
