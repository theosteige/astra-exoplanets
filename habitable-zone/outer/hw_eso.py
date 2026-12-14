"""Strict public aggregate ESO night counts. No time series."""
from hw_static import *
from co_query import query
STRICT="obs_release_date IS NOT NULL AND obs_release_date<='2026-12-13'"
FIELDS='instrument_name,obs_collection,target_name'
GROUP="count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec"
def where():
    host,=read(HW/'priority.csv')
    assert host['hd']=='136352'
    return "dataproduct_type='spectrum' AND calib_level>=2 AND instrument_name in ('HARPS','ESPRESSO','NIRPS') AND "+STRICT+" AND 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',%.7f,%.7f,0.0292))"%(num(host['ra16']),num(host['dec16']))
def main():
    f=HW/'eso_counts.csv';m=HW/'eso_counts.json'
    if f.exists()or m.exists()or(HW/'time_lock.json').exists():raise ValueError('sealed')
    sql='SELECT '+FIELDS+','+GROUP+' FROM ivoa.ObsCore WHERE '+where()+' GROUP BY '+FIELDS
    d,r=query(sql,limit=200)
    if r:
        if any(set(x)!=set('instrument_name obs_collection target_name n nights span ra dec'.split())for x in r):raise ValueError('fields')
        write(f,r);d['projected']=dig(f)
        for x in r:print(x['instrument_name'],x['target_name'],x['n'],x['nights'])
    jwrite(m,dict(sql=sql,**d))
if __name__=='__main__':main()
