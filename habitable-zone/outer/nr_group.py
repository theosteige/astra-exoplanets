"""Aggregate public Phase 3 sky coverage for NIRPS, with no product/time rows."""
from nr_counts import *
CRITERIA="instrument_name='NIRPS' AND obs_collection='NIRPS' AND dataproduct_type='spectrum' AND calib_level=2 AND "+STRICT
COL="count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec"
def run():
    q="SELECT target_name,"+COL+",min(s_ra) as rlo,max(s_ra) as rhi,min(s_dec) as dlo,max(s_dec) as dhi FROM ivoa.ObsCore WHERE "+CRITERIA+" GROUP BY target_name"
    a=getgroup('grouped',q)
    if not a:return
    assert sum(int(x['n'])for x in a)==int(read(N/'categories.csv')[0]['n'])
    print('rows',len(a),'at least 30/60/90/120/150 nights',[sum(int(x['nights'])>=n for x in a) for n in (30,60,90,120,150)])
    print([(v['target_name'],v['nights'],round(num(v['span'])))for v in sorted(a,key=lambda r:-int(r['nights']))[:9]])
if __name__=='__main__':run()
