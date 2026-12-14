"""Static ESO feasibility, non-truncated producer metadata grouped by label only."""
from yr_counts import *
from co_query import query
SAFE="dataproduct_type='spectrum' AND calib_level>=2 AND instrument_name='NIRPS' AND obs_collection='NIRPS' AND obs_release_date IS NOT NULL AND obs_release_date<='2026-12-13' AND t_min>=59945. AND t_min<60676. AND obs_creator_did IS NOT NULL AND obs_creator_did NOT LIKE '%TRUNCAT%'"
LABELS=['GJ406','TOI-136','TOI-732']
def probe():
    f=YR/'eligible_eso.csv';h=YR/'eligible_eso.json'
    if f.exists() or h.exists()or(YR/'time_lock.json').exists():raise ValueError('sealed')
    tag='target_name,instrument_name,obs_collection'
    q="SELECT "+tag+",count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec FROM ivoa.ObsCore WHERE "+SAFE+" AND target_name IN ("+','.join("'"+k+"'"for k in LABELS)+") GROUP BY "+tag
    r,a=query(q,12)
    if a:write(f,a);r['extracted']=dig(f)
    jwrite(h,dict(r,sql=q))
    print(a)
if __name__=='__main__':probe()
