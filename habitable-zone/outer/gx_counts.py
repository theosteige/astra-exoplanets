"""Check status of missing telescope data as aggregate counts only. No closed metadata except counts."""
from gx_pointings import *
def inspect():
    q="SELECT instrument,dp_cat,dp_type,count(*) AS n FROM dbo.raw WHERE instrument IN ('SPECULOOS1','SPECULOOS2','SPECULOOS3','SPECULOOS4','TRAPPISTS') AND dp_cat='SCIENCE' AND release_date IS NULL GROUP BY instrument,dp_cat,dp_type"
    a=group('undated_counts',q)
    print('undated',a[:12],flush=True)
    q="SELECT instrument,dp_cat,dp_type,count(*) AS n FROM dbo.raw WHERE instrument IN ('SPECULOOS1','SPECULOOS2','SPECULOOS3','SPECULOOS4','TRAPPISTS') AND dp_cat='SCIENCE' AND release_date>='2026-12-13' GROUP BY instrument,dp_cat,dp_type"
    time.sleep(1)
    b=group('future_counts',q);print('not released',b[:12],flush=True)
if __name__=='__main__':inspect()
