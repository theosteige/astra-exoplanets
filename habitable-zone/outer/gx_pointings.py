"""Released ESO camera categories and aggregated target coordinates. No single-exposure query."""
from gx_ground import *
where="release_date<'2026-12-13' AND instrument IN ('SPECULOOS1','SPECULOOS2','SPECULOOS3','SPECULOOS4','TRAPPISTS')"
def survey():
    cats=group('counts',"SELECT instrument,dp_cat,dp_type,count(*) AS n FROM dbo.raw WHERE "+where+" GROUP BY instrument,dp_cat,dp_type")
    print('types',len(cats),cats[:8],flush=True)
    if not cats:return
    time.sleep(1.0)
    if not any(x['dp_cat']=='SCIENCE'for x in cats):return
    fields=['instrument','target']
    q="SELECT "+','.join(fields)+",AVG(ra) AS ra0, AVG(dec) AS dec0, MIN(ra) AS ramin, MIN(dec) AS decmin, MAX(ra) AS ramax, MAX(dec) AS decmax, count(*) AS n FROM dbo.raw WHERE "+where+" AND dp_cat='SCIENCE' AND ra IS NOT NULL AND dec IS NOT NULL GROUP BY "+','.join(fields)+" HAVING COUNT(*)>=10"
    a=group('pointings',q,110000)
    print('pointings',len(a),sum(int(z['n'])for z in a), [(z['target'][:30],z['n'])for z in a[:4]],flush=True)
if __name__=='__main__':survey()
