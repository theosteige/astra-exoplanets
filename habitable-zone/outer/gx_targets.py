"""Aggregate static named public imaging groups, never select individual IDs, times or values."""
from gx_pointings import *
def objects():
    z=read(GROUND/'counts.csv.gz');print([r for r in z if r['dp_cat']!='CALIB'],flush=True)
    q="SELECT instrument,object,AVG(ra) AS ra0,AVG(dec) AS dec0,MIN(ra) AS ramin,MIN(dec) AS decmin,MAX(ra) AS ramax,MAX(dec) AS decmax,count(*) AS n FROM dbo.raw WHERE "+where+" AND dp_type='OBJECT' AND ra IS NOT NULL AND dec IS NOT NULL GROUP BY instrument,object HAVING COUNT(*)>=10"
    a=group('objects',q,110000)
    print('objects',len(a),sum(int(z['n'])for z in a),[(z['object'][:30],z['n'])for z in a[:4]],flush=True)
if __name__=='__main__':objects()
