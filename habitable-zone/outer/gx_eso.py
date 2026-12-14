"""Inventory released raw imaging telescopes and instrument names under ESO."""
from gx_ground import *
def telescope():
    select="instrument,telescope"
    raw=group('raw_ssots',"SELECT "+select+",count(*) AS n FROM dbo.raw WHERE release_date<'2026-12-13' AND (instrument LIKE 'SPECULOOS%' OR instrument LIKE 'TRAPPIST%' OR telescope LIKE '%SPECULOOS%' OR telescope LIKE '%TRAPPIST%' OR telescope LIKE '%GANYMEDE%' OR instrument LIKE 'GANYMEDE%') GROUP BY "+select)
    print('raw archive',len(raw),raw[:8],flush=True)
if __name__=='__main__':telescope()
