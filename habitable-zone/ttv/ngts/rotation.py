"""Reduced-column published variability summary after a timeout. No epoch data."""
from public import *
for tid in (197642547,47955907):
 folder=D/'literature'/str(tid);x=load(folder/'supplement.json');m.P=folder
 ids=','.join(r['source_id']for r in x['cone'])
 q=f'SELECT TOP 500 source_id FROM gaiadr4.vari_rotation_modulation WHERE source_id IN ({ids})'
 b=m.fetch('rotation_keys.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),cap=100000)
 print(tid,None if not b else b[:200],flush=True)
