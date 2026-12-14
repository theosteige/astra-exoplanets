"""Return aggregate MAST project/coverage totals. Never request dates, cutouts, fluxes or products."""
from tg_meta import *
import requests,collections
def request(name):
    a,b=STAR[name]
    payload=dict(service='Mast.Caom.Filtered.Position',params=dict(columns='obs_collection,dataproduct_type,instrument_name,t_exptime,proposal_id',filters=[dict(paramName='obs_collection',values=['HST','K2','GALEX','KEPLER','JWST'])],position=f'{a}, {b}, 0.05'),format='json',page=1,pagesize=4000)
    q=requests.get('https://mast.stsci.edu/api/v0/invoke',params=dict(request=json.dumps(payload,separators=(',',':'))),timeout=(6,40))
    q.raise_for_status();r=q.json()
    if r.get('status')!='COMPLETE':raise ValueError((r.get('status'),str(r.get('msg'))[:125]))
    rows=r['data']
    groups=collections.Counter((str(v.get('obs_collection')),str(v.get('instrument_name')),str(v.get('dataproduct_type')))for v in rows)
    data=dict(params=payload,hits=[dict(key=k,n=n)for k,n in groups.items()],response_sha256=hashlib.sha256(q.content).hexdigest(),paging=r.get('paging'))
    (OUT/(name+'_mast.json')).write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(name,len(rows),groups.most_common(9),flush=True)
if __name__=='__main__':
    for name in ['Tee']:
        try:request(name)
        except Exception as e:print(name,type(e).__name__,str(e)[:153],flush=True)
