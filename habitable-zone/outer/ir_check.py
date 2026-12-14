"""Pointed or overlapping observation metadata only. Do not fetch any observation products."""
from pathlib import Path
import json,hashlib,datetime,requests,csv,io,math
I=Path('infr')
EPIC=211904757;TIC=175264879;RA=130.14671;DEC=18.79649
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(b):return hashlib.sha256(b).hexdigest()
def query(site,params,path=None,timeout=65):
    start=now();r=requests.get(site,params=params,headers={'User-Agent':'CoolHostArchiveStudy/1.0'},timeout=(10,timeout))
    if not r.ok:raise IOError((r.status_code,r.text[:180]))
    rec=dict(utc=start,url=r.url,bytes=len(r.content),sha256=sha(r.content))
    if path is not None:
        p=I/path;p.write_bytes(r.content);p.with_suffix(p.suffix+'.meta.json').write_text(json.dumps(rec,indent=2)+'\n')
    return r,rec
def mast(request):
    r,meta=query('https://mast.stsci.edu/api/v0/invoke',dict(request=json.dumps(request,separators=(',',':'))))
    a=r.json()
    if a.get('status')!='COMPLETE':raise ValueError((a.get('status'),str(a.get('msg'))[:180]))
    return a['data'],meta,a.get('paging',{})
def irsa(sql,path=None,limit=50000):
    return query('https://irsa.ipac.caltech.edu/TAP/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=limit,QUERY=sql),path)
def mast_epic():
    req=dict(service='Mast.Caom.Cone',params=dict(ra=RA,dec=DEC,radius=.1),format='json',page=1,pagesize=50000)
    data,meta,paging=mast(req)
    fields='obs_collection obs_id obsid target_name dataproduct_type instrument_name t_min t_max t_exptime s_ra s_dec dataRights proposal_id'.split()
    found=[{k:r.get(k)for k in fields}for r in data if str(r.get('obs_collection')).upper()in ['JWST','SPITZER']]
    print('CAOM',len(data),paging,len(found),{x['obs_collection']for x in data},flush=True)
    doc=dict(query=meta,epic=EPIC,tic=TIC,ra=RA,dec=DEC,radius_deg=.1,returned=len(data),paging=paging,selected=found)
    (I/'epic_mast.json').write_text(json.dumps(doc,indent=2)+'\n')
def inventory():
    sql="SELECT table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%spit%' OR table_name LIKE '%obscore%' OR table_name LIKE 'sha.%'"
    r,m=irsa(sql,'irsa_inventory.csv');print('IRSA',r.text[:530],flush=True)
if __name__=='__main__':
    for fn in (mast_epic,inventory):
        try:fn()
        except Exception as err:print(fn.__name__,type(err).__name__,str(err)[:210],flush=True)
