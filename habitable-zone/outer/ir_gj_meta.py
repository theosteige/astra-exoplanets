"""GJ 1214 metadata and prior-art lookups only. No photon or velocity records."""
from ir_check import I,query,mast,now,sha
from ir_inventory import read,num,sep
import prior_art,requests,hashlib,io,re,csv,json,collections,gzip
from pathlib import Path
T=467929202
R=I/'gj';R.mkdir(exist_ok=True)
def fop():
    prior_art.root=R;prior_art.check(T,'GJ 1214')
def tap():
    for n,q in [('tables',"SELECT table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE 'J/A+A/563/A21/%'"),('columns',"SELECT table_name,column_name,unit,description FROM TAP_SCHEMA.columns WHERE table_name LIKE 'J/A+A/563/A21/%'")]:
        r,m=query('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',dict(request='doQuery',lang='ADQL',format='csv',query=q),f'gj/vizier_{n}.csv')
        print(n,r.text[:320],flush=True)
def caom():
    a,m,b=mast(dict(service='Mast.Caom.Cone',params=dict(ra=258.8313991,dec=4.9606795,radius=.05),format='json',page=1,pagesize=50000))
    data=[{k:x.get(k)for k in 'obs_collection obs_id obsid target_name dataproduct_type instrument_name t_min t_max t_exptime s_ra s_dec dataRights proposal_id sequence_number'.split()}for x in a]
    p=R/'caom.json.gz';p.write_bytes(gzip.compress(json.dumps(dict(meta=m,paging=b,rows=data),separators=(',',':')).encode(),mtime=0))
    print(b,collections.Counter(x['obs_collection']for x in data),flush=True)
def main():
    for fn in [fop,tap,caom]:
        try:fn()
        except Exception as e:print(fn.__name__,type(e).__name__,str(e)[:210],flush=True)
if __name__=='__main__':main()
