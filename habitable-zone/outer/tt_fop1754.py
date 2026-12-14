"""Aggregate instrument labels only from public ExoFOP metadata. Keep dates and measurements sealed."""
from tt_roster import *
from datetime import datetime,timezone
import requests,re
T='332477926';META=V/'metadata';META.mkdir(exist_ok=True)
def fetch():
    src=next(r for r in json.load(gzip.open(V/'fop_final.json.gz'))if r['tic']==T)
    q=requests.get(src['url'],timeout=(8,55));q.raise_for_status();raw=q.content;d=q.json()
    info=dict(source=src['url'],sha256=hashlib.sha256(raw).hexdigest(),first_sha256=src['raw_sha256'],utc=datetime.now(timezone.utc).isoformat())
    return info,d
if __name__=='__main__':
    info,d=fetch();schema={}
    for k,v in d.items():
        if isinstance(v,list)and len(v)and isinstance(v[0],dict):
            schema[k]=dict(n=len(v),keys=list(v[0]))
    (META/'fop_keys.json').write_text(json.dumps(dict(**info,schema=schema),sort_keys=True,indent=2)+'\n')
    print(info['sha256']==info['first_sha256'],{k:v['n']for k,v in schema.items()})
    for k in schema:
        if any(n in k for n in ['spec','phot','files','time','imag','info','follow']):print(k,schema[k]['keys'][:28])
