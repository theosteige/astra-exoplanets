"""Check only available TESS FFI sectors by position, no dates or products."""
from tt_roster import *
import requests
from datetime import datetime,timezone
def run():
    x=next(q for q in read(V/'positions.csv')if q['tic']=='332477926')
    a=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/sector',params={'ra':x['ra'],'dec':x['dec']},timeout=(10,50));a.raise_for_status()
    obj=a.json();data=obj['results']
    keys={int(r['sector'])for r in gzrows(V/'visits.csv.gz')if r['tic']==x['tic']}
    missing=sorted(set(int(r['sector'])for r in data)-keys)
    d=dict(utc=datetime.now(timezone.utc).isoformat(),url=a.url,sha256=hashlib.sha256(a.content).hexdigest(),extra=missing,footprints=data)
    (V/'footprints.json').write_text(json.dumps(d,sort_keys=True,indent=2)+'\n')
    print(len(data),'extra',missing)
if __name__=='__main__':run()
