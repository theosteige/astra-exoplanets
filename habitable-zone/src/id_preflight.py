"""Metadata-only abstract-index queries by aliases, without time-series data."""
import datetime,json,hashlib,sys,time,requests
from pathlib import Path
import xml.etree.ElementTree as et
R=Path(__file__).resolve().parents[1]/'provenance'/'abstracts'
def perform(label,ids):
    R.mkdir(parents=True,exist_ok=True)
    where=R/f'{label}.json'
    if where.exists():return json.loads(where.read_bytes())
    q=' OR '.join('all:"'+s+'"'for s in ids)
    out=dict(query=q,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),count=None)
    try:
        r=requests.get('https://export.arxiv.org/api/query',params={'search_query':q,'start':0,'max_results':18},timeout=25)
        out.update(url=r.url,status=r.status_code,sha256=hashlib.sha256(r.content).hexdigest())
        r.raise_for_status()
        x=et.fromstring(r.content)
        out.update(count=int(x.find('{*}totalResults').text),papers=[{'url':v.find('{*}id').text,'title':' '.join(v.find('{*}title').text.split())}for v in x.findall('{*}entry')])
    except Exception as e:out.update(error=type(e).__name__)
    where.write_text(json.dumps(out,indent=1)+'\n');print(label,out['count'],out.get('status'),flush=True)
    return out
def batch(v):
    for item in v:
        label,*ids=item.split(',')
        assert label.replace('_','').isalnum()
        r=perform(label,ids)
        if r['count']is None:break
        time.sleep(4.)
if __name__=='__main__':batch(sys.argv[1:])
