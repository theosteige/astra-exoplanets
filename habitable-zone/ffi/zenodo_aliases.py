"""Additional public metadata check. Run separately from the signed photometric forecasts."""
import hashlib,json,datetime,time,sys,gzip,requests
from pathlib import Path
D=Path('extra_bibliography');D.mkdir(exist_ok=True)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def probe(tic,aliases):
    q=' OR '.join(f'"{x}"'for x in aliases)
    out=[]
    for name,url,params in [
       ('zenodo','https://zenodo.org/api/records',dict(q=q,size=25)),
       ('datacite','https://api.datacite.org/dois',{'query':'('+q+') AND prefix:10.5281','page[size]':50})]:
        key=f'{tic}-{name}';meta=D/(key+'.json');path=D/(key+'.json.gz')
        if meta.exists()and 'error'not in json.load(open(meta)):
            doc=json.load(open(meta));assert hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest()==doc['sha256']
            print(key,'prior',doc['count'],flush=True);continue
        doc=dict(utc=utc(),tic=tic,terms=aliases)
        try:
            r=requests.get(url,params=params,headers={'User-Agent':'TemperateTransitResearch/1.0 public catalogue verification'},timeout=(7,25))
            doc.update(url=r.url,http=r.status_code,sha256=hashlib.sha256(r.content).hexdigest())
            path.write_bytes(gzip.compress(r.content,3,mtime=0));r.raise_for_status()
            d=r.json()
            if name=='zenodo':
                count=d['hits']['total'];hits=[(str(x['id']),x['metadata']['title'])for x in d['hits']['hits']]
            else:
                count=d['meta']['total'];hits=[(x['id'],x['attributes']['titles'][0]['title'])for x in d['data']]
            doc.update(count=count,hits=hits)
            print(key,count,str(hits[:3])[:340],flush=True)
        except Exception as e:
            doc['error']=repr(e)[:260];print(key,'ERROR',doc['error'][:100],flush=True)
        meta.write_text(json.dumps(doc,indent=1)+'\n')
        time.sleep(.7)
if __name__=='__main__':
    probe('control247458708',['EPIC 247458708'])
    for tic in sys.argv[1:]or['394506255','388077738','402847809']:
        terms=json.loads(Path(f'priority/{tic}/scan.json').read_text())['terms'][:3]
        terms.extend(['TIC '+tic,'J'+terms[2]])
        if tic=='394506255':terms+=['SCR J1322-7254']
        probe(tic,terms)
