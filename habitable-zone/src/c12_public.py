"""C12 bibliographic and counts-only checks. Never query a test time or flux."""
from pathlib import Path
import csv,io,sys,json,time,hashlib,sqlite3
import pandas as pd,requests
from urllib.parse import urlencode
from public_records import stamp
from select_stars import IDX
import astro_bibliography as ab
TOP=Path(__file__).resolve().parents[1]
BASE=TOP/'reports/epic245940514/priority'
BASE.mkdir(exist_ok=True,parents=True)
TIC=49710644
aliases=['245940514','49710644','23283383-1112007','2436606380916952704','7411569']
def put(name,obj):
    dest=BASE/name
    if not dest.exists():dest.write_text(json.dumps(obj,indent=2)+'\n')
def bib():
    b=sqlite3.connect('file:'+str(ab.INDEX)+'?mode=ro',uri=True)
    b.row_factory=sqlite3.Row
    files=[dict(x) for x in b.execute('select * from provenance order by file')]
    r={x:[dict(a) for a in b.execute('select distinct bib.identifier, name, day from hits join bib using(identifier) where hash=? order by day,bib.identifier',(ab.digest(x),))] for x in aliases+['211359660','11773022','245940514']}
    print('papers',sum(x['n']for x in files),'hits',{k:len(v)for k,v in r.items()})
    ev=pd.read_parquet(IDX/'events.parquet',columns=['tic'])
    n=int((ev.tic==TIC).sum())
    print('SPOC',len(ev),n)
    put('paper_counts.json',dict(utc=stamp(),source=ab.PROJECT,revision=ab.REV,papers=sum(x['n']for x in files),papers_with_text=sum(x['ntext']for x in files),ep=sum(x['np']for x in files),results=r,controls=['211359660','11773022'],SPOC_TCE_index=dict(rows=len(ev),TIC=TIC,matching=n,fields=['tic']),limits='Static exact ID match. Only the TIC column of the local SPOC archive index was queried. An empty result cannot establish completeness.'))
def fetch(url):
    p=dict(url=url,utc=stamp())
    try:
        r=requests.get(url,timeout=22);raw=r.content
        p.update(http=r.status_code,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
        if r.status_code==200:return p,raw
        if r.headers.get('Retry-After'):p['retry_after']=r.headers.get('Retry-After')
    except Exception as e:p['error']=str(e)[:250]
    return p,b''
def catalog():
    for table,fields in [('k2pandc','epic_hostname,pl_name,disposition,ra,dec'),('pscomppars','hostname,pl_name,ra,dec'),('toi','tid,toi,ra,dec')]:
        name=table+'_cone.json'
        if (BASE/name).is_file():continue
        sql=f"select {fields} from {table} where 1=contains(point('ICRS',ra,dec),circle('ICRS',352.141504758303,-11.200972982244,.10))"
        p,raw=fetch('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query=sql,format='csv')))
        lines=raw.decode(errors='replace').splitlines()
        p['ok']=bool(lines) and lines[0].lower().replace('"','').strip()==fields
        if p['ok']:p['rows']=list(csv.DictReader(lines))
        elif lines:p['query_error']=lines[0][:120]
        put(name,p);print(table,p.get('http'),p['ok'],len(p.get('rows',[])))
        time.sleep(.4)
def preprints():
    from xml.etree import ElementTree as ET
    # Test operational status on a positive control. Respect all throttles.
    for label,terms in [('control',['K2-18 b']),('target',['EPIC 245940514','EPIC245940514','TIC 49710644','J23283383-1112007','2436606380916952704','APASS 7411569'])]:
        p,raw=fetch('https://export.arxiv.org/api/query?'+urlencode(dict(search_query=' OR '.join('all:"'+k+'"' for k in terms),start=0,max_results=5)))
        try:
            x=ET.fromstring(raw)
            p.update(count=int(x.find('{*}totalResults').text),records=[v.find('{*}id').text for v in x.findall('{*}entry')])
        except Exception:p['count']=None
        put('api_'+label+'.json',p)
        print(label,p['count'],p.get('http'))
        if p['count'] is None or label=='control' and not p['count']:break
        if label=='control':time.sleep(4.)
def square():
    name='toi_box.json'
    if (BASE/name).is_file():return
    sql='select tid,toi,ra,dec from toi where ra between 352.03 and 352.25 and dec between -11.31 and -11.09'
    p,raw=fetch('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query=sql,format='csv')))
    tab=raw.decode().splitlines()
    if raw and tab[0].strip()=='tid,toi,ra,dec':
        p.update(ok=True,rows=list(csv.DictReader(tab)))
    else:p.update(ok=False)
    print('TOI box',p['ok'],len(p.get('rows',[])))
    put(name,p)
if __name__=='__main__':
    for m in sys.argv[1:]:globals()[m]()

