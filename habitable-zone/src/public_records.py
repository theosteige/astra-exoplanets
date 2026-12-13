"""Retrieve public target metadata and bibliographic records, without opening held-out photometry."""
import hashlib,sys,json,re,os,gzip,requests,datetime,io,csv,time
from urllib.parse import urlencode
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
R=Path('refs/records')
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def fetch(p,url,allow=30000000,force=False):
    p=Path(p);m=p.with_suffix(p.suffix+'.meta')
    if not force and p.exists() and m.exists():
        b=gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes()
        if hashlib.sha256(b).hexdigest()!=json.loads(m.read_text())['sha256']:raise IOError('hash mismatch')
        return b
    p.parent.mkdir(exist_ok=True,parents=True)
    try:
        r=requests.get(url,headers={'User-Agent':'TemperateTransitResearch/1.0 public catalogue verification'},timeout=(12,60))
        r.raise_for_status();b=r.content
        if not 0<len(b)<=allow:raise ValueError('invalid size')
        p.write_bytes(gzip.compress(b,3,mtime=0) if p.suffix=='.gz' else b)
        m.write_text(json.dumps(dict(url=r.url,status=r.status_code,time=stamp(),bytes=len(b),sha256=hashlib.sha256(b).hexdigest()),indent=2))
        return b
    except Exception as err:
        print(p,str(err)[:190],flush=True)
def lookup(tic):
    d=R/str(tic)
    u=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}'
    tap='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
    jobs=[('exofop.json',u+'&json'),('exofop.html.gz',u),('toi.csv',tap+urlencode(dict(query=f'select * from toi where tid={tic}',format='csv'))),('ps.csv',tap+urlencode(dict(query=f"select pl_name,hostname,pl_orbper,tic_id,ra,dec from ps where tic_id='TIC {tic}'",format='csv')))]
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(lambda x:fetch(d/x[0],x[1]),jobs))
    if not (d/'exofop.json').exists():return
    a=json.loads((d/'exofop.json').read_bytes());k=a.get('basic_info',{})
    print(tic,k.get('star_names'),[(q,len(a[q]))for q in a if hasattr(a[q],'__len__') and len(a[q])],flush=True)
    files=a.get('files',[])
    if files:
        with (d/'files.csv').open('w')as f:
            wr=csv.DictWriter(f,fieldnames=sorted({k for rec in files for k in rec}));wr.writeheader();wr.writerows(files)
    print(tic,'parameters',[(z.get('per'),z.get('pdate'),z.get('ptag'))for z in a.get('planet_parameters',[])if 'per'in z],flush=True)
    print(tic,'counts',[(p.name,len(p.read_text().splitlines())-1)for p in d.glob('*.csv')])
def arxiv(tic,terms):
    from bs4 import BeautifulSoup
    d=R/str(tic);rows=[]
    for t in terms:
        loc=d/('arxiv_'+re.sub(r'[^A-Za-z0-9-]+','_',t)+'.html.gz')
        u='https://arxiv.org/search/?'+urlencode(dict(query='"'+t+'"',searchtype='all',abstracts='show',order='-announced_date_first',size=50))
        b=fetch(loc,u)
        if b:
            s=BeautifulSoup(b,'html.parser')
            r=s.select("li.arxiv-result")
            status=' '.join(s.get_text(' ',strip=True).split())
            no=any(k in status.lower() for k in ['sorry, your query','no results','did not produce any results','did not return any results','sorry, your search','yielded no results'])
            rows.append(dict(term=t,url=u,first_page_count=len(r) if (r or no) else None,known_empty=no,titles=[' '.join(n.select_one('.title').stripped_strings)for n in r]))
            print('arxiv',tic,t,len(r),no,status[0:85],flush=True)
        else:rows.append(dict(term=t,url=u,error=True))
        time.sleep(3.1)
    (d/'arxiv.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='arxiv':arxiv(sys.argv[2],sys.argv[3:])
    else:
        for t in sys.argv[1:]:lookup(int(t))
