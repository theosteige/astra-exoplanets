import requests,json,gzip,hashlib,datetime
from pathlib import Path
def fetch(name,u,renew=False):
    p=Path('metadata')/name
    p.parent.mkdir(exist_ok=True)
    if p.exists()and not renew:return gzip.decompress(p.read_bytes())
    r=requests.get(u,timeout=(8,35));r.raise_for_status();b=r.content
    p.write_bytes(gzip.compress(b,mtime=0));p.with_suffix('.json').write_text(json.dumps(dict(url=r.url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(b).hexdigest(),size=len(b),http=r.status_code),indent=1)+'\n')
    return b
if __name__=='__main__':
    from bs4 import BeautifulSoup
    dom=BeautifulSoup(fetch('tars.gz','https://archive.stsci.edu/hlsp/tars'),'html.parser')
    lines='\n'.join(y.strip()for y in dom.get_text('\n').splitlines()if y.strip())
    Path('metadata/tars.txt').write_text(lines)
    for a in dom.find_all('a',href=True):
      if 'tars'in a['href']and ('lc'in a['href']or 'hlsp'in a['href']or 's0001'in a['href']):print(a['href'])
    b=fetch('tars_s3.gz','https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=mast/hlsp/tars/&max-keys=3');print(b[:1000])
