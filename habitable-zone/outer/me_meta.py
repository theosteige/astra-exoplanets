"""MEarth public file indexes and target metadata only. No light curve or FITS reads."""
from pathlib import Path
import re,requests,json,gzip,datetime,hashlib,urllib.parse
M=Path('mearth');ROOT='https://lweb.cfa.harvard.edu/MEarth/'
def sha(b):return hashlib.sha256(b).hexdigest()
def get(n,path):
    loc=M/(n+'.gz');doc=M/(n+'.json')
    if loc.exists():return gzip.decompress(loc.read_bytes())
    url=urllib.parse.urljoin(ROOT,path);r=requests.get(url,timeout=(12,60));r.raise_for_status()
    b=r.content
    rec=dict(url=r.url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),bytes=len(b),sha256=sha(b))
    loc.write_bytes(gzip.compress(b,mtime=0));doc.write_text(json.dumps(rec,indent=2)+'\n')
    return b
def listing(n,path):
    b=get(n,path)
    links=[s for s in re.findall(r'''href=[\'"]([^\'"]+)[\'"]''',b.decode('utf-8','replace'),re.I)if not s.startswith(('?','/','#','..'))]
    return links
def main():
    for label,path in [('root',''),('dr11','DR11/'),('n','DR11/north2011-2022/'),('s','DR11/south2014-2022/')]:
        links=listing(label,path)
        print(label,len(links),links[:10],links[-4:],flush=True)
if __name__=='__main__':main()
