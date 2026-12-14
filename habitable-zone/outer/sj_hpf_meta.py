"""Inspect bibliographic landing pages only for supplemental HPF product locations. No data requests."""
from nv_base import *
from html.parser import HTMLParser
from urllib.parse import urljoin
B=Path('spjoint/ancillary');D='10.3847/2041-8213/abe2b2'
class Links(HTMLParser):
    def __init__(self):
        super().__init__();self.paths=[]
    def handle_starttag(self,tag,attrs):
        if tag!='a':return
        u=dict(attrs).get('href','')
        if re.search(r'fig.?1.*data|f1data|supplement|\.txt$|\.mrt$|data1\.',u,re.I):self.paths.append(u)
def run():
    B.mkdir(exist_ok=True)
    for n,u in [('journal','https://iopscience.iop.org/article/'+D),('crossref','https://api.crossref.org/works/'+D)]:
        f=B/(n+'.json')
        if f.exists():continue
        response=requests.get(u,timeout=(8,30),allow_redirects=False,headers={'User-Agent':'CoolHostArchiveStudy/1.0','Accept':'text/html'if n=='journal'else'application/json'})
        m=dict(url=u,status=response.status_code,utc=now(),media=response.headers.get('content-type'),sha256=sha(response.content),bytes=len(response.content),links=[])
        if response.status_code==200 and n=='journal'and 'html'in m['media']:
            parser=Links();parser.feed(response.text);m['links']=[urljoin(u,k)for k in sorted(set(parser.paths)) if '?'not in k]
        if response.status_code==200 and n=='crossref'and 'json'in m['media']:
            data=response.json()['message'];m['links']=[r.get('URL','')for r in data.get('link',[]) if '?'not in r.get('URL','')];m['relations']=data.get('relation',{})
        jwrite(f,m);print(n,m['status'],m['media'],m['links'][:4],flush=True)
        if response.status_code==429:break
if __name__=='__main__':run()
