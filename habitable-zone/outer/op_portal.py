"""Only public documentation, no spectra queries or individual observations."""
from nv_base import *
from bs4 import BeautifulSoup
A=Path('ohp');A.mkdir(exist_ok=True)
def page(name,url):
    f=A/(name+'.json')
    if f.exists():return json.loads(f.read_bytes())
    d,b=get(url,timeout=20)
    if d.get('status')==200:
        doc=BeautifulSoup(b,'html.parser');links=[]
        for a in doc.select('a[href]'):
            h=a.get('href','');t=a.get_text(' ',strip=True)
            if not t or '?'in h or 'mailto:'in h or re.search(r'\d{4}[-.]\d{2}|\d{5,}',h+t)or len(t)>140 or len(h)>180:continue
            links.append([t,h])
        forms=[]
        for v in doc.select('form'):
            names=sorted({y.get('name','')for y in v.select('input,select,textarea')})
            if len(names)<=150:forms.append([v.get('method'),v.get('action','').split('?')[0],names])
        d.update(title=doc.title.get_text(' ',strip=True)if doc.title else'',links=links[:90],forms=forms)
    jwrite(f,d);print(name,d.get('status',d.get('error')),d.get('title','')[:80],len(d.get('links',[])),len(d.get('forms',[])),flush=True)
    time.sleep(1.6);return d
def vo():
    f=A/'registry.json'
    if f.exists():return
    sql="SELECT TOP 500 DISTINCT ivoid,res_title,standard_id,access_url FROM rr.resource NATURAL JOIN rr.capability NATURAL JOIN rr.interface WHERE 1=ivo_nocasematch(res_title,'%SOPHIE%') OR 1=ivo_nocasematch(res_title,'%Haute Provence%') OR 1=ivo_nocasematch(access_url,'%obs-hp.fr%')"
    d,b=get('https://dc.g-vo.org/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),45)
    if d.get('status')==200:
        v=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))));out=[r for r in v if 'vizier'not in r['ivoid']and not any(c in r['access_url'].lower()for c in ['token=','key='])]
        d.update(hits=out,count=len(v));print('matches',len(v),len(out))
    jwrite(f,d)
if __name__=='__main__':
    page('portal','https://atlas.obs-hp.fr/sophie/')
    page('guide','https://ohp.osupytheas.fr/sophie-data-products/')
    vo()
