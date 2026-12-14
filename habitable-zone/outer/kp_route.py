"""Repeat a signed calibration-only form and classify public link shapes, without following them."""
from kp_form import *
import inspect
from urllib.parse import parse_qsl,unquote
LISTCODE='0adc11b81e1143ce5666964881ebf0f5b2d8b6b2abc34a6740f0512fae654f9f'
def public_form(s,k):
    info=dict(utc=now(),koaid=k,form=PUBLIC)
    a=s.get(PUBLIC,timeout=(8,25))
    info.update(status_form=a.status_code)
    if a.status_code!=200:raise ValueError('public form')
    soup=BeautifulSoup(a.content,'html.parser')
    form=soup.find('form',attrs={'name':'search'})
    dest=urljoin(PUBLIC,form.get('action'))
    if dest!=SITE+'/cgi-bin/bgServices/nph-bgExec' or not soup.find('input',attrs={'name':'koaid'}):raise ValueError('public form changed')
    opts={i['name']:i.get('value','')for i in soup.find_all('input',attrs={'type':'hidden'})if i.get('name')in ('bgApp','ie')}
    opts.update(instrument_kp='kpf',mode_kp1='green',mode_kp2='red',mode_kp3='ca_hk',filetype='science',
              spt_obj='spatial',resolver='ned',single_multiple='single',koaid=k,radunits='arcsec',proginst='All',wavelengthunits='angstroms')
    info['action']=dest
    with s.post(dest,files={key:(None,val)for key,val in opts.items()},timeout=(10,80),allow_redirects=False,stream=True)as resp:
        info.update(status=resp.status_code,ctype=resp.headers.get('Content-Type',''))
        if resp.status_code!=200 or 'html'not in info['ctype'].lower():raise ValueError('search unavailable')
        b=resp.raw.read(4_000_000,decode_content=True)
    tab=BeautifulSoup(b,'html.parser');text=tab.get_text(' ',strip=True)
    found=sorted(set(re.findall(r'KP\.\d{8}\.\d{5}\.\d\d\.fits',text)))
    if found!=[k]or 'access denied'in text.lower() or 'public'not in text.lower():raise ValueError('search scope')
    info.update(response_sha=sha(b),nbytes=len(b),matched=found)
    return info,tab
def calibrated(tab):
    return [a for a in tab.find_all('a')if a.get_text(' ',strip=True).lower()in ['calibrated','science ready','lev2','level 2']]
def shape(x,k):
    val=unquote(x)
    obj=urlparse(val)
    flags=['kpf','lev2','lev1','level','calibrated','fits','view','list','preview','download','science','_l2','_l1','header','koaapi','filehand']
    return dict(scheme=obj.scheme,official=obj.netloc in ('','koa.ipac.caltech.edu'),
        routes=sorted(set(re.findall(r'/cgi-bin/[a-zA-Z0-9_-]+/[a-zA-Z0-9_-]+',val))),
        keys=sorted(set(a for a,v in parse_qsl(obj.query)if re.fullmatch('[a-zA-Z_0-9]{1,30}',a))),
        function=list(re.findall(r'(?:javascript:)?([a-zA-Z_][a-zA-Z_0-9]{0,30})\(',val))[:5],
        flags=[f for f in flags if f in val.lower()],exact=k in val,stem=k[:-5]in val)
def parse(tab,k):
    link=calibrated(tab)
    return [{key:shape(v,k)for key,v in a.attrs.items()if key=='href'or key.startswith('on')}for a in link]
def run():
    ids=authorize(LISTCODE)
    f=P/'forms/shape.json';assert not f.exists()
    for j,k in enumerate(ids):
        old=json.loads((P/f'forms/{j}.json').read_bytes())
        if old['matched']!=[k]or old['products']!=['calibrated']or old['status']!=200:raise ValueError('earlier result')
    with requests.Session()as s:
        k=ids[0];d,tab=public_form(s,k)
    d.update(listing=LISTCODE,links=parse(tab,k))
    jwrite(f,d);print(d['links'])
if __name__=='__main__':run()
