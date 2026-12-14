"""Archive's public More Search Options form. Exact three calibration KOAIDs. No downloads."""
from kp_retry import *
from bs4 import BeautifulSoup
from urllib.parse import urljoin,urlparse
SITE='https://koa.ipac.caltech.edu'
PUBLIC=SITE+'/cgi-bin/KOA/nph-KOAlogin?more'
def authorize(code):
    f=P/'listing_lock.json'
    if dig(f)!=code:raise ValueError('listing lock')
    d=json.loads(f.read_bytes())
    for k,h in d['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('modified input '+k)
    host=authorized(META)[0];assert host['label']=='52711'and host['role']=='calibration'
    x=listings(host,read(P/'dates/k00.csv.gz'));ids=[y['koaid']for y in x]
    if ids!=d['koaid']or len(ids)!=3:raise ValueError('calibration only')
    return ids
def submit(k):
    info=dict(utc=now(),koaid=k,form=PUBLIC)
    with requests.Session()as s:
        a=s.get(PUBLIC,timeout=(8,25))
        info.update(status_form=a.status_code)
        if a.status_code!=200:return info
        soup=BeautifulSoup(a.content,'html.parser')
        form=soup.find('form',attrs={'name':'search'})
        dest=urljoin(PUBLIC,form.get('action'))
        if dest!=SITE+'/cgi-bin/bgServices/nph-bgExec' or not soup.find('input',attrs={'name':'koaid'}):raise ValueError('public form changed')
        opts={i['name']:i.get('value','')for i in soup.find_all('input',attrs={'type':'hidden'})if i.get('name')in ('bgApp','ie')}
        opts.update(instrument_kp='kpf',mode_kp1='green',mode_kp2='red',mode_kp3='ca_hk',filetype='science',
              spt_obj='spatial',resolver='ned',single_multiple='single',koaid=k,radunits='arcsec',proginst='All',wavelengthunits='angstroms')
        info['action']=dest
        # No package creation, preview, script download, credential or email address.
        with s.post(dest,files={key:(None,val)for key,val in opts.items()},timeout=(10,80),allow_redirects=False,stream=True)as resp:
            info.update(status=resp.status_code,ctype=resp.headers.get('Content-Type',''))
            if resp.status_code!=200 or 'html'not in info['ctype'].lower():return info
            b=resp.raw.read(4_000_000,decode_content=True)
            tab=BeautifulSoup(b,'html.parser')
            text=tab.get_text(' ',strip=True)
            found=sorted(set(re.findall(r'KP\.\d{8}\.\d{5}\.\d\d\.fits',text)))
            if set(found)-{k}:raise ValueError('result scope')
            info.update(response_sha=sha(b),nbytes=len(b),matched=found,header=(tab.title.get_text(strip=True)if tab.title else '')[:100])
            info['flags']={key:len(re.findall(key,text,flags=re.I))for key in ('error','no data','no matches','processing','wait','access denied','lev2','science ready','level 2','public','calibrated')}
            # Anchor labels only. URLs can contain a transient query reference. Never follow a file link.
            info['products']=sorted({x.get_text(' ',strip=True)[:70]for x in tab.find_all('a')if re.search('lev[12]|Science Ready|reduced|calibrated',x.get_text(' ',strip=True),re.I)})
    return info
def run(code):
    ids=authorize(code);out=P/'forms';out.mkdir(exist_ok=True)
    for j,k in enumerate(ids):
        f=out/(str(j)+'.json')
        if f.is_file():x=json.loads(f.read_bytes())
        else:
            try:x=submit(k)
            except requests.RequestException as e:x=dict(koaid=k,utc=now(),error=type(e).__name__)
            jwrite(f,x)
        print(j,x.get('status'),x.get('header'),x.get('flags'),x.get('products'),x.get('error'),flush=True)
        if x.get('status')!=200 or not x.get('matched')or x.get('flags',{}).get('access denied'):break
        time.sleep(2.1)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
