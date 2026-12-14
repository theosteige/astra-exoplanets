"""One public calibration-only Lev2 link and its explicitly listed L2 FITS, in memory."""
from kp_product import *
import gzip
from astropy.io import fits
from urllib.parse import parse_qs
PRODUCT='e0601b7572286e7a12ec385150eec2f76415471a4b0127bae54699f54b2ab60f'
K0='KP.20251229.43257.20.fits'
REDUCED='/cgi-bin/KOA/nph-reduced'
LIMIT=32*1024*1024
def identify():
    k=signed_ids(PRODUCT)[2];h=authorized(META)[0]
    assert h['id']=='k00'and h['role']=='calibration'and h['host']=='HD 52711'and k==K0
    assert listings(h,read(P/'dates/k00.csv.gz'))[2]['koaid']==k
    m=json.loads((P/'products/2.json').read_bytes())
    if m['product_lock']!=PRODUCT or m['summary']['matched']!=[k]or 'lev2'not in m['summary']['flags']:raise ValueError('missing calibration link')
    return k
def check(code):
    k=identify()
    f=P/'calibration_lock.json'
    if dig(f)!=code:raise ValueError('digest')
    z=json.loads(f.read_bytes())
    if z['koaid']!=k:raise ValueError('id')
    for u,v in z['files'].items():
        a=Path(u)
        if not a.resolve().is_relative_to(Path.cwd())or dig(a)!=v:raise ValueError('dependency')
    return k
def bounded(s,url,cap):
    with s.get(url,stream=True,timeout=(10,60),allow_redirects=False)as res:
        typ=res.headers.get('Content-Type','').split(';')[0]
        d=dict(status=res.status_code,mime=typ)
        if res.status_code!=200:return d,None
        if int(res.headers.get('Content-Length')or 0)>cap:return dict(d,oversize=True),None
        b=res.raw.read(cap+1,decode_content=True)
        if len(b)>cap:return dict(d,oversize=True),None
        return dict(d,sha256=sha(b),nbytes=len(b)),b
def rowlink(b,k):
    z=parse_table(b,k)
    if 'lev2'not in z['flags']or z['matched']!=[k]:raise ValueError('Lev2 unavailable')
    cells=[' '.join(e.itertext())for e in ET.fromstring(b).iter('cell')]
    valid=set()
    for c in cells:
        for a in BeautifulSoup(unescape(c),'html.parser').find_all('a',href=True):
            u=urljoin(SITE,unescape(a['href']));v=urlparse(u)
            if v.scheme!='https'or v.netloc!='koa.ipac.caltech.edu'or v.path!=REDUCED:continue
            q=parse_qs(v.query,keep_blank_values=True)
            if len(q)==2 and q.get('koaid')==[k]and q.get('instrument')in (['KPF'],['kpf']):valid.add(u)
    if len(valid)!=1:raise ValueError('unmatched Lev2 route')
    return valid.pop()
def l2link(b,base,k):
    if len(b)>1024**2:raise ValueError('non-listing')
    tab=BeautifulSoup(b,'html.parser');txt=tab.get_text(' ',strip=True)
    if re.search(r'access denied|authentication required|not authorized|proprietary data|restricted data|login required',txt,re.I):raise ValueError('not public')
    matches=set();shapes=[]
    desired=k[:-5]+'_L2.fits'
    for a in tab.find_all('a',href=True):
        href=unescape(a['href']);u=urljoin(base,href);v=urlparse(u);q=parse_qs(v.query,keep_blank_values=True)
        if re.search('fits|lev2|_l2|download',href+' '+a.get_text(),re.I):shapes.append(shape(href,k))
        if v.netloc!='koa.ipac.caltech.edu'or v.scheme!='https'or v.fragment or '..'in unquote(u):continue
        if v.path=='/cgi-bin/getKOA/nph-getKOA'and set(q)=={'filehand'}and len(q['filehand'])==1:
            name=q['filehand'][0]
        elif not v.query and not v.path.startswith('/cgi-bin/'):name=unquote(v.path)
        else:continue
        if name.rsplit('/',1)[-1]in (desired,desired+'.gz')and '://'not in name:matches.add(u)
    files=sorted(set(re.findall(r'KP\.\d{8}\.\d{5}\.\d\d_L[12]\.fits(?:\.gz)?',unquote(b.decode('utf8','ignore')))))
    if any(not name.startswith(k[:-5]+'_')for name in files):raise ValueError('cross-target file')
    return dict(names=files,href_shapes=shapes[:10],exact_links=len(matches)),(matches.pop()if len(matches)==1 else None)
def schema(b,k):
    if b.startswith(b'\x1f\x8b'):
        with gzip.GzipFile(fileobj=io.BytesIO(b))as f:b=f.read(LIMIT+1)
    if len(b)>LIMIT or not b.startswith(b'SIMPLE  ='):raise ValueError('not a bounded FITS')
    with fits.open(io.BytesIO(b),memmap=False,lazy_load_hdus=False)as a:
        h=a[0].header
        if '52711'not in str(h.get('OBJECT','')) or ('KPF'not in str(h.get('INSTRUME','KPF')).upper()):raise ValueError('calibration identity')
        obs=str(h.get('DATE-OBS','')).replace('-','')
        if not obs.startswith(k.split('.')[1]):raise ValueError('calibration date')
        ext=[x.name for x in a]
        if 'RV'not in ext:raise ValueError('missing RV extension')
        spec=dict(object=h['OBJECT'],names=ext,rows=a['RV'].header.get('NAXIS2'),rvfields=list(a['RV'].columns.names),
            rvkeys=list(a['RV'].header.keys()),primarykeys=[v for v in h.keys()if re.search('KPF|DRP|CCD|MASK|DATE|JD|RV|ERA|VER',v)])
    return spec
def run(code):
    k=check(code);out=P/'calibration.json';assert not out.exists()
    d=dict(utc=now(),lock=code,koaid=k)
    try:
        with requests.Session()as s:
            d['search'],x=view_row(s,k)
            if x is None:raise ValueError('unavailable metadata')
            u=rowlink(x,k);d['reduced'],b=bounded(s,u,1024**2)
            if b is not None and d['reduced']['mime']in ('text/plain','text/html','application/xhtml+xml'):
                d['listing'],url=l2link(b,u,k)
                if url:
                    d['product'],payload=bounded(s,url,LIMIT)
                    if payload is not None:d['schema']=schema(payload,k)
    except (requests.RequestException,ET.ParseError,KeyError,OSError)as e:d.update(error=type(e).__name__)
    except ValueError as e:d.update(error=str(e)if re.fullmatch('[a-zA-Z0-9 -]{1,40}',str(e))else 'ValueError')
    jwrite(out,d);print(d.get('reduced'),d.get('listing',{}).get('names'),d.get('product'),d.get('error'),flush=True)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
