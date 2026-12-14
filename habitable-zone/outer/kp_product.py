"""Read only the one-row public search table for each locked calibration identity.
Use the ordinary IceTable initialization defined in the linked public source.
Do not follow any row action or open a file, image or preview.
"""
from kp_widget import *
from html import unescape
from xml.etree import ElementTree as ET
from urllib.parse import unquote
def one(pattern,txt):
    z=re.findall(pattern,txt)
    if len(z)!=1:raise ValueError('expected one standard search component')
    return z[0]
def parameters(tab):
    text='\n'.join(s.get_text()for s in tab.find_all('script')if not s.get('src'))
    extract=lambda name:one(r'''var\s+'''+name+r'''\s*=\s*["']([^"']+)["']''',text)
    service=urljoin(SITE,extract('webServiceURL'))
    if service!=SITE+ICE:raise ValueError('search service')
    workspace=extract('workspace')
    fname=one(r'''sci_table\.init\s*\(\s*["'][^"']*["']\s*,\s*["']([^"']+)["']''',text)
    if any(not re.fullmatch(r'[/a-zA-Z0-9_ .:+-]{1,210}',x) or '..'in x or '://'in x for x in (workspace,fname)):raise ValueError('search reference')
    if 'sci_table.addCheckbox=1'not in ''.join(text.split())or 'sci_table.splitLabel=0'not in ''.join(text.split()):raise ValueError('search defaults')
    return dict(workspace=workspace,table=fname,pltxaxis='',pltyaxis='',checkbox='1',initialcheckedval='1',splitlabel='0',cmd='newtable',newSchema='1')
def parse_table(b,k):
    if b'<!DOCTYPE'in b.upper()or b'<!ENTITY'in b.upper():raise ValueError('invalid table')
    tree=ET.fromstring(b)
    rows=list(tree.iter('row'))
    if len(rows)!=1:raise ValueError('not exactly one public metadata row')
    cells=[' '.join(e.itertext())for e in rows[0].findall('cell')]
    txt=unquote(unescape(' '.join(cells)))
    found=sorted(set(re.findall(r'KP\.\d{8}\.\d{5}\.\d\d\.fits',txt)))
    if found!=[k]or re.search(r'proprietary access required|access denied|sign in to|restricted data|privately held',txt,re.I):raise ValueError('identity or access')
    flags=['lev2','level 2','lev1','science ready','fits','calibrated','reduced','public','preview','download','header']
    controls=[]
    for ix,y in enumerate(cells):
        de=unquote(unescape(y))
        if 'href'not in de.lower()and '/cgi-bin/'not in de and not re.search('lev[12]|\bL2\b|ready',de,re.I):continue
        a=BeautifulSoup(de,'html.parser')
        refs=[shape(x.get('href',''),k)for x in a.find_all('a')]
        controls.append(dict(index=ix,shape=shape(de,k),links=refs,flags=[t for t in flags if t in de.lower()]))
    return dict(nrows=1,matched=found,flags=[f for f in flags if f in txt.lower()],controls=controls,
            products=sorted(set(re.findall(re.escape(k[:-5])+r'_L[12]\.fits(?:\.gz)?',txt))))
def view_row(s,k):
    d,tab=public_form(s,k)
    opts=parameters(tab)
    with s.get(SITE+ICE,params=opts,stream=True,timeout=(10,60),allow_redirects=False)as resp:
        typ=resp.headers.get('Content-Type','').split(';')[0]
        d.update(table_status=resp.status_code,table_type=typ,table_endpoint=SITE+ICE)
        if resp.status_code!=200 or typ not in ('text/xml','text/plain','application/xml'):return d,None
        b=resp.raw.read(800001,decode_content=True)
        if len(b)>800000:raise ValueError('unexpected search table size')
    d.update(table_sha=sha(b),table_bytes=len(b))
    return d,b
def signed_ids(code):
    ids=authorize(LISTCODE)
    f=P/'product_lock.json'
    if dig(f)!=code:raise ValueError('unregistered')
    meta=json.loads(f.read_bytes())
    if meta['koaid']!=ids:raise ValueError('identity')
    for k,v in meta['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('dependency')
    return ids
def run(code):
    out=P/'products'
    ids=signed_ids(code);out.mkdir(exist_ok=True)
    for j,k in enumerate(ids):
        p=out/(str(j)+'.json')
        if p.exists():d=json.loads(p.read_bytes())
        else:
            d=dict(utc=now(),koaid=k)
            try:
                with requests.Session()as s:d,b=view_row(s,k)
                if b is not None:d['summary']=parse_table(b,k)
            except requests.RequestException as e:d.update(error=type(e).__name__)
            except ET.ParseError:d.update(error='search table format')
            except ValueError as e:d.update(error=str(e)[:64])
            d.update(product_lock=code);jwrite(p,d)
        z=d.get('summary',{});print(j,d.get('table_status'),d.get('table_type'),z.get('flags'),d.get('error'),flush=True)
        if z.get('matched')!=[k]:break
        time.sleep(2.)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
