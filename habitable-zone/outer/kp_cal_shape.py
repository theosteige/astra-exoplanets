"""Inspect only public route structure in the same registered calibration metadata result."""
from kp_cal import *
CAL='32ff03286a7ea620250623dc7003f9e02cde9ff5f972b1d4b3b8ed7a30ed44d9'
def found(b,k):
    z=parse_table(b,k)
    if 'lev2'not in z['flags']or z['matched']!=[k]:raise ValueError('Lev2 unavailable')
    cells=[' '.join(e.itertext())for e in ET.fromstring(b).iter('cell')]
    valid=[]
    for c in cells:
        for a in BeautifulSoup(unescape(c),'html.parser').find_all('a',href=True):
            u=urljoin(SITE,unescape(a['href']));v=urlparse(u)
            if 'nph-reduced' not in u:continue
            q=parse_qs(v.query,keep_blank_values=True)
            valid.append((u,dict(site=v.netloc=='koa.ipac.caltech.edu',route=v.path==REDUCED,
                    scheme=v.scheme,querykeys=sorted(q),correct_koaid=q.get('koaid')==[k],
                    instrument=[s if re.fullmatch('[a-zA-Z0-9_ -]{1,12}',s)else '(unmatched)'for s in q.get('instrument',[])],
                    suffix=[s.replace(k,'')if k in s and re.fullmatch(r'[A-Za-z0-9_./ -]{1,4}',s.replace(k,''))else '(none)'for s in q.get('koaid',[])])))
    return valid
def run():
    k=check(CAL);out=P/'calibration_shape.json';assert not out.exists()
    with requests.Session()as s:d,b=view_row(s,k)
    if d['table_sha']!=json.loads((P/'products/2.json').read_bytes())['table_sha']:raise ValueError('response changed')
    d['schema']=[v for u,v in found(b,k)]
    jwrite(out,d);print(d['schema'])
if __name__=='__main__':run()
