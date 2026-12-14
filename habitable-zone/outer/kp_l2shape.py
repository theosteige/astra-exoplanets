"""Recheck the same signed HD 52711 public listing, without opening any of its files."""
from kp_coverage import *
def inspect_page(s,k):
    d,x=view_row(s,k)
    prev=json.loads((P/'calibration_2.json').read_bytes())
    if d['table_sha']!=prev['search']['table_sha']:raise ValueError('table changed')
    u=correct(x,k);m,b=bounded(s,u,1024**2)
    if m.get('status')!=200 or m.get('mime')!='text/html':raise ValueError('unavailable listing')
    info,_=l2link(b,u,k)
    if info!=prev['listing']:raise ValueError('product list changed')
    return dict(search=d,reduced=m),u,b
def candidates(k,u,b):
    target=k[:-5]+'_L2.fits';raw=next(x['filehand']for x in read(P/'dates/k00.csv.gz')if x['koaid']==k)
    tab=BeautifulSoup(b,'html.parser')
    for a in tab.find_all('a',href=True):
        v=urljoin(u,unescape(a['href']));obj=urlparse(v)
        if obj.scheme!='https'or obj.netloc!='koa.ipac.caltech.edu'or obj.path!='/cgi-bin/getKOA/nph-getKOA'or obj.fragment or '..'in unquote(v):continue
        q=parse_qs(obj.query,keep_blank_values=True)
        if set(q)!={'filehand','reduced_koaid'}or any(len(z)!=1 for z in q.values()):continue
        if target not in unquote(v):continue
        d={}
        for key,vals in q.items():
            x=vals[0]
            d[key]=dict(equals_raw=x==raw,equals_name=x==k,equals_l2=x==target,ends_l2=x.endswith('/'+target),ends_id=x.endswith('/'+k),base_l2=x.split('/')[-1]==target)
        yield v,d
def run():
    k=present(CAL2);out=P/'l2shape.json';assert not out.exists()
    with requests.Session()as s:d,u,b=inspect_page(s,k)
    d['links']=[v for _,v in candidates(k,u,b)]
    jwrite(out,d);print(d['links'])
if __name__=='__main__':run()
