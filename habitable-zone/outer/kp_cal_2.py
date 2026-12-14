"""KOA uses KP in the public table. Correct only the expected two-character instrument label."""
from kp_cal_shape import *
def present(code):
    k=check(CAL);f=P/'calibration_2_lock.json'
    if dig(f)!=code:raise ValueError('digest')
    z=json.loads(f.read_bytes())
    if z['koaid']!=k or z['instrument']!='KP':raise ValueError('id')
    for u,v in z['files'].items():
        a=Path(u)
        if not a.resolve().is_relative_to(Path.cwd())or dig(a)!=v:raise ValueError('dependency')
    return k
def correct(b,k):
    valid=[]
    for u,v in found(b,k):
        p=urlparse(u)
        if p.scheme=='https'and p.netloc=='koa.ipac.caltech.edu'and p.path==REDUCED and not p.fragment and parse_qs(p.query,keep_blank_values=True)==dict(instrument=['KP'],koaid=[k]):valid.append(u)
    if len(valid)!=1:raise ValueError('unmatched KP or KOAID')
    return valid[0]
def run(code):
    k=present(code);out=P/'calibration_2.json';assert not out.exists()
    d=dict(utc=now(),lock=code,koaid=k)
    try:
        with requests.Session()as s:
            d['search'],x=view_row(s,k)
            if x is None:raise ValueError('unavailable metadata')
            if d['search']['table_sha']!=json.loads((P/'products/2.json').read_bytes())['table_sha']:raise ValueError('changed search result')
            u=correct(x,k);d['reduced'],b=bounded(s,u,1024**2)
            if b is not None and d['reduced']['mime']in ('text/plain','text/html','application/xhtml+xml'):
                d['listing'],url=l2link(b,u,k)
                if url:
                    d['product'],payload=bounded(s,url,LIMIT)
                    if payload is not None:d['schema']=schema(payload,k)
    except (requests.RequestException,ET.ParseError,KeyError,OSError)as e:d.update(error=type(e).__name__)
    except ValueError as e:d.update(error=str(e)if re.fullmatch('[a-zA-Z0-9 -]{1,40}',str(e))else 'ValueError')
    jwrite(out,d);print(d.get('reduced'),d.get('listing',{}).get('names'),d.get('product'),d.get('error'),flush=True)
def lock():
    k=check(CAL);base=P/'calibration_lock.json';f=P/'calibration_2_lock.json';assert not f.exists()
    files={Path(v)for v in json.loads(base.read_bytes())['files']}|{base,Path('kp_cal_2.py'),Path('kp_cal_shape.py'),P/'calibration.json',P/'calibration_shape.json'}
    jwrite(f,dict(utc=now(),koaid=k,instrument='KP',files={str(p):dig(p)for p in sorted(files)},role='Same calibration-only scope as prior lock. The registered metadata table contains the exact HD 52711 KOAID and requires instrument KP instead of KPF. Use only the original public link with this exact two-letter instrument and same table checksum. No other change in boundaries.'))
    print(dig(f),len(files),present(dig(f)))
if __name__=='__main__':
    import sys
    if sys.argv[1]=='lock':lock()
    else:run(sys.argv[1])
