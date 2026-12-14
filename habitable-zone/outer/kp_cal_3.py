"""Public Lev2 FITS hyperlinks include both reduced_koaid and filehand parameters."""
from kp_l2shape import *
COVER='c4701ad079da43641e4780447fca1b51da04fec4a02c80fba9faf9d3a332ce52'
def verified(code):
    authorized_rows(COVER);k=present(CAL2)
    f=P/'calibration_3_lock.json'
    if dig(f)!=code:raise ValueError('unregistered')
    z=json.loads(f.read_bytes())
    if z['koaid']!=k or z['filename']!=k[:-5]+'_L2.fits':raise ValueError('identity')
    for name,h in z['files'].items():
        p=Path(name)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('dependency')
    return k
def explicit(k,u,b):
    matches=[v for v,x in candidates(k,u,b)if x['filehand']['ends_l2']and x['reduced_koaid']['equals_name']
             and '://'not in parse_qs(urlparse(v).query)['filehand'][0]]
    if len(matches)!=1:raise ValueError('missing exact public L2 anchor')
    return matches[0]
def structure(b,k):
    if not b.startswith(b'SIMPLE  =')or len(b)>LIMIT:raise ValueError('unrecognized FITS')
    with fits.open(io.BytesIO(b),memmap=False,lazy_load_hdus=False)as a:
        h=a[0].header;display={}
        for name in ('INSTRUME','DATE-OBS','TARGNAME','OBJECT','KOAID','OFNAME'):
            x=str(h.get(name,''))
            if x:display[name]=bool('52711'in x or k[:-5]in x or k.split('.')[1]in x.replace('-','')or 'KPF'in x.upper())
        d=dict(identity_check=display,names=[e.name for e in a],primarykeys=sorted({v for v in h if re.search('KPF|DRP|CCD|MASK|DATE|JD|RV|ERA|VER|OBJ|TARG|KOAID',v)}))
        if 'RV'in a:
            rv=a['RV']
            d.update(rvfields=list(rv.columns.names),rvunits=[str(x.unit or '')for x in rv.columns],rvkeys=list(rv.header.keys()),rows=rv.header.get('NAXIS2'))
        return d
def run(code):
    k=verified(code);out=P/'calibration_3.json';assert not out.exists()
    d=dict(utc=now(),koaid=k,lock=code)
    try:
        with requests.Session()as s:
            rec,u,b=inspect_page(s,k)
            d.update(rec)
            url=explicit(k,u,b)
            d['product'],payload=bounded(s,url,LIMIT)
            if payload is not None:
                d['structure']=structure(payload,k)
                d['schema']=schema(payload,k)
    except (requests.RequestException,ET.ParseError,KeyError,OSError)as e:d.update(error=type(e).__name__)
    except ValueError as e:d.update(error=str(e)if re.fullmatch('[a-zA-Z0-9 -]{1,40}',str(e))else 'ValueError')
    jwrite(out,d);print(d.get('product'),d.get('structure',{}).get('identity_check'),d.get('error'))
def lock():
    k=present(CAL2);base=P/'coverage_lock.json';f=P/'calibration_3_lock.json';assert not f.exists()
    files={Path(v)for v in json.loads(base.read_bytes())['files']}|{base,Path('kp_l2shape.py'),Path('kp_cal_3.py'),P/'l2shape.json'}
    jwrite(f,dict(utc=now(),koaid=k,filename=k[:-5]+'_L2.fits',files={str(p):dig(p)for p in sorted(files)},role='Correct link shape for same public calibration exposure under unchanged boundaries. Require the exact KOAID from reduced_koaid, and the one publicly linked filehand ending with the matching _L2.fits name. Read at most 32 MiB into memory. Retain hash, identity checks and schema only. No other product, sample or measurement release.'))
    print(dig(f),len(files),verified(dig(f)))
if __name__=='__main__':
    import sys
    if sys.argv[1]=='lock':lock()
    else:run(sys.argv[1])
