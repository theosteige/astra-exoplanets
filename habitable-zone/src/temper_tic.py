"""Static TIC cone identities for the Kepler extension via the public MAST API."""
from pathlib import Path
import sys,json,hashlib,gzip
from urllib.parse import urlencode
import public_records as records
import temper_prior as p
import temper_test as t
import temper_batch as batch
from astropy.coordinates import SkyCoord
from astropy import units as u
from types import FunctionType
def cone(r):
    path=p.a.META/'ids'/f'mast{r.KIC}.json'
    params=dict(ra=round(float(r.ra),8),dec=round(float(r.dec),8),radius=15/3600)
    req=dict(service='Mast.Catalogs.Tic.Cone',params=params,format='json',pagesize=300,page=1)
    url='https://mast.stsci.edu/api/v0/invoke?'+urlencode(dict(request=json.dumps(req,separators=(',',':'))))
    b=records.fetch(path,url)
    if not b:raise IOError(path)
    meta=json.loads(path.with_suffix('.json.meta').read_bytes())
    doc=json.loads(b)
    assert meta['sha256']==hashlib.sha256(b).hexdigest() and doc['status']=='COMPLETE'
    rows=doc['data']
    assert 0<len(rows)<300 and len({m['ID']for m in rows})==len(rows)
    def sep(m):return float(m['dstArcSec'])
    k=int(r.KIC)
    tw=r.tm_designation.replace('2MASS J','')
    matches=[m for m in rows if m.get('KIC')==k or (tw and tw==m.get('TWOMASS'))]
    if len(matches)!=1:
        matches=[m for m in matches if m.get('KIC')==k and tw==m.get('TWOMASS')]
    assert len(matches)==1,(k,[(m.get('ID'),m.get('KIC'),m.get('TWOMASS'))for m in rows])
    m=matches[0]
    obj=SkyCoord(r.ra*u.deg,r.dec*u.deg)
    delta=obj.separation(SkyCoord(m['ra']*u.deg,m['dec']*u.deg)).arcsec
    assert abs(delta-sep(m))<.01 and delta<=3.,(k,delta)
    tic=int(m['ID'])
    row={'TIC':str(tic),'_r':str(sep(m)),'KIC':str(m.get('KIC')or ''),'RAJ2000':str(m['ra']),'DEJ2000':str(m['dec']),
         'GAIA':str(m.get('GAIA')or ''),'2MASS':m.get('TWOMASS')or '','Tmag':str(m.get('Tmag')),'Teff':str(m.get('Teff'))}
    return dict(kic=k,tic=tic,nearest=row,nearby=[str(a['ID'])for a in rows if a['ID']!=tic],
                sha256=meta['sha256'],url=url,mast=meta)
def identity(r):
    out=cone(r)
    tic=out['tic'];d=records.R/str(tic)
    records.lookup(tic)
    doc=json.loads((d/'exofop.json').read_bytes())
    out['aliases']=doc['basic_info']['star_names']
    assert str(r.KIC) in out['aliases'] or (out['nearest']['2MASS'] and out['nearest']['2MASS'] in out['aliases']),out
    out['tag_fields']={n:v for n,v in doc.items()if 'tag'in n.lower()or 'community'in n.lower()}
    out['planet_rows']=len(doc.get('planet_parameters',[]))
    out['files']=[{a:q.get(a)for a in ['fid','ftag','ftype','fname','fdesc','fplname','ftoi']} for q in doc.get('files',[])]
    out['source']={}
    for name in ['exofop.json','exofop.html.gz','ps.csv','toi.csv']:
        m=json.loads((d/(name+'.meta')).read_bytes())
        raw=(d/name).read_bytes()
        if name.endswith('.gz'):raw=gzip.decompress(raw)
        assert m['sha256']==hashlib.sha256(raw).hexdigest()
        if name.endswith('csv'):
            assert raw.startswith(b'tid,toi,' if name=='toi.csv' else b'pl_name,')
            out[name+'_rows']=len([q for q in raw.splitlines()[1:] if q.strip()])
        out['source'][name]=m
    return out
def process(name,first,last):
    # Retain the same partition and duplicate guard as temper_batch. Only
    # the catalog resolver changes. It does not supply any fit inputs.
    import types
    def helper(dst,url):raise RuntimeError('VizieR disabled for this route')
    resolver=types.SimpleNamespace(safe=identity,fetch=helper)
    fn=FunctionType(batch.prepare.__code__,{**vars(batch),'ident':resolver})
    fn(name,first,last)
if __name__=='__main__':process(sys.argv[1],*map(int,sys.argv[2:4]))

