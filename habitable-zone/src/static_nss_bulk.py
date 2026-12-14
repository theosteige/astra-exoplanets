"""Retrieve only identifiers and static sky-neighbor fields from DR4 VOParquet.

No individual transit, RV, orbital-element or photometric time series is used.
GAIA_STATIC_CACHE can be a working folder outside the release directory.
"""
import io,os,datetime as dt,hashlib,json,sys,time
from pathlib import Path
from functools import lru_cache
import requests
import pyarrow.parquet as pq
import numpy as np
import pandas as pd
TOP=Path(__file__).resolve().parents[1]
CDN='https://cdn.gea.esac.esa.int/Gaia/gdr4/'
OUT=TOP/'reports/static_nss'
CACHE=Path(os.getenv('GAIA_STATIC_CACHE','static_nss_cache'))
LIMIT=140*10**6
session=requests.Session()
used=0
last=0.
def dig(x):return hashlib.sha256(x).hexdigest()
def prefix(s):
    return format(int(s)>>59,'X')+''.join(str(int(s)>>b & 3)for b in range(57,34,-2))
def fetch(name,size=None,rng=None):
    global used,last
    path=CACHE/(name+('' if rng is None else '.%d-%d'%rng))
    receipt=path.with_suffix(path.suffix+'.json')
    if path.exists()and receipt.exists():
        b=path.read_bytes()
        r=json.loads(receipt.read_bytes())
        assert r['sha256']==dig(b)
        return b,r
    assert '..' not in name and not name.startswith('/')
    path.parent.mkdir(parents=True,exist_ok=True)
    headers={'Accept-Encoding':'identity'}
    if rng:headers['Range']='bytes=%d-%d'%rng
    assert used+(1_000_000 if not rng else rng[1]-rng[0]+1)<LIMIT
    time.sleep(max(0.,last+.8-time.time()))
    last=time.time()
    with session.get(CDN+name,headers=headers,timeout=50,stream=True)as rep:
        rep.raise_for_status()
        if rng:
            assert rep.status_code==206 and rep.headers['Content-Range']=='bytes %d-%d/%d'%(*rng,size)
        else:
            assert rep.status_code==200 and int(rep.headers.get('Content-Length','0'))<=3e6
        b=rep.content
    used+=len(b)
    if rng:assert len(b)==rng[1]-rng[0]+1
    r=dict(url=CDN+name,utc=dt.datetime.now(dt.timezone.utc).isoformat(),bytes=len(b),
           sha256=dig(b),interval=rng if rng else 'all')
    path.write_bytes(b)
    receipt.write_text(json.dumps(r,indent=2)+'\n')
    return b,r
class Remote(io.RawIOBase):
    def __init__(self,name,size):
        self.name=name;self.size=size;self.at=0;self.receipts=[]
    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.at
    def seek(self,offset,whence=0):
        self.at=[0,self.at,self.size][whence]+offset
        assert 0<=self.at<=self.size
        return self.at
    def read(self,size=-1):
        if size==0 or self.at==self.size:return b''
        end=min(self.size,self.at+size)if size>=0 else self.size
        assert end-self.at<8e6
        x,r=fetch(self.name,self.size,(self.at,end-1))
        self.at=end;self.receipts.append(r);return x
def find(cat,s):
    pref=prefix(s)
    root='Non-single_stars/'+cat if '/'not in cat and cat!='GaiaSource' else cat
    raw,receipt=fetch(root+'/_data_file_sizes.txt')
    files=[]
    for ln in raw.decode().splitlines():
        name,size=ln.split()
        if name.endswith('.parquet')and pref.startswith(name.split('region=')[1].split('/')[0]):
            files.append((root+'/'+name[2:],int(size)))
    if not files:raise ValueError(('unmatched sky',cat,pref))
    return files,receipt
SOURCES={'gj4274':2595284016771502080}
PARENT='Source_environment/GaiaSourceEnvironment'
NSS=['NssMultiplicity','NssResolvedPair','NssAccelerationAstro','NssTwoBodyOrbit','NssMultipleOrbits','NssNonLinearSpectro','NssVimFl','OpticalPair']
def names(p):
    return [p.schema.column(i).path for i in range(len(p.schema))]
def meta(k,cat):
    src=SOURCES[k];files,r=find(cat,src)
    r=Remote(*files[0])
    p=pq.ParquetFile(r,pre_buffer=False)
    print(cat,len(files),files[0][1],p.metadata.num_row_groups,p.metadata.num_rows,[j for j in names(p)if 'source_id' in j or 'multiplicity' in j or 'nss' in j],flush=True)
if __name__=='__main__' and sys.argv[1]=='meta':
    for cat in sys.argv[3:] or [*NSS,PARENT,'GaiaSource']:meta(sys.argv[2],cat)
def nss(k,cat):
    sid=SOURCES[k]
    files,r=find(cat,sid)
    report=dict(index=r,count=0,files=[])
    chosen=['source_id','source_id_secondary','parent_source_id','astrometric_duplicate_source_id']
    for f in files:
        rr=Remote(*f);p=pq.ParquetFile(rr,pre_buffer=False)
        cols=[c for c in chosen if c in names(p)]
        assert 'source_id'in cols
        q=p.read(columns=cols,use_threads=False).to_pandas(types_mapper=pd.ArrowDtype)
        assert len(q)==p.metadata.num_rows
        matches=q.eq(sid).fillna(False)
        positive=q.source_id.dropna().iloc[0] if len(q.source_id.dropna()) else None
        if positive is not None:assert q.source_id.eq(positive).fillna(False).any()
        pairs=q[matches.any(axis=1)]
        report['count']+=len(pairs)
        if cat==PARENT and len(pairs):
            cols2=[c for c in ['ra','dec','parallax','pmra','pmdec','phot_g_mean_mag','matched','matched_to_parent','distance_to_parent_source']if c in names(p)]
            v=p.read(columns=cols2,use_threads=False).to_pandas(types_mapper=pd.ArrowDtype)
            pairs=pairs.join(v)
        report['files'].append(dict(rows=len(q),columns=cols,mask_counts={c:int(matches[c].sum())for c in cols},
            selection=json.loads(pairs.to_json(orient='records',double_precision=15)),blocks=rr.receipts))
    print(cat,report['count'],[f['rows']for f in report['files']],used,flush=True)
    return report
def sky(k):
    sid=SOURCES[k]
    files,r=find('GaiaSource',sid)
    report=dict(index=r,files=[],radius_arcsec=180.,n=0)
    md=[]
    for f in files:
        rr=Remote(*f);p=pq.ParquetFile(rr,pre_buffer=False)
        ranges=[]
        for j in range(p.metadata.num_row_groups):
            g=p.metadata.row_group(j)
            v=g.column(names(p).index('source_id')).statistics
            assert v.has_min_max
            ranges.append([int(v.min),int(v.max)])
        md.append((rr,p,ranges))
    # Use only the source block containing the target and check the footprint
    # margin to its boundaries empirically in pixels of nested HEALPix order 9.
    cols=['source_id','ra','dec','parallax','parallax_error','pmra','pmdec','ruwe','phot_g_mean_mag','ipd_frac_multi_peak','ipd_gof_harmonic_amplitude','ipd_gof_harmonic_phase','ipd_frac_odd_win','ipd_frac_high_gof','astrometric_excess_noise']
    hits=0
    for rr,p,ranges in md:
        for j,(lo,hi)in enumerate(ranges):
            if not lo<=sid<=hi:continue
            q=p.read_row_group(j,columns=cols,use_threads=False).to_pandas()
            row=q[q.source_id==sid]
            if not len(row):continue
            hits+=len(row)
            p0=row.iloc[0]
            sep=np.hypot((q.ra-p0.ra)*np.cos(np.radians(p0.dec)),q.dec-p0.dec)*3600.
            a=q.loc[sep<=180.].copy()
            a['sep_arcsec']=sep.loc[a.index]
            report['selection']=json.loads(a.sort_values('sep_arcsec').to_json(orient='records',double_precision=15))
            report['n']=len(a)
            report['hp9_bounds']=[lo>>41,sid>>41,hi>>41]
        report['files'].append(dict(blocks=rr.receipts,ranges=ranges))
    assert hits==1
    print('GaiaSource',report['n'],report['hp9_bounds'],used,flush=True)
    return report
def timeless(d):
    if isinstance(d,list):return [timeless(r)for r in d]
    if isinstance(d,dict):return {k:timeless(r)for k,r in d.items()if k!='utc'}
    return d
def validate(k):
    from astropy_healpix import HEALPix
    from astropy import units as u
    d=OUT/k
    x=json.loads((d/'GaiaSource.json').read_bytes())
    s=SOURCES[k]
    t=x['selection'][0]
    assert t['source_id']==s and t['sep_arcsec']==0.
    h=HEALPix(nside=2**12,order='nested')
    a=h.cone_search_lonlat(t['ra']*u.deg,t['dec']*u.deg,230*u.arcsec)
    ranges=[(lo>>35,hi>>35) for r in x['files']for lo,hi in r['ranges']]
    assert len([1 for lo,hi in ranges if lo<=max(a) and hi>=min(a)])==1
    assert sum(lo<min(a)<=s>>35<=max(a)<hi for lo,hi in ranges)==1
    for cat in [*NSS,PARENT]:
        f=json.loads((d/(cat.split('/')[-1]+'.json')).read_bytes())
        assert f['source_id']==s and f['count']==sum(len(j['selection'])for j in f['files'])
        assert all('source_id' in j['columns']for j in f['files'])
        for j in f['files']:
            assert set(j['columns'])<=set(['source_id','source_id_secondary','parent_source_id','astrometric_duplicate_source_id'])
    print(len(a),int(min(a)),int(max(a)),len(x['selection']),'static rows including primary')
def tabulate(k,cats):
    out=OUT/k
    out.mkdir(exist_ok=True,parents=True)
    for cat in cats:
        result=sky(k) if cat=='GaiaSource'else nss(k,cat)
        result.update(archive=cat,source_id=SOURCES[k],nested_key=prefix(SOURCES[k]))
        fn=out/(cat.split('/')[-1]+'.json')
        b=(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
        if fn.exists():assert timeless(json.loads(fn.read_bytes()))==timeless(json.loads(b))
        else:fn.write_bytes(b)
if __name__=='__main__'and sys.argv[1]=='run':
    assert __debug__
    tabulate(sys.argv[2],sys.argv[3:] or [*NSS,PARENT,'GaiaSource'])

if __name__=='__main__'and sys.argv[1]=='verify':validate(sys.argv[2])
