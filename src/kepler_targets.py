"""TESS predictions and public Kepler long-cadence retrieval."""
from lightcurves import *
import datetime, re, xml.etree.ElementTree as ET
D=Path('results/kepler');D.mkdir(exist_ok=True)
DATA=Path('data/kepler')
keylist='120317234_p1 273036122_p1 159180076_p1 158725179_p1 138477646_p61'.split()
LOCK=D/'predictions.json'
def freeze():
    assert not LOCK.exists()
    plan=Path('reports/kepler_forecast.md')
    paths=[Path(__file__),plan,Path('results/short_check/W.csv'),Path('results/known.csv')]
    ts=[]
    for key in keylist:
        p=Path('results/visits')/(key+'.json');v=p.with_suffix('.csv')
        r=json.loads(p.read_text())
        c=Path(f"ref/tic{r['tic']}.json")
        k=int(re.search('KIC (\\d+)',json.loads(c.read_text())['basic_info']['star_names'])[1])
        x=pd.read_csv(v).query('case=="pdc"')
        tmid=.5*(x.t.max()+x.t.min())
        span=np.ptp(x.t.values)
        dur=r['hours']/24.
        n=int(np.rint((tmid-r['epoch'])/r['period']))
        o=dict(key=key,kic=k,tic=r['tic'],P=r['period'],E=r['epoch'],center=r['epoch']+n*r['period'],D=dur,ppm=r['pdc_ddep'],
             span=span,dp=dur*r['period']/span,ne=len(x))
        ts.append(o);paths.extend([p,v,c])
    rec=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),stars=ts,sha256={str(p):sha(p.read_bytes())for p in paths})
    save(LOCK,json.dumps(rec,indent=2).encode());print(pd.DataFrame(ts).round(5).to_string(index=False),flush=True)
def check():
    a=json.loads(LOCK.read_text())
    for k,v in a['sha256'].items():assert sha(Path(k).read_bytes())==v
    return a['stars']
URL='https://stpubdata.s3.amazonaws.com/'
def directory(k):
    tid=f'{k:09d}';prefix=f'kepler/public/lightcurves/{tid[:4]}/{tid}/'
    out=DATA/str(k)/'index.xml'
    d=document(URL+'?list-type=2&prefix='+prefix,out,lambda b:b'ListBucketResult'in b)
    z=ET.fromstring(d)
    assert z.find('{*}IsTruncated').text=='false'
    f=[(k,u.text)for u in z.findall('.//{*}Key')if re.fullmatch(prefix+'kplr'+tid+'-[0-9]+_llc.fits',u.text)]
    print(k,len(f),flush=True)
    return f
def extract(spec):
    k,fn=spec
    path=DATA/str(k)/Path(fn).with_suffix('.npz')
    if path.exists():return
    guard()
    r=ses().get(URL+fn,timeout=(10,65));r.raise_for_status()
    b=r.content;etag=r.headers.get('ETag','').strip('"')
    if re.fullmatch('[0-9a-f]{32}',etag):assert hashlib.md5(b).hexdigest()==etag
    with fits.open(io.BytesIO(b),memmap=False)as h:
        assert int(h[0].header['KEPLERID'])==k
        checks=[fitscheck(z,b)for z in h if 'CHECKSUM'in z.header]
        assert all(checks)
        hd={n:h[0].header.get(n)for n in ('RA_OBJ','DEC_OBJ','KEPLERID','QUARTER','SEASON','CAMPAIGN','DATA_REL','OBSMODE','KEPMAG')}
        hd.update({n:h[1].header.get(n)for n in ['BJDREFI','BJDREFF','TIMESYS','TIMEDEL','CROWDSAP','FLFRCSAP']})
        assert hd['BJDREFI']==2454833 and hd['TIMESYS']=='TDB'
        z=h[1].data
        a={n:z[n].astype(z[n].dtype.newbyteorder('='))for n in ['TIME','CADENCENO','SAP_QUALITY','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','MOM_CENTR1','MOM_CENTR2']}
    buf=io.BytesIO();np.savez_compressed(buf,**a)
    hd.update(n=len(z),n_checks=len(checks),etag=etag,url=r.url,archive_sha256=sha(b),extracted_sha256=sha(buf.getvalue()),unix=time.time())
    save(path.with_suffix('.json'),json.dumps(hd,indent=1,default=str).encode());save(path,buf.getvalue())
def run():
    if not LOCK.exists():freeze()
    records=check()
    todo=[]
    for r in records:todo.extend(directory(r['kic']))
    assert todo
    print('retrieving',len(todo),flush=True)
    failed=parallel(extract,todo,2)
    print('missing',failed,flush=True)
if __name__=='__main__':run()
