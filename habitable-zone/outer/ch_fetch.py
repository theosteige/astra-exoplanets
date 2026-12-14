"""Discovery-only I/O for CHEOPS and TESS. No DACE browsing outside the exact locked key list."""
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
import os,shutil,tarfile,gzip,io,json,hashlib,requests,threading,time,argparse
import numpy as np
from astropy.io import fits
os.environ.setdefault('P','previous')
from acquire import get_one,check_hdu
from ch_products import HOST,payload
from ch_inventory import C,read,now,digest
from ch_seal import check
LOCK='6f4131026f176dc30b8304bb2de2d3b6522403b23856cef1cc371c3ec03305b4'
RAW=C/'raw'
def sha(b):return hashlib.sha256(b).hexdigest()
def check_space():
    if shutil.disk_usage('.').free<15*2**30:raise RuntimeError('free-space floor')
def put(path,data):
    check_space();path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix(path.suffix+'.part');tmp.write_bytes(data);tmp.replace(path)
@lru_cache(None)
def roster():
    f=C/'allocation.json'
    if digest(f)!=LOCK:raise ValueError('allocation digest')
    a=json.loads(f.read_bytes())
    for n,h in a['files'].items():
        if digest(n)!=h:raise ValueError('allocation dependency '+str(n))
    if check()!=a['counts']:raise ValueError('allocation counts')
    hosts={int(x['tic']):x for x in read(C/'hosts.csv')}
    visits={x['file_key']:x for x in read(C/'visits.csv')if x['role']=='discovery'}
    products={(x['file_key'],x['aperture']):x for x in read(C/'products.csv')if x['file_key']in visits}
    tess={(int(x['tic']),int(x['sector'])):x for x in read(C/'tess.csv')if x['role']=='discovery'}
    return hosts,visits,products,tess
def tess_base(t,s,previous=True):
    if (t,s) not in roster()[3]:raise ValueError('unallocated TESS')
    p=RAW/'tess'/str(t)/f'{s:03d}.npz'
    if previous:
        for d in ['observations','supplemental','tglc_data','deeper/native','late/native']:
            q=Path(d)/str(t)/p.name
            if q.is_file()and q.with_suffix('.json').is_file():return q
    return p
def tess(t,s):
    p=tess_base(t,s)
    if p.is_file():
        j=json.loads(p.with_suffix('.json').read_bytes())
        if int(j['tic'])!=t or int(j['sector'])!=s or j['extracted_sha']!=digest(p):raise ValueError('TESS local digest')
        return 'local'
    check_space()
    x=SimpleNamespace(**roster()[3][t,s]);x.discovery=True
    return get_one(x,RAW/'tess')
def paths(key,ap):
    x=roster()[2].get((key,ap))
    if not x:raise ValueError('unallocated CHEOPS')
    p=RAW/ap/x['tic']/(key+'.npz')
    return p,p.with_suffix('.json')
local=threading.local()
def session():
    if not hasattr(local,'s'):
        local.s=requests.Session()
        local.s.headers.update({'Accept':'application/json','User-Agent':'CoolHostArchiveStudy/1.0'})
    return local.s
def public(req):
    # The ephemeral download key is never persisted or echoed.
    check_space()
    try:
        a=session().post(HOST+'download',data=json.dumps(req),timeout=(10,45))
        if not a.ok:raise IOError('DACE request %s'%a.status_code)
        key=a.json()['key']
        b=session().get(HOST+'download/photometry/'+key,params={'compressed':True},headers={'Accept':'application/octet-stream'},timeout=(10,100))
        if not b.ok:raise IOError('DACE response %s'%b.status_code)
    except requests.RequestException as err:raise RuntimeError('DACE network '+type(err).__name__)from None
    return b.content
def download(in_keys,ap):
    keys=list(in_keys);prods=roster()[2]
    if len(keys)!=len(set(keys))or not 1<=len(keys)<=16:raise ValueError('keys')
    if len({prods[k,ap]['tic']for k in keys})!=1:raise ValueError('group must share a target')
    basenames={Path(prods[k,ap]['product']).name:k for k in keys}
    b=public(payload(keys,ap))
    if len(b)>160*2**20:raise IOError('large response')
    if b.startswith(b'SIMPLE')and len(keys)==1:return {keys[0]:b}
    raw={}
    with tarfile.open(fileobj=io.BytesIO(b),mode='r:*')as z:
        files=[h for h in z if h.isfile()]
        if len(files)!=len(keys)or{Path(h.name).name for h in files}!=set(basenames):raise ValueError('unexpected DACE member set '+str([Path(h.name).suffix for h in files][:20]))
        for h in files:
            if h.size>50*2**20:raise ValueError('oversized light curve')
            raw[basenames[Path(h.name).name]]=z.extractfile(h).read()
    return raw
def pilot():
    h,v,p,t=roster()
    key=next(k for k,r in v.items()if r['obj_id_catname']=='YZ Ceti')
    b=download([key],'default')[key]
    print('pilot',key,len(b),sha(b))
    with fits.open(io.BytesIO(b),memmap=False) as hd:
        for a in hd:
            print(a.name,{k:a.header.get(k)for k in ['VISIT_ID','FILE_KEY','MJD-OBS','BJD_TIME','BJD-OBS','TIMEUNIT','TIMESYS','TARGNAME','RA_TARG','DEC_TARG','EXPTIME','AP_RADI','BJDREFI','BJDREFF','CHEOPSID','PROGTYPE','PROG_ID','REQ_ID','VISITCTR','ARCH_REV','PROC_NUM','VERSION','CHECKSUM']if k in a.header})
            if isinstance(a,fits.BinTableHDU):
                print('cols',list(zip(a.columns.names,a.columns.units)),len(a.data))
                for n in ['BJD_TIME','FLUX','STATUS','EVENT','ROLL_ANGLE']:
                    if n in a.data.names:print(n,np.nanpercentile(a.data[n],[0,25,50,75,100]))
                print([x for x in a.header.comments if 'TDB'in str(x)])
def get_tess():
    h,v,p,t=roster()
    c=Counter()
    for t0,s in sorted(t,key=lambda k:(float(h[k[0]]['p_in']),k[0],k[1])):
        try:r=tess(t0,s)
        except Exception as err:print('failure',t0,s,str(err)[:110],flush=True);r='failed'
        c[r]+=1
        if sum(c.values())%20==0 or sum(c.values())==len(t):print(now(),sum(c.values()),c,flush=True)
def time_audit(h,d):
    """Midpoints from the pipeline, independently tested vs UTC + barycentric light time.
    Keep TT-MJD and BJD separately, uncertainty small at minute cadence."""
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric
    from astropy.utils import iers
    iers.conf.auto_download=False
    q=np.array([0,len(d)//2,len(d)-1])
    utc=Time([str(s).strip()for s in d['UTC_TIME'][q]],format='isot',scale='utc')
    u,v=np.radians([float(h['RA_TARG']),float(h['DEC_TARG'])])
    axis=np.array([np.cos(u)*np.cos(v),np.sin(u)*np.cos(v),np.sin(v)])
    dt=axis@get_body_barycentric('earth',utc.tdb).xyz.to_value('au')*499.004783836
    tt=(d['MJD_TIME'][q]-utc.tt.mjd)*86400.
    tdb=(d['BJD_TIME'][q]-utc.tdb.jd)*86400.-dt
    if np.max(abs(tt))>.05 or np.max(abs(tdb))>1.:raise ValueError('unexpected CHEOPS time system')
    return dict(tt_error_s=tt.tolist(),geocentric_bjd_tdb_error_s=tdb.tolist(),utc0=str(d['UTC_TIME'][0]).strip())
def decode(k,ap,b):
    v=roster()[1][k];x=roster()[2][k,ap]
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        if 'SCI_COR_Lightcurve'not in hd:raise ValueError('wrong class')
        if not all(check_hdu(h,b)for h in hd if 'CHECKSUM'in h.header):raise ValueError('bad FITS checksum')
        h=hd[1].header;d=hd[1].data
        key='CH_PR%02d%04d_TG%04d%02d_V%02d%02d'%(h['PROGTYPE'],h['PROG_ID'],h['REQ_ID'],h['VISITCTR'],h['ARCH_REV'],h['PROC_NUM'])
        if k!=key:raise ValueError('CHEOPS file identity '+str(key))
        if h['TIMESYS']!='TT'or hd[1].columns['BJD_TIME'].unit!='day':raise ValueError('time metadata')
        t=d['BJD_TIME']
        if not len(t)or not np.all(np.isfinite(t))or np.any(np.diff(t)<=0):raise ValueError('malformed time series')
        if abs(t[0]-float(v['bjd_start']))>1e-4 or abs(t[-1]-float(v['bjd_end']))>1e-4:raise ValueError('metadata window')
        audit=time_audit(h,d)
        fields='BJD_TIME MJD_TIME FLUX FLUXERR STATUS EVENT DARK BACKGROUND CONTA_LC SMEARING_LC ROLL_ANGLE LOCATION_X LOCATION_Y CENTROID_X CENTROID_Y'.split()
        arr={n:np.asarray(d[n])for n in fields}
        out=io.BytesIO();np.savez_compressed(out,**arr)
        aux={n:h.get(n) for n in ['TIMESYS','NEXP','EXPTIME','AP_RADI','RA_TARG','DEC_TARG','PIPE_VER','TARGNAME','OBSID','CHECKSUM']}
        ok=(d['STATUS']==0)&(d['EVENT']==0)&np.isfinite(d['FLUX'])&(d['FLUX']>0)
        rec=dict(utc=now(),file_key=k,tic=int(v['tic']),aperture=ap,archive_product=x['product'],lock=LOCK,sha256=sha(b),bytes=len(b),n=len(d),n_clean=int(ok.sum()),extract=sha(out.getvalue()),**audit,**aux)
        return out.getvalue(),rec
def pending(keys,ap):
    out=[]
    for k in keys:
        p,m=paths(k,ap)
        if not p.is_file()or not m.is_file():out.append(k);continue
        z=json.loads(m.read_bytes())
        if z['lock']!=LOCK or z['file_key']!=k or z['extract']!=digest(p):raise ValueError('CHEOPS cache digest')
    return out
def visit(keys,ap):
    todo=pending(keys,ap);ret=Counter(local=len(keys)-len(todo))
    if not todo:return ret
    try:
        files=download(todo,ap)
    except Exception as err:
        if len(todo)>1:
            i=len(todo)//2
            return ret+visit(todo[:i],ap)+visit(todo[i:],ap)
        print('access failure',ap,todo,type(err).__name__,str(err)[:150],flush=True)
        ret['failed']+=1;return ret
    for key,b in files.items():
        try:
            raw,meta=decode(key,ap,b);p,m=paths(key,ap)
            put(p,raw);put(m,json.dumps(meta,indent=2,sort_keys=True).encode());ret['ok']+=1
        except Exception as err:
            print('decode failure',key,ap,type(err).__name__,str(err)[:120],flush=True)
            ret['failed']+=1
    return ret
def get_cheops(ap,only=(),limit=None):
    h,v,p,t=roster();groups=defaultdict(list)
    for k,r in v.items():
        a=int(r['tic'])
        if not only or a in only:groups[a].append(k)
    ordered=sorted(groups,key=lambda a:(float(h[a]['p_in'])/(max(.2,float(h[a]['span_hr'])/10)**.4),a))
    tasks=[groups[a][i:i+14]for a in ordered for i in range(0,len(groups[a]),14)][:limit]
    c=Counter()
    for j,keys in enumerate(tasks):
        check_space();c+=visit(keys,ap)
        if j%5==0 or j+1==len(tasks):print(now(),ap,j+1,len(tasks),c,flush=True)
        if c['failed']>20 and c['failed']>.1*sum(c.values()):raise IOError('too many failures')
    return c
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['default','rinf','tess','pilot'])
    p.add_argument('--tic',type=int,nargs='*')
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    if a.kind=='tess':get_tess()
    elif a.kind=='pilot':pilot()
    else:get_cheops(a.kind,a.tic,a.limit)
