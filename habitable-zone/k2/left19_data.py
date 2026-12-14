"""Open only the assigned first K2 campaign plus exact, spent positive controls."""
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace as NS
import json,sys,gzip,io,shutil,time
import numpy as np
import pandas as pd
from astropy.io import fits
from acquire import sha,stamp,session,A
from nearby_catalog import pin
from left19_plan import RUN,CONTROL,loc,cached,THESIS
from block19_catalog import read
from everest_prefix import prefix
from pdc import extract
from search import series,CAD,phase
from coherent_data import scale

ARCH=A/'left19'
FOLD=Path('findings/left19')
MASK=1130799|8192|2048
ROOT=None
TAGS=('FCOR','SFF','PDC')
BASE='https://archive.stsci.edu/'
assertion='Enable Python assertions'

def authorize(digest):
    global ROOT
    if not __debug__:raise AssertionError(assertion)
    b=(RUN/'registration.json').read_bytes()
    if sha(b)!=digest:raise ValueError('Wrong discovery SHA')
    q=json.loads(b)
    seal=json.loads((RUN/'seal.json').read_bytes())
    assert seal['registration_sha256']==digest
    for name,v in q['inputs'].items():
        if sha(Path(name).read_bytes())!=v:raise ValueError('Changed file '+name)
    ROOT=digest
    return q

@lru_cache()
def roster():
    if ROOT is None:raise ValueError('Verify discovery registration first')
    x=read(RUN/'sample.csv');w=read(RUN/'known.csv')
    assert sha((RUN/'sample.csv').read_bytes())=='d7738ad43d33cff761e27ed9ade2663198ff87886536a6612cd4f932add7d159'
    assert x.train.value_counts().to_dict()=={3:1,12:31} and set(x.test)=={19}
    assert x.loc[x.train.eq(3),'epic'].tolist()==['206483215']
    assert not x.epic.isin({'204489514','246023512','246049351'}).any()
    assert len(x)==32 and x.epic.is_unique and x.tid.is_unique
    assert (x.test>x.train).all()and (x.later=='reserved').all()and x.external_use.eq('forbidden').all()
    assert set(w.epic.astype(int))==set(CONTROL) and w.later.eq('forbidden').all()
    assert not set(x.epic)&set(w.epic)
    items={}
    for a in [*w.itertuples(index=False),*x.itertuples(index=False)]:
        r=NS(**a._asdict());r.epic=int(r.epic);r.tid=int(r.tid);c=int(r.train);r.train=(c,)
        assert (r.role=='positive_control'and CONTROL.get(r.epic)==c)or(r.role=='discovery'and r.epic not in CONTROL)
        items[r.epic]=r
    return items

@lru_cache()
def source():
    products=read(RUN/'products.csv')
    assert sha((RUN/'products.csv').read_bytes())=='7c86e33dff796e4c09cce2a2b1fe35241b5b9f617dbc8e83a4657ec0eda1dfad'
    assert len(products)==37 and products.epic.is_unique
    src={}
    for v in products.itertuples():
        e,c=int(v.epic),int(v.campaign)
        r=roster()[e]
        assert v.role==r.role and int(v.tid)==r.tid and r.train==(c,)
        assert all(getattr(v,tag)==uri for tag,uri in loc(e,c).items())
        src[e,c]=v
    return src

def allowed(e,c):
    if ROOT is None or (e,c)not in source():raise ValueError('Unassigned campaign')
    r=roster()[e]
    if r.train!=(c,) or (e not in CONTROL and c==r.test):raise ValueError('Holdout')
    return r,source()[e,c]

@lru_cache()
def clocks():
    d=read(RUN/'clocks.csv')
    assert len(d)==9 and set(d.epic.astype(int))==set(CONTROL) and int(d['mask'].sum())==3
    return d

def normalized(e,c,tag,b):
    if tag=='SFF':
        t,y=series(b);d=(t,y)
    elif tag=='FCOR':
        assert b==prefix(b)
        with fits.open(io.BytesIO(b),memmap=False)as h:
            a,f=h[0].header,h[1].header
            assert int(a.get('KEPLERID',e))==e and int(a.get('CAMPAIGN',c))==c
            assert f['BJDREFI']==2454833 and f['TIMESYS']=='TDB'
            z=h[1].data
            t=z['TIME'].astype(float);y=z['FCOR'].astype(float);q=z['QUALITY'].astype(np.int32)
            keep=np.isfinite(t)&np.isfinite(y)&(y>0.)
            d=t[keep],y[keep],q[keep].astype(int)
    elif tag=='PDC':
        payload,meta=extract(e,c,b)
        with np.load(io.BytesIO(payload),allow_pickle=False)as a:
            d={k:a[k].astype(int if k=='SAP_QUALITY'else float)for k in a}
    else:raise ValueError(tag)
    return d

def verified(e,c,tag,d):
    _,v=allowed(e,c)
    t=d['TIME']if tag=='PDC'else d[0];t=t[np.isfinite(t)]
    assert len(t)>250 and np.all(np.diff(t)>0) and t.min()>v.lower_bkjd and t.max()<v.upper_bkjd
    return len(t)

def spent(e,c,tag):
    _,v=allowed(e,c)
    p=cached(e,c)[tag]
    assert e in CONTROL and c==CONTROL[e]
    if not p.is_file():return None
    q=json.loads(p.with_suffix('.json').read_bytes())
    assert q['sha256']==getattr(v,tag+'_hash') and q['url']==getattr(v,tag)
    b=p.read_bytes()
    if tag=='SFF':
        b=gzip.decompress(b);assert sha(b)==q['sha256'];d=series(b)
    else:
        assert sha(b)==q['npz']==getattr(v,tag+'_npz')
        with np.load(io.BytesIO(b),allow_pickle=False)as h:
            if tag=='FCOR':d=h['t'],h['f'],h['q'].astype(int)
            if tag=='PDC':d={k:h[k].astype(int if k=='SAP_QUALITY'else float)for k in h}
    return d,dict(epic=e,campaign=c,product=tag,sha256=q['sha256'],url=q['url'],status='spent',
                  utc=q.get('utc',q.get('time')),size=q['size'],n=verified(e,c,tag,d))

def routes(u):
    assert u.startswith(BASE)
    v=u.replace(BASE+'hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/')
    v=v.replace(BASE+'missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
    assert v!=u
    return [u,v]

def access(e,c,tag,online=False):
    _,v=allowed(e,c)
    if tag not in TAGS:raise ValueError(tag)
    if e in CONTROL:
        z=spent(e,c,tag)
        if z is not None:return z
    src=getattr(v,tag);urls=routes(src)
    f=ARCH/f'{e}_{c}_{tag}.gz';m=f.with_suffix('.json')
    if m.is_file()and f.is_file():
        b=gzip.decompress(f.read_bytes());rec=json.loads(m.read_bytes())
        assert rec['sha256']==sha(b)and rec['registration']==ROOT and rec['url']in urls
        assert (rec['epic'],rec['campaign'],rec['product'])==(e,c,tag)
        if e in CONTROL:assert rec['sha256']==getattr(v,tag+'_hash')
        d=normalized(e,c,tag,b);assert verified(e,c,tag,d)==rec['n']
        return d,rec
    if not online:raise FileNotFoundError('No authorized local receipt '+str(m))
    if shutil.disk_usage('.').free<12.25*1024**3:raise OSError('Disk reserve')
    fail=[];begin=stamp()
    for i,u in enumerate(urls):
        try:
            cap=dict(FCOR=800000,SFF=600000,PDC=1400000)[tag]
            header={'Range':'bytes=0-'+str(cap-1)}if tag=='FCOR'else{}
            time.sleep(1.6)
            if shutil.disk_usage('.').free<12.25*1024**3+2**21:raise OSError('Disk reserve')
            with session().get(u,headers=header,stream=True,timeout=(8.,38.))as req:
                req.raise_for_status()
                if req.status_code==206:assert tag=='FCOR'and req.headers['Content-Range'].startswith('bytes 0-')
                b=req.raw.read(cap,decode_content=True)
            if tag=='FCOR':b=prefix(b)
            else:assert len(b)<cap
            break
        except Exception as ex:
            if 'Disk reserve'in str(ex):raise
            fail.append(dict(route=i,utc=stamp(),error=type(ex).__name__))
    else:raise OSError('Failed both authorized endpoints '+json.dumps(fail))
    if e in CONTROL:assert sha(b)==getattr(v,tag+'_hash')
    d=normalized(e,c,tag,b);n=verified(e,c,tag,d)
    rec=dict(epic=e,campaign=c,product=tag,sha256=sha(b),url=u,n=n,status='retrieved',size=len(b),
             start=begin,utc=stamp(),registration=ROOT,attempts=fail)
    pin(f,gzip.compress(b,compresslevel=4,mtime=0));pin(m,(json.dumps(rec)+'\n').encode())
    return d,rec

def clean(e,t):
    keep=np.ones(len(t),bool)
    if e in CONTROL:
        for row in clocks().itertuples():
            if int(row.epic)==e and row.mask:
                keep&=abs(phase(t,row.pl_orbper,row.epoch_bkjd))>.81*row.duration_d+CAD
    return keep

def inputs(e,c,online=False):
    r,v=allowed(e,c)
    data={};records=[]
    for tag in TAGS:
        try:
            d,m=access(e,c,tag,online)
            data[tag]=d;records.append(m)
        except (OSError,ValueError)as err:
            records.append(dict(epic=e,campaign=c,product=tag,utc=stamp(),url=getattr(v,tag),
                                status='failed',error=type(err).__name__,message=str(err)[:220]))
            if 'Disk reserve'in str(err):raise
    if any(k not in data for k in TAGS):return None,records
    t,f,q=data['FCOR'];u,y=data['SFF']
    z=data['PDC'];w=z['TIME'];p=z['PDCSAP_FLUX'];s=z['SAP_FLUX'];flags=z['SAP_QUALITY']
    fc_ok=((q&MASK)==0)&clean(e,t)
    ss_ok=clean(e,u)
    p_ok=np.isfinite(w)&np.isfinite(p)&(p>0.)&((flags&MASK)==0)&clean(e,w)
    sap_ok=np.isfinite(w)&np.isfinite(s)&(s>0.)&((flags&MASK)==0)&clean(e,w)
    jumps=t[(q&1572864)!=0]
    t,f,q=t[fc_ok],f[fc_ok],q[fc_ok]
    u,y=u[ss_ok],y[ss_ok]
    w,p=w[p_ok],p[p_ok]
    if min(len(t),len(u),len(w),sap_ok.sum())<350:return None,records
    f=(f/np.median(f)-1.)*1.e6;p=(p/np.median(p)-1.)*1.e6
    def matched(seq):
        j=np.clip(np.searchsorted(seq,t),1,len(seq)-1)
        j-=abs(seq[j-1]-t)<abs(seq[j]-t)
        overlap=abs(seq[j]-t)<.0001
        assert len(np.unique(j[overlap]))==sum(overlap)
        return j,overlap
    j,ss=matched(u);k,pd0=matched(w)
    if min(ss.sum(),pd0.sum())<250:return None,records
    gaps=.5*(t[:-1]+t[1:])[np.diff(t)>1.5*CAD]
    xx=z['TIME'][sap_ok];raw=s[sap_ok]
    raw=(raw/np.median(raw)-1.)*1.e6
    a=NS(e=e,c=c,fc=(t,f),ss=(u,y),pdc=(w,p),sap=(xx,raw),flags=q,
         breaks=np.unique(np.r_[jumps,gaps]),j=j,k=k,share_sff=ss,share_pdc=pd0,
         inventory=dict(epic=e,campaign=c,tier=r.tier,role=r.role,nf=len(t),ns=len(u),
            npdc=len(w),nraw=len(xx),ns_join=ss.sum(),np_join=pd0.sum(),
            sf=scale(t,f),ss=scale(u,y),sp=scale(w,p),first=t[0],last=t[-1]))
    return a,records

def signal(a,injection=None):
    def modify(pair):
        t,y=pair
        if injection is not None:y=y-injection(t)
        return t,y
    t,f=modify(a.fc);u,y=modify(a.ss);w,p=modify(a.pdc);r,s=modify(a.sap)
    mixed=f.copy()
    h=a.share_sff;mixed[h]+=.23*(y[a.j[h]]-f[h])
    h=a.share_pdc;mixed[h]+=.12*(p[a.k[h]]-f[h])
    channels=dict(FCOR=[(a.c,t,f,scale(t,f))],SFF=[(a.c,u,y,scale(u,y))],
                  PDC=[(a.c,w,p,scale(w,p))],SAP=[(a.c,r,s,scale(r,s))])
    fc=[channels['FCOR'][0]+(a.breaks,a.flags)]
    return (t,mixed),fc,channels

def restricted(a,r,inject=None):
    """Apply the symmetric matched-cadence gate *after* synthetic injections."""
    from tail19_quality import regular
    _,fc,ch=signal(a,inject)
    source,gate=regular(r,fc,ch['SFF'])
    if source is None:return None,gate
    _,fc,ss=source
    c,t,y,s,gaps,q=fc[0];_,u,f,b=ss[0]
    _,pt,py,pnoise=ch['PDC'][0];_,st,sy,snoise=ch['SAP'][0]
    j=np.arange(len(t),dtype=int)
    k=np.clip(np.searchsorted(pt,t),1,len(pt)-1)
    k-=abs(pt[k-1]-t)<abs(pt[k]-t)
    hit=abs(pt[k]-t)<.0001
    gate.update(matched_pdc=int(hit.sum()))
    if hit.sum()<400:return None,gate
    z=NS(e=r.epic,c=c,fc=(t,y),ss=(u,f),flags=q,breaks=gaps,pdc=(pt,py),sap=(st,sy),
         share_sff=np.ones(len(t),bool),share_pdc=hit,j=j,k=k,inventory=a.inventory.copy())
    z.inventory.update(filtered=len(t),matched_pdc=int(hit.sum()),sf=s,ss=b)
    return z,gate

def field(online=False):
    """Return only previously spent C12 FCOR and SFF, verifying both receipts."""
    if ROOT is None:raise ValueError('Registration not verified')
    spec=json.loads((RUN/'field_control.json').read_bytes())
    e,c=THESIS;r=NS(**spec)
    assert (e,c)==(r.epic,r.campaign)==(246049351,12)
    assert r.allowed==['FCOR','SFF'] and r.PDC=='forbidden'
    assert not (e,c)in source()
    m=r.receipt
    assert (m['epic'],m['campaign'])==(e,c)
    locs=loc(e,c)
    assert m['url_fcor']==locs['FCOR'] and m['url_sff']==locs['SFF']
    a=A/'tail19'/f'{e}_{c}.npz'
    if a.is_file():
        b=a.read_bytes()
        assert sha(b)==m['archive']
        with np.load(io.BytesIO(b),allow_pickle=False)as h:
            t=h['t'].astype(float);f=h['f'].astype(float);q=h['q'].astype(int);s=h['s'].tobytes()
        assert sha(s)==m['sff_sha']
        u,y=series(s)
    else:
        if not online:raise FileNotFoundError(a)
        data={}
        for tag in r.allowed:
            time.sleep(1.6)
            if shutil.disk_usage('.').free<12.25*1024**3+2**21:raise OSError('Disk reserve')
            headers={'Range':'bytes=0-749999','Accept-Encoding':'identity'}if tag=='FCOR'else {}
            with session().get(locs[tag],headers=headers,stream=True,timeout=(12,50))as resp:
                resp.raise_for_status();b=resp.raw.read(750000,decode_content=True)
            if tag=='FCOR':b=prefix(b)
            assert sha(b)==m[tag.lower()+'_sha']
            data[tag]=normalized(e,c,tag,b)
        t,f,q=data['FCOR'];u,y=data['SFF']
    assert min(t)>2885 and max(t)<3015 and min(u)>2885 and max(u)<3015
    jumps=t[(q&1572864)!=0];k=(q&MASK)==0
    t=t[k];f=f[k];q=q[k];f=(f/np.median(f)-1.)*1.e6
    gaps=.5*(t[:-1]+t[1:])[np.diff(t)>1.5*CAD]
    from tail19_quality import regular
    return r,regular(r,[(c,t,f,scale(t,f),np.unique(np.r_[jumps,gaps]),q)],[(c,u,y,scale(u,y))])
