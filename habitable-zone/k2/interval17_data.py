"""Digest-checked offline comparison reader. No target retrieval routine."""
import numpy as np
from astropy.io import fits
from types import SimpleNamespace as NS
from interval17_plan import CAD
from interval17_guard import *
from interval17_quality import extract_status,read_status
BASE=1130799|8192|2048
RESET=524288|1048576
OPT=131072
MASK=262144
ANALOG=A/'single588_test'
POSITIVEDIR=Path('findings/twovisit/status')
TWO='7e395d43603039dd431254788f9a068c3578c8723ac91fcb2cdd9b27ec5326e0'
def links(e,c=17):
    v=str(e);a=f'c{c:02d}';url='https://archive.stsci.edu/'
    return {'FCOR':url+f'hlsps/everest/v2/{a}/{v[:4]}00000/{v[4:]}/hlsp_everest_k2_llc_{e}-{a}_kepler_v2.0_lc.fits',
         'K2SFF':url+f'hlsps/k2sff/{a}/{v[:4]}00000/{v[4:]}/hlsp_k2sff_k2_lightcurve_{e}-{a}_kepler_v1_llc-default-aper.txt',
         'mission':url+f'missions/k2/lightcurves/c{c}/{v[:4]}00000/{v[4:6]}000/ktwo{e}-{a}_llc.fits'}
def nearest(t,u):
    if not len(u):return np.zeros(len(t),int),np.full(len(t),1.e5)
    j=np.minimum(np.searchsorted(u,t),len(u)-1)
    j-=(j>0)&(np.abs(u[j-1]-t)<np.abs(u[j]-t))
    return j,u[j]-t
def sff(b):
    if not b.startswith(b'BJD - 2454833, Corrected Flux'):raise ValueError('Missing K2SFF column identifiers')
    a=np.fromstring(b.split(b'\n',1)[-1].replace(b'\n',b' ').strip().rstrip(b','),sep=',',dtype=float).reshape(-1,2)
    a=a[np.isfinite(a).all(axis=1)&(a[:,1]>0)]
    if len(a)<300 or np.any(np.diff(a[:,0])<=0):raise ValueError('Sparse or unordered K2SFF')
    return a[:,0],(a[:,1]/np.median(a[:,1])-1)*1.e6
def combine(e,c,t,y,q,sb,status):
    tf,qf=read_status(status);u,b=sff(sb)
    good=np.isfinite(t+y)&(y>0.)
    t=t[good];y=y[good];q=q[good]
    assert np.all(np.diff(t)>0) and np.all(np.diff(tf)>0)
    l,h={17:(3330,3435),5:(2295,2395),18:(3400,3505)}[c]
    for a in (t,tf,u):
        assert l<a[0]<a[-1]<h and abs(np.median(np.diff(a))-CAD)<1.e-4
    iq,dq=nearest(t,tf);isf,ds=nearest(t,u)
    both=(abs(dq)<.0001)&(abs(ds)<.0001)
    assert len(set(iq[both]))==sum(both)and len(set(isf[both]))==sum(both)
    flags=q|qf[iq]
    keep=both&((flags&(BASE|OPT))==0)
    jj=t[keep];f=(y[keep]/np.median(y[keep])-1.)*1.e6;s=b[isf[keep]]
    resets=np.unique(np.r_[tf[(qf&RESET)!=0],t[(q&RESET)!=0]])
    marks=np.unique(np.r_[tf[(qf&OPT)!=0],t[(q&OPT)!=0]])
    stats=dict(epic=e,campaign=c,fcor=len(t),status=len(tf),sff=len(u),matched=int(sum(both)),clean=int(sum(keep)),
       optimal_timeline=len(marks),strict_clean=int(sum(keep&((flags&MASK)==0))),reset_timeline=len(resets),
       fcor_opt=int(sum((q&OPT)!=0)),standard_opt=int(sum((qf&OPT)!=0)),status_extra=int(sum(both&((q&OPT)==0)&((qf[iq]&OPT)!=0))),
       max_difference=float(max(np.max(abs(ds[keep]),initial=0.),np.max(abs(dq[keep]),initial=0.))),
       start=float(tf[0]),end=float(tf[-1]),usable=bool(sum(keep)>=700 and np.ptp(jj)>38))
    return NS(epic=e,c=c,t=jj,f=f,s=s,reset=resets,marks=marks,flags=flags[keep],meta=stats)
def unpack(e,b):
    assert set(b)=={'FCOR','K2SFF','projection'}
    with fits.open(io.BytesIO(b['FCOR']),memmap=False)as hd:
        h=hd[0].header;w=hd[1].header;tab=hd[1].data
        if h.get('KEPLERID'):assert int(h['KEPLERID'])==e
        if h.get('CAMPAIGN'):assert int(h['CAMPAIGN'])==17
        assert int(w['BJDREFI'])==2454833 and w['TIMESYS']=='TDB'
        t=tab['TIME'].astype(float);y=tab['FCOR'].astype(float);q=tab['QUALITY'].astype(int)
    return combine(e,17,t,y,q,b['K2SFF'],b['projection'])
@lru_cache(None)
def authorized():
    if not __debug__:raise RuntimeError('Enable assertions')
    clearance()
    a={int(d['epic'])for d in rows(R/'comparisons.csv')if d['include']=='True'and d['role']=='analog'}
    assert len(a)==45 and not (a&set(TARGET+NEVER))
    assert digest(POSITIVEDIR.parent/'sha256.json')==TWO
    return a
def positive(e,c):
    authorized()
    if (e,c)not in POSITIVES:raise RuntimeError('No control allocation')
    a,=[i for i in controls()[2]if (int(i['epic']),int(i['campaign']))==(e,c)]
    p=A/a['archive']/f'{e}_{c}.npz';w=A/'train'/f'{e}_c{c}.txt.gz'
    assert digest(p)==a['packed'] and digest(p.with_suffix('.json'))==a['FCOR_receipt']
    sb=gzip.decompress(w.read_bytes());assert sha(sb)==a['SFF']and digest(w.with_suffix('.json'))==a['SFF_receipt']
    z=POSITIVEDIR/f'{e}_{c}.npz';m=json.loads((POSITIVEDIR.parent/'sha256.json').read_bytes())
    assert digest(z)==m[str(z)]
    with np.load(p,allow_pickle=False)as d:
        return combine(e,c,d['t'],d['f'],d['q'].astype(int),sb,z.read_bytes())
def analog(e):
    if e not in authorized():raise RuntimeError('Not a spent control')
    x,rec,pos=controls()
    v=[a for a in rec if int(a['epic'])==e]
    assert len(v)==3
    data={}
    for a in v:
        k=a['product'];p=ANALOG/f'{e}_c17_{k}.gz'
        if a['url']!=links(e)[k]:raise RuntimeError('Changed URL')
        b=gzip.decompress(p.read_bytes())
        assert len(b)==int(a['bytes'])and sha(b)==a['sha256']
        if k=='mission':
            data['projection'],_meta=extract_status(b,e)
        else:data[k]=b
    return unpack(e,data)
