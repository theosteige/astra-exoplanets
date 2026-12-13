"""Common time base and ephemeris masks. No reserve time series are used here."""
from pathlib import Path
from functools import lru_cache
from collections import defaultdict
from types import SimpleNamespace as Row
from datetime import date
import numpy as np
import gzip, json, io, math
from kb_fetch import K,read,digest,roster,LOCK,k2_paths,tess_base,RAW
from common import tau
from search import clean
from native import scale_sap
def finite(x):
    try:return float(x)
    except (TypeError,ValueError):return float('nan')
@lru_cache(None)
def star(e):
    q=dict(roster()[0][e]);q['tic']=int(q['tic']);q['epic']=e
    for k in ['teff','rad','mass','pmin','pmax','pgh','pmg','kepmag','tmag']:q[k]=float(q[k])
    q['tau']=float(tau(q['rad'],q['mass']))
    return Row(**q)
@lru_cache(None)
def original():
    a=defaultdict(list)
    for r in read(K/'k2_prior.csv'):
        p=finite(r['pl_orbper']);b=finite(r['pl_tranmid'])
        if .08<p<3000 and 2400000<b<2499999:
            a[int(r['epic'])].append(Row(p=p,e=b-2457000.,width=finite(r['pl_trandur']),name=r['pl_name'],dep=finite(r['pl_trandep'])*1.e4,rr=finite(r['pl_rade']),default=r['default_flag']=='1',confirmed=r['disposition']=='CONFIRMED'))
    return a
@lru_cache(None)
def reference():
    out=defaultdict(list);masks=defaultdict(list);seen=defaultdict(set)
    for r in read(K/'published.csv'):
        e=int(r['epic']);p=finite(r['p']);b=finite(r['e']);width=finite(r['width'])
        k=(round(p,7),round(b,4)if math.isfinite(b)else None)
        if k not in seen[e]:
            out[e].append((p,b,r['source']));seen[e].add(k)
        if r['source'] in ('k2','nasa_ps','nasa_toi','exo_toi','exo_ctoi') and .09<p<=1000. and math.isfinite(b):
            masks[e].append(Row(p=p,e=b,width=width,name=r['name']))
    return out,masks
@lru_cache(None)
def mask(e):
    # Retain distinct catalog epochs. Put NASA K2 defaults first when combining nearby solutions.
    arr=[]
    for x in sorted(original()[e],key=lambda r:(not r.default,not r.confirmed,not math.isfinite(r.width)))+reference()[1][e]:
        if any(abs(x.p/r.p-1.)<1.e-5 and abs(math.remainder(x.e-r.e,r.p))<.012 for r in arr):continue
        arr.append(x)
    return arr
def read_k2(p,kind):
    if kind=='sff':
        a=np.loadtxt(io.BytesIO(gzip.decompress(p.read_bytes())),delimiter=',',skiprows=1,usecols=(0,1))
        return a[:,0]-2167.,a[:,1]
    with np.load(p)as a:
        k=(a['SAP_QUALITY']==0)&np.isfinite(a['PDCSAP_FLUX'])&(a['PDCSAP_FLUX']>0)
        return a['TIME'][k].astype('d')-2167.,a['PDCSAP_FLUX'][k].astype('d')
def tess_path(q,s):
    p=tess_base(q,s)
    if p.is_file():return p
    for kind in ('spoc','tglc'):
        alt=RAW/kind/str(q)/p.name
        if alt.is_file():return alt
    return p
def load(e,unmask=0.,onlyk=False,allow_missing=False):
    h=star(e);st,k,t=roster()
    sc=mask(e);sff={};pdc={};raw={};tes={};provenance=[]
    for ep,c in k:
        if ep!=e:continue
        for kind,out in [('sff',sff),('pdc',pdc)]:
            m,p=k2_paths(e,c,kind)
            if not (m.exists() and p.exists()):
                if allow_missing:continue
                raise FileNotFoundError(p)
            rec=json.loads(m.read_bytes())
            assert rec['lock']==LOCK and rec['extract']==digest(p) and rec['epic']==e and rec['campaign']==c
            tx,y=read_k2(p,kind)
            v=clean(tx,y,h,sc,unmask)
            if v is not None:
                if not .019<v[2]<.024:
                    # Quality and prior-event masking may leave mostly gaps in a campaign.
                    # Resolve exposure cadence from adjacent samples, never from that gap median.
                    dif=np.diff(tx)
                    single=dif[(.019<dif)&(dif<.024)]
                    if len(single)<6:continue
                    v=(v[0],v[1],float(np.median(single)),v[3])
                out[200+c]=v
            provenance.append((kind,c,rec['sha256']))
    if not onlyk:
        for q,s in t:
            if h.tic!=q:continue
            p=tess_path(q,s)
            if not p.is_file():
                if p.with_suffix('.absent').exists() or allow_missing:continue
                raise FileNotFoundError(p)
            rec=json.loads(p.with_suffix('.json').read_bytes())
            assert rec['tic']==q and rec['sector']==s and digest(p)==rec['extracted_sha']
            with np.load(p)as a:
                for field,d in [('f',tes),('raw',raw)]:
                    v=clean(a['t'],a[field],h,sc,unmask)
                    if v is not None:d[s]=scale_sap(v,rec.get('crowd'))if field=='raw'else v
            provenance.append((rec['method'],s,rec['sha256']))
    # SFF and PDC are parallel reductions. They are never added together.
    return sff,pdc,tes,raw,provenance
@lru_cache(None)
def schedule():
    # MAST K2 field calendar, https://archive.stsci.edu/missions-and-data/k2/campaign-fields
    bounds={16:('2017-12-07','2018-02-25'),17:('2018-03-01','2018-05-08'),18:('2018-05-12','2018-07-02')}
    def btjd(x):return (date.fromisoformat(x)-date(2000,1,1)).days-5455.5
    out=defaultdict(list)
    for r in read(K/'k2.csv'):
        if r['role']!='reserve':continue
        # Skydex published a phase plot for EPIC 211407755 covering C5/C16/C18.
        if int(r['epic'])==211407755:continue
        c=int(r['product']);a,b=bounds[c]
        out[int(r['epic'])].append(Row(start=btjd(a)-.05,end=btjd(b)+1.05,sector=c+200,method='K2'))
    timetable={int(r['sector']):r for r in read('timetable.csv')}
    for r in read(K/'tess.csv'):
        if r['role']!='reserve':continue
        s=int(r['sector']);x=timetable[s]
        out[int(r['epic'])].append(Row(start=float(x['start']),end=float(x['end']),sector=s,method=r['method']))
    for r in read(K/'cheops.csv'):
        out[int(r['epic'])].append(Row(start=float(r['bjd_start'])-2457000.,end=float(r['bjd_end'])-2457000.,sector=100000+int(r['visit_id']),method='CHEOPS'))
    return out
