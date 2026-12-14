"""TESS-only and CHEOPS-seeded searches. Only the signed discovery schedules are unmasked."""
from ch_series import star,refs,C,read,roster,tess_curve
from ch_fetch import put,now
from ch_inventory import write
from common import flux_at
from deep_scan import trend
from late_kernel import dense
import importlib.util
_guided=importlib.util.spec_from_file_location("kb_guided_py","kb_guided.py")
_code=importlib.util.module_from_spec(_guided);_guided.loader.exec_module(_code)
paths=_code.paths
from types import SimpleNamespace as Row
from functools import lru_cache
from collections import defaultdict,Counter
import math,json,sys,argparse
import numpy as np
import triage,deep_rank
@lru_cache(None)
def schedule():
    s=defaultdict(list);tab={int(r['sector']):r for r in read('timetable.csv')}
    for v in read(C/'tess.csv'):
        if v['role']!='reserve':continue
        sec=int(v['sector']);z=tab[sec]
        s[int(v['tic'])].append(Row(start=float(z['start']),end=float(z['end']),sector=sec,method=v['method']))
    for v in read(C/'visits.csv'):
        if v['role']!='reserve':continue
        s[int(v['tic'])].append(Row(start=float(v['bjd_start'])-2457000.,end=float(v['bjd_end'])-2457000.,sector=100000+int(v['visit_id']),method='CHEOPS'))
    return s
def prior(t,r):
    link,tied=deep_rank.match(r,[(q.p,q.e,q.source)for q in refs()[2][t]])
    return link,bool(tied)
def forecast(t,r):
    return triage.forecast(Row(**r),schedule()[t])
def screen(r):
    return bool(r['n']>=2 and r['n2']>=2 and r['z']>=4.9 and r['drop']>=2.45 and r['qsum']>=.57*r['n'] and r['chi']<8. and r['worst']>=-1.65 and (r['n']>2 or r['worst']>=2.55))
def tess_rank(t,seq,raw,mode='dense'):
    if not seq:return [],0
    h=star(t);lo=max(5.,h.p_in*.98);hi=min(310.,1.02*h.p_out)
    if hi<=lo:return [],0
    span=h.tau*np.cbrt(np.sqrt(lo*hi))
    q={s:trend(v,span)for s,v in seq.items()}
    rows=dense(q,lo,hi,h.tau,(3.1/(109.08*h.rad))**2*1.e6,full=True)
    out=[]
    for r in rows:
        if not screen(r):continue
        x=Row(**r);a=triage.assess(seq,x)
        if not a or a['nvis']<2 or a['zc']<4.6 or a['leave']<2.35 or a['ntwo']<2:continue
        b=triage.assess(raw,x)
        g=dict(tic=t,host=h.name,mode=mode,**r,**a)
        note,tied=prior(t,g)
        visits=forecast(t,r)
        rp=109.08*h.rad*math.sqrt(g['depthgp']*1.e-6)
        g.update(known=note,tied=tied,rp=rp,flux=float(flux_at(x.p,h.rad,h.mass,h.teff)),visits=visits,ntest=len(visits),sap_z=b.get('zc',0.),sap_ll=b.get('dln_fixed',0.),sap_leave=b.get('leave',0.),sap_min=b.get('zmin',0.),sap_dep=b.get('depthgp',0.))
        g['score']=.55*a['zc']+.30*a['leave']+.15*g['sap_z']
        g['screen']=bool(not tied and .19<=rp<=2.66 and a['zc']>=5.5 and a['leave']>=3.0 and g['sap_z']>=3.65 and a['cover']>.64 and a['zmin']>-1.8 and min(a['dln_fixed'],g['sap_ll'])>0)
        out.append(g)
    return out,len(rows)
def signed_peaks():
    alt=defaultdict(list)
    for v in read(C/'peaks_rinf.csv'):alt[v['file_key'],v['sign']].append(v)
    agree=[]
    for v in read(C/'peaks_default.csv'):
        t=int(v['tic']);p=star(t);mid=float(v['mid']);h=float(v['hours'])
        same=[w for w in alt[v['file_key'],v['sign']]if abs(mid-float(w['mid']))*24<=.22*h and .6<float(w['hours'])/h<1.65]
        if not same:continue
        w=min(same,key=lambda a:abs(float(a['mid'])-mid))
        dep=float(v['depth']);dep2=float(w['depth']);rr=p.rad*109.08*math.sqrt(.5*(dep+dep2)*1.e-6)
        lo=max(float(v['pl']),float(w['pl']));hi=min(float(v['ph']),float(w['ph']))
        if hi<=lo:continue
        score=min(float(v['z']),float(w['z']));cover=min(float(v['cover']),float(w['cover']));wing=min(float(v['wing']),float(w['wing']))
        keep=bool(.16<=rr<=2.72 and score>=2.60 and cover>=.33 and wing>=.12 and .5<=dep/dep2<=2.)
        agree.append(dict(tic=t,file_key=v['file_key'],sign=int(v['sign']),mid=mid,hours=h,pl=lo,ph=hi,depth=.5*(dep+dep2),s_d=dep,p_d=dep2,s_sd=float(v['sd']),p_sd=float(w['sd']),s_z=float(v['z']),p_z=float(w['z']),floor=score,alt_mid=float(w['mid']),alt_hours=float(w['hours']),cover=cover,wing=wing,rp=rr,keep=keep))
    return agree
def guided(t,seq,raw,anchors):
    if not seq:return [],0
    h=star(t);out=[];n=0
    for v in anchors:
        for r in paths(seq,v):
            n+=1
            x=Row(**r);a=triage.assess(seq,x)
            if not a or a['zc']<2.2 or a['zmax']<1.75 or a['dln_fixed']<0.:continue
            # A predicted same-epoch TESS transit is the same event in another instrument.
            ev=json.loads(a['details']);other=[e for e in ev if e['n']!=0]
            if not other or max(e['z1']for e in other)<1.75:continue
            b=triage.assess(raw,x)
            g=dict(tic=t,host=h.name,mode='cheops',key=v['file_key'],**r,**a)
            note,tied=prior(t,g)
            visits=forecast(t,r)
            rp=109.08*h.rad*math.sqrt(g['depth']*1.e-6)
            g.update(known=note,tied=tied,rp=rp,flux=float(flux_at(x.p,h.rad,h.mass,h.teff)),visits=visits,ntest=len(visits),sap_z=b.get('zc',0.),sap_ll=b.get('dln_fixed',0.),sap_leave=b.get('leave',0.),sap_min=b.get('zmin',0.),sap_dep=b.get('depthgp',0.))
            g['score']=math.hypot(v['floor'],a['zc'])
            g['screen']=bool(not tied and .19<=rp<=2.60 and a['zc']>=3.25 and v['floor']>=3.1 and g['score']>=5.75 and g['sap_z']>=2.15 and a['cover']>.55 and a['zmin']>-1.8 and min(a['dln_fixed'],g['sap_ll'])>0)
            out.append(g)
    return out,n
def process(t,mode,anchors):
    seq=tess_curve(t);raw=tess_curve(t,raw=True)
    if mode=='dense':rows,n=tess_rank(t,seq,raw)
    else:rows,n=guided(t,seq,raw,anchors)
    return dict(tic=t,mode=mode,nsector=len(seq),sectors=sorted(seq),n=n,rows=rows)
def encode(r):return (json.dumps(r,indent=1,sort_keys=True,allow_nan=False)+'\n').encode()
def run(mode,only=(),resume=False):
    cand=defaultdict(list)
    if mode=='guided':
        allp=signed_peaks();write('agreement.csv',allp)
        for v in allp:
            if v['keep']:cand[v['tic']].append(v)
        print('anchors',sum(map(len,cand.values())),len(cand),flush=True)
    hosts=sorted((cand if mode=='guided'else roster()[0]),key=lambda t:(star(t).p_in,t))
    counts=Counter()
    for t in hosts:
        if only and t not in only:continue
        f=C/mode/(str(t)+'.json')
        if resume and f.is_file():r=json.loads(f.read_bytes())
        else:r=process(t,mode,cand.get(t,[]));put(f,encode(r))
        counts.update(dict(hosts=1,trials=r['n'],refined=len(r['rows']),screen=sum(y['screen']for y in r['rows']),forecast=sum(y['screen']and y['ntest']>0 for y in r['rows'])))
        if counts['hosts']%10==0 or t==hosts[-1]:print(now(),mode,counts,flush=True)
if __name__=='__main__':
    if (C/'prospective/freeze.json').is_file():raise RuntimeError('frozen')
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['dense','guided']);p.add_argument('--tic',nargs='*',type=int);p.add_argument('--resume',action='store_true');a=p.parse_args();run(a.mode,a.tic,a.resume)
