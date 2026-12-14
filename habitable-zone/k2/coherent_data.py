"""Verify the 604 approved K2 discovery pairs and expose their time series."""
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import csv
import json
import sys
import numpy as np
from acquire import D,sha,sample,retrieve
from search import CAD,mad,series
from coherent_catalog import DEST
import everest_fetch
import continuation_fetch
import optics_fetch
import optics_timing as prior

ACTIVE=None


def offline(event,args):
    if event in ('socket.connect','socket.getaddrinfo'):
        raise RuntimeError('Only local discovery receipts are eligible')


def authorize(seal,local=True):
    global ACTIVE
    if not __debug__:raise RuntimeError('Use Python without optimization flags')
    if local:sys.addaudithook(offline)
    b=(DEST/'split.json').read_bytes()
    if sha(b)!=seal:raise ValueError('External design digest required')
    spec=json.loads(b)
    for name,digest in spec['inputs'].items():
        if sha(Path(name).read_bytes())!=digest:raise ValueError('Changed input '+name)
    ACTIVE=seal
    return spec


@lru_cache()
def roster():
    if not ACTIVE:raise RuntimeError('Design must be verified')
    parent=sample();selected={}
    spent={int(z['epic']) for z in csv.DictReader((DEST/'c16_inventory.csv').open())}
    for file in ('controls.csv','sample.csv'):
        for row in csv.DictReader((DEST/file).open()):
            e=int(row['epic']);r=parent[e]
            assert e not in selected and r.train==(5,18) and r.test==(16,)
            assert row['train']=='5 18' and row['test']=='16' and row['external_use']=='forbidden'
            control=row['role']=='positive_control'
            if control:
                assert e in spent and e in (212154564,212072539) and r.control
            else:
                assert e not in spent and min(float(row['C16_arcsec']),float(row['pair_arcsec']))>=105.
                assert row['c16_role']=='reserved'
            params=vars(r).copy()
            params.update(role=row['role'],source=row['source'])
            for k in ['r','t','mass','lum','prv','prg','pmg','pem','dur_h']:params[k]=float(row[k])
            selected[e]=SimpleNamespace(**params)
    assert len(selected)==302
    return selected


@lru_cache()
def expected():
    books=list(csv.DictReader((DEST/'products.csv').open()))
    rows={(int(q['epic']),int(q['campaign'])):q for q in books}
    assert len(books)==len(rows)==604 and set(rows)=={(e,c)for e in roster()for c in (5,18)}
    return rows


def original(e,c):
    # No path can be assembled before checking the supplied EPIC/campaign pair.
    if e not in roster() or c not in (5,18):
        raise ValueError('Outside the assigned C5 and C18 pair')
    r=roster()[e]
    row=expected()[e,c]
    assert row['role']==r.role and row['source']==r.source
    if r.source in ('everest','everest2'):
        module=everest_fetch if r.source=='everest' else continuation_fetch
        file,meta=module.source(e,c)
        with np.load(file,allow_pickle=False)as v:
            t,f,q=v['t'],v['f'],v['q'].astype(int)
    elif r.source=='optics':
        x,meta=optics_fetch.source(e,c,'FCOR')
        t,f,q=x['TIME'].astype(float),x['FCOR'].astype(float),x['QUALITY'].astype(int)
        valid=np.isfinite(t)&np.isfinite(f)&(f>0)
        t,f,q=t[valid],f[valid],q[valid]
    else:raise ValueError('Unrecognized source')
    assert meta['sha256']==row['FCOR'] and np.all(np.diff(t)>0)
    b,m=retrieve(e,c)
    assert sha(b)==row['SFF']==m['sha256']
    u,y=series(b)
    mask=(q&1130799)==0
    x,z=t[mask],(f[mask]/np.median(f[mask])-1.)*1e6
    assert len(x)>200 and len(u)>200 and max(abs(x[0]-u[0]),abs(x[-1]-u[-1]))<14.
    return dict(FCOR=(x,z),K2SFF=(u,y)),q[mask],t[(q&1572864)!=0]


def known_models(r,c,raw):
    # Rebuild timing solutions for these exact visits. No prior products are
    # imported beyond the catalog and the fixed K2-146 training correction.
    if r.role!='masked_prior':
        return [],[]
    t,y,sig=prior.signal(*raw['FCOR']);y=y.copy();models=[];rows=[]
    for z in prior.clocks(r,c,'inner_first'):
        if r.epic==prior.RES and c==5 and z['name']=='K2-146 c':
            m=prior.recover_grazing(t,y,sig,z)
        else:
            m=prior.fit(r,c,(t,y,sig),z)
        if m is None:continue
        models.append(m)
        if m['used']:
            dep,sn,_,_=prior.measure((t,y,sig),m)
            if sn>2.5:y+=prior.template(t,m)[0]*dep
        for tc,nom in zip(m['times'],m['nominal']):
            rows.append(dict(epic=r.epic,campaign=c,name=m['name'],period=m['period'],
                             predicted=nom,center=tc,duration=m['D'],fit_z=m['fit_z'],adjusted=m['used']))
    return models,rows


def scale(t,y):
    return max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))


def inputs(e):
    r=roster()[e]
    train={};fc=[];ss=[];log=[];masks=[]
    for c in r.train:
        raw,flags,reset=original(e,c)
        models,records=known_models(r,c,raw)
        masks.extend(records)
        streams={}
        for name,(t,y)in raw.items():
            keep=np.ones(len(t),bool)
            if name=='FCOR':
                keep&=(flags&(8192|2048))==0
            for m in models:
                # Always remove the fitted or catalog window. Never train a
                # new signal on in-transit residuals of a published clock.
                keep &= ~prior.template(t,m)[1]
            streams[name]=t[keep],y[keep]
            if name=='FCOR':q=flags[keep]
        t,f=streams['FCOR'];u,y=streams['K2SFF']
        assert len(t)>150 and len(u)>150
        i=np.clip(np.searchsorted(u,t),1,len(u)-1)
        i-=abs(t-u[i-1])<abs(t-u[i])
        shared=abs(t-u[i])<.0001
        assert len(set(i[shared]))==sum(shared)
        z=f.copy()
        z[shared]=.75*f[shared]+.25*y[i[shared]]
        train[c]=(t,z)
        gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
        fc.append((c,t,f,scale(t,f),np.unique(np.r_[reset,gaps]),q))
        ss.append((c,u,y,scale(u,y)))
        log.append(dict(epic=e,role=r.role,source=r.source,campaign=c,n_fcor=len(t),n_sff=len(u),
                        n_shared=sum(shared),n_models=len(models),first=t[0],last=t[-1],
                        sigma_fcor=fc[-1][3],sigma_sff=ss[-1][3]))
    return train,fc,ss,log,masks
