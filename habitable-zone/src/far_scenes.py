"""Static scenes and late-sector geometry for the 26 signed distant-star clocks.

This module reads only earlier survey products, pointing metadata, static sky
catalogues and instrument calibrations. No time-domain test requests.
"""
from pathlib import Path
from unittest.mock import patch
import time, sys, json, math
import pandas as pd
import numpy as np
import far_shape as shape
from far_search import fd,verify,LOCK,RPT
import frontier_scenes as scene
import frontier_release as prev
from frontier_scenes import xp
TOP=fd.TOP
HERE=fd.D/'prospective'
FIELDS=HERE/'fields'
def save(p,o):
    p.parent.mkdir(exist_ok=True,parents=True)
    fd.put(p,fd.fixed(o))
def read(p):
    return json.loads(p.read_bytes())
def choices():
    a=pd.read_csv(RPT/'deep.csv.gz').copy()
    assert len(a)==26 and (a.sign==1).sum()==12 and a.tic.nunique()==21
    assert not a.duplicated(['tic','sign','kind','rank']).any()
    a['index_']=np.arange(1,len(a)+1)
    roster,early=verify()
    a['source_id']=a.tic.map({k:str(v.source_id)for k,v in roster.items()})
    assert a.source_id.nunique()==21 and a.source_id.notna().all()
    return a
def roster():
    f=choices()
    a=pd.read_csv(fd.D/'stars.csv',dtype={'source_id':str,'tm':str})
    z=a.merge(f[['tic','order','source_id']].drop_duplicates(),validate='one_to_one')
    assert len(z)==21
    # GAVO coordinates are ICRS epoch 2016. The original TIC RA/Dec are J2000.
    z['ra']=z.ra16;z['dec']=z.dec16
    return z.sort_values('order')
def geometry():
    d=roster()
    m=pd.read_csv(fd.D/'roles.csv')
    _,early=verify()
    jobs=[]
    for r in d.itertuples(index=False):
        v=m[m.tic==r.tic]
        assert (v.order==r.order).all() and set(v.role)=={'early','closed'}
        assert set(early[r.tic])==set(v[v.role=='early'].sector)
        for q in v.loc[v.role=='closed'].sort_values('sector').itertuples():
            assert q.sector>max(early[r.tic]) and q.sector not in early[r.tic]
            dt=(q.midpoint+2457000.-2457389.)/365.25
            ra=(r.ra+dt*r.pmra/3.6e6/math.cos(math.radians(r.dec)))%360.
            dec=r.dec+dt*r.pmdec/3.6e6
            url=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={dec:.8f}&x=13&y=13&units=px&sector={q.sector}'
            jobs.append(dict(tic=r.tic,source_id=str(r.source_id),order=r.order,ra=ra,dec=dec,sector=q.sector,
               camera=q.camera,ccd=q.ccd,col=q.col,row=q.row,midpoint=q.midpoint,role='reserve',url=url))
    assert len(jobs)==len(set((r['tic'],r['sector']) for r in jobs))==276
    return jobs

def fields():
    FIELDS.mkdir(exist_ok=True,parents=True)
    with patch.object(scene,'FIELDS',FIELDS):
        for i,r in enumerate(roster().itertuples(index=False)):
            try:
                q=scene.catalog(r)
                print(i,r.tic,q['rows'],flush=True)
            except Exception as e:
                print('unavailable',r.tic,str(e)[:220],flush=True)
                if i==0 or '429'in str(e):raise
            time.sleep(1.4)

def instrument():
    jobs=geometry();p={}
    for i,r in enumerate(jobs):
        _,b=xp.response(r)
        key=f"{r['tic']}/{r['sector']}"
        p[key]=b
        if i%25==0:print(i,key,flush=True)
        time.sleep(.20)
    save(HERE/'instrument.json',p)
    save(HERE/'access.json',jobs)
    print('verified jobs',len(p))
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='models':instrument()
    elif sys.argv[1]=='fields':fields()
    else:print(len(geometry()))

