"""Newer static exclusions in force before the final measurement lock."""
from pathlib import Path
import pandas as pd,numpy as np
from interlock_history import ROOT,GUARD,R,sha,keep,blob
from interlock_field import positions,sep
from block19_catalog import emit
from compacts_headers import rows
from interlock_static import load
src=Path('../outer/ropes/stars.csv')
expected='5369b12e633ea3f8800a0cb84d84e5a81721e54f7d69f514bcb3975198d49f13'
def stage():
    assert sha(src.read_bytes())==expected
    d=pd.read_csv(src,dtype={'source_id':str,'tic':str},usecols=['tic','source_id','ra16','dec16','pmra','pmdec'])
    emit(R/'supplement.csv',d)
def check(write=False):
    a=load('strata')
    b=pd.read_csv(R/'supplement.csv',dtype={'source_id':str,'tic':str})
    assert len(a)==151 and set(b.tic)=={'39554091','265373654'}
    assert not set(a.tid)&set(b.tic)and not set(a.Gaia)&set(b.source_id)
    out=[]
    for p in [a,b]:
        out.append([positions(p.ra16,p.dec16,p.pmra.fillna(0.),p.pmdec.fillna(0.),k)for k in (-17.5,-16.,0.,1.5,6.5,11.,13.)])
    d=min(sep(x[:,None,:],y[None,:,:]).min()for x in out[0]for y in out[1])
    assert d>410.
    info=dict(source='outer/ropes/stars.csv',sha256=expected,n_input=len(a),n_extra=len(b),epochs=49,minimum=round(d,4))
    if write:keep(R/'supplement.json',blob(info))
    assert (R/'supplement.json').read_bytes()==blob(info)
    print('Newer directions',d,flush=True)
if __name__=='__main__':stage();check(True)
