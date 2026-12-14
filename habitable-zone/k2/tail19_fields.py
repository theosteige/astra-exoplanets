"""Static Gaia DR4 neighborhood of the assigned K2 discovery candidates."""
import sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import host_cones as cones
from tail19_plan import DEST,sha,store

ASSIGNMENT='e043daa64210499346ca9e82201a1c514da52663639be8a550e755baa2064e0e'
OUT=DEST/'gaia'


def roster():
    p=DEST/'sample.csv'
    assert sha(p.read_bytes())==ASSIGNMENT
    v=pd.read_csv(p,dtype={'epic':str,'tid':str,'Gaia':str})
    v['ra']=v.ra16
    v['dec']=v.dec16
    return v


def collect(online):
    z=roster();frames=[]
    # Reuse the already queried cones for the two individually chosen systems.
    t=cones.roster()
    for i in range(0,len(t),cones.STEP):
        x=t.iloc[i:i+cones.STEP]
        if not x.epic.isin(z.epic).any():continue
        v=cones.get('g4',x,i,False)
        frames.append(v[v.epic.isin(z.epic)])
    seen=set(pd.concat(frames).epic)
    assert {'204414551','205530323'}<=seen
    targets=z[~z.epic.isin(seen)]
    OUT.mkdir(parents=True,exist_ok=True)
    cones.OUT=OUT
    for i in range(0,len(targets),cones.STEP):
        for attempt in range(3):
            try:
                x=targets.iloc[i:i+cones.STEP]
                v=cones.get('g4',x,i,online)
                break
            except Exception as e:
                if attempt==2 or not online:raise
                print(i,'retry',type(e).__name__,flush=True);time.sleep(3.)
        frames.append(v)
        print(i,len(v),v.epic.nunique(),flush=True)
        if online:time.sleep(.4)
    allfields=pd.concat(frames,ignore_index=True)
    assert not allfields.duplicated(['epic','source_id']).any()
    return z,allfields


if __name__=='__main__':collect('--retrieve'in sys.argv)
