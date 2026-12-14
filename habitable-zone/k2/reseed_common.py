"""Compare leading dimmings and brightenings with contemporaneous C5+C18 events.

Only previously released discovery visits enter these exploratory diagnostics.
Barycentric time stamps are aligned directly, so small direction-dependent
barycentric offsets remain. All reported ratios are descriptive.
"""
import sys,json
import numpy as np
import pandas as pd
from reseed_kernel import nested,event
from reseed_search import authorize,FOLD,DEST,sha,data,persist


def one(visit,t,d,sg):
    for left,right,x in visit.pieces:
        if left<=t<right:
            row=event(x,t,d,sg)
            if row:return row['z']


def main(seal):
    study=authorize(seal)
    packet=json.loads((FOLD/'scan.json').read_bytes())
    assert packet['lock']==seal
    for k,v in packet['files'].items():assert sha((FOLD/k).read_bytes())==v
    candidates=pd.read_csv(FOLD/'leaders.csv').rename(columns={'events':'group'})
    marks=pd.read_csv(FOLD/'events.csv.gz')
    keys=['epic','sign','group','rank']
    evt=marks[marks['mode']=='PDC'].merge(candidates[keys+['duration','period']],on=keys,how='inner',validate='many_to_one')
    products=pd.read_csv(DEST/'products.csv')
    channels={(a.epic,a.campaign):a.channel for a in products.itertuples()}
    events=list(evt.itertuples());comparators=[[]for _ in events]
    for target,r in study.items():
        if r.control:continue
        raw=data(target)
        streams={c:nested(v)for c,v in raw.items()}
        for j,h in enumerate(events):
            if h.epic==target:continue
            channel=channels[h.epic,h.camp];other=channels[target,h.camp]
            z=one(streams[h.camp],h.tc,h.duration,h.sign)
            if z is None or not np.isfinite(z):continue
            comparators[j].append((target,other,z))
    output=[]
    for h,options in zip(events,comparators,strict=True):
        channel=channels[h.epic,h.camp]
        row=dict(epic=h.epic,sign=h.sign,group=h.group,period=h.period,visit=h.camp,channel=channel,
                 cycle=h.cycle,tc=h.tc,duration=h.duration,z=h.z)
        for tag,values in [('field',options),('module',[m for m in options if (m[1]-1)//4==(channel-1)//4]),
                           ('channel',[m for m in options if m[1]==channel])]:
            row[tag+'_n']=len(values)
            if not values:continue
            z=np.asarray([m[2]for m in values]);idx=int(np.argmax(z))
            row.update({tag+'_'+k:v for k,v in dict(med=np.median(z),mean=np.clip(z,-3.,3.).mean(),
                  n_hi=sum(z>=3.),n_lo=sum(z<=-3.),extreme=z[idx],other=values[idx][0],
                  rank=(1+sum(z>=h.z))/(len(z)+1.)).items()})
        output.append(row)
    persist('coincident.csv.gz',output)
    print('Contemporaneous windows',len(output))


if __name__=='__main__':main(sys.argv[1])
