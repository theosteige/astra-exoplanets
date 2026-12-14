"""C5 and C18 timing-artifact diagnostics for two already sealed clocks."""
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from coherent_data import authorize,inputs,roster
from coherent_stress import SEAL
from precision_stress import fit
from acquire import D,sha
from nearby_catalog import pin
from search import CAD

LOCKS={211718187:'80b7e68d2aa33f5fd77b4c113bb6bdcbf4feab3be691729d95787f1c5d7579e0',
       211410771:'e0e3621bc3084b8b44a8981ad494f68e7da5d83733d8f5277a1b689fef873c54'}
ROOT=Path('findings/coherent')
DEST=ROOT/'control_tests'
SHIFTS=np.array([-50,-39,-31,-24,-18,-12,0,12,18,24,31,39,50])


def export(key,rows,zip=False):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.10g',lineterminator='\n').encode()
    if zip:pin(DEST/(key+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(DEST/(key+'.csv'),b)


def context():
    out=[]
    for e,digest in LOCKS.items():
        folder=ROOT/str(e)
        seal=folder/'c16/seal.json'
        assert sha(seal.read_bytes())==digest
        meta=(folder/'c16/registration.json').read_bytes()
        assert sha(meta)==json.loads(seal.read_bytes())['registration_sha256']
        q=json.loads(meta)
        assert q['epic']==e and q['campaign']==16
        c=q.get('clock',q.get('clocks'))
        f=folder/'forecast.csv';assert sha(f.read_bytes())==q['inputs'][str(f)]
        for row in pd.read_csv(f).to_dict('records'):
            if row['campaign']not in (5,18):continue
            j=row.get('cycle',row.get('half_index'))
            kind='extra' if row.get('class_')=='short_only'else'main'
            out.append(dict(target=e,campaign=row['campaign'],cycle=j,kind=kind,time=row['median'],d=c['duration_d']))
    return out


def test_inputs(cases):
    fields=roster()
    coords={e:np.array([float(r.ra),float(r.dec)])for e,r in fields.items()}
    labels={(r.epic,r.code):r.channel for r in pd.read_csv(D/'pdc_inputs.csv').itertuples()}
    events=[];tallies=[]
    for index,(e,r) in enumerate(fields.items()):
        if r.role=='positive_control':continue
        _,fc,ss,_,_=inputs(e)
        local=[]
        for (c,t,y,s,gap,q),(cc,v,f,z) in zip(fc,ss):
            assert c==cc and c in (5,18)
            k=q==0
            for item in cases:
                if c!=item['campaign']:continue
                host=item['target']
                delta=coords[host]-coords[e]
                sep=3600.*np.hypot(delta[0]*np.cos(np.deg2rad(coords[e][1])),delta[1])
                if e!=host and sep<=105.:continue
                ch=labels.get((e,c),-1)
                same=ch==labels[host,c]
                for source,u,o,sc in [('FCOR',t[k],y[k],s),('SFF',v,f,z)]:
                    for shift in (SHIFTS if source=='FCOR'else (0,)):
                        a=fit(u,o,sc,item['time']+shift*CAD,item['d'],1,1,3.)
                        if a is None:continue
                        row=dict(epic=e,**item,source=source,shift=shift,channel=ch,
                                 same_channel=same,sep=sep,depth=a['depth'],err=a['error'],z=a['z'],support=a['support'])
                        local.append(row)
                        if shift==0:events.append(row)
        x=pd.DataFrame(local)
        for key,b in x.groupby(['target','source','kind','shift']):
            w=b.err.to_numpy()**-2
            v=np.dot(b.depth,w)/np.sqrt(w.sum())
            tallies.append(dict(target=key[0],epic=e,source=key[1],kind=key[2],shift=key[3],
                    n=len(b),z=v,minimum=b.z.min(),maximum=b.z.max(),same_channel=b.same_channel.all()))
        if index%50==0:print('Discovery only',index,flush=True)
    return pd.DataFrame(events),pd.DataFrame(tallies)


def describe(table,keys):
    rows=[]
    for k,x in table.groupby(keys):
        anchor=k[0]
        obs=x[x.epic==anchor]
        peers=x[x.epic!=anchor]
        for block,y in [('all',peers),('same',peers[peers.same_channel])]:
            if len(y)==0:continue
            z=y.z.to_numpy()
            h=float(obs.z.iloc[0])if len(obs)else np.nan
            med=np.median(z)
            row=dict(zip(keys,k))
            rows.append(dict(**row,group=block,peers=len(z),target_z=h,median=med,
                        robust_width=np.median(abs(z-med))*1.4826,lower_tail=(z<=-2.).sum(),upper_tail=(z>=2.).sum(),
                        highest=max(z),lowest=min(z),at_least_target=int((z>=h).sum())if np.isfinite(h)else None))
    return pd.DataFrame(rows)


def run():
    authorize(SEAL)
    cases=context()
    assert len(cases)==10
    ev,st=test_inputs(cases)
    assert set(ev.campaign)=={5,18}
    assert len(set(st.epic))==300
    export('events',ev,True);export('stacks',st,True)
    per=describe(ev,['target','source','campaign','kind','cycle'])
    stack=describe(st,['target','source','kind','shift'])
    export('per_event',per);export('combined',stack)
    print(stack.query('kind=="main" and shift==0')[['target','source','group','peers','target_z','median','robust_width','lower_tail','upper_tail','highest','lowest']].round(3).to_string(index=False))


if __name__=='__main__':run()
