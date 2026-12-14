"""Receipt-only one-campaign search with signed controls and independent resets."""
import csv
import gzip
import math
from pathlib import Path
import sys
import time
from types import SimpleNamespace
import numpy as np
import pandas as pd
from acquire import D
from nearby_catalog import pin
from continuation_search import compare
from reset_guard import all_windows
from search import scan as paired
from singlefold_data import authorize,inputs,roster,scale
from singlefold_kernel import CAD,RETAIN,base,limits,mock,phase,search,shape

OUT=Path('findings/singlefold')


def matches(v,p,e,d):
    return (abs(v['period']/p-1.)<.003 and
            max(abs(phase(v[k],p,e))for k in ('first','last'))<.68*d)


def controls(r,hits,fc,ss):
    rows=[]
    for row in csv.DictReader((D/'history.csv').open()):
        if int(row['epic'])!=r.epic or row['default_flag']!='1':continue
        p=float(row['pl_orbper']);e=float(row['pl_tranmid'])-2454833.
        d=float(row['pl_trandur'] or(.84*r.dur_h*(p/r.prg)**(1./3.)))/24.
        ref=dict(epic=r.epic,name=row['pl_name'],period=p,epoch=e,duration=d)
        for sg,label in ((1,'dip'),(-1,'rise')):
            same=[v for v in hits if v['sign']==sg and matches(v,p,e,d)]
            ref[label+'_rank']=min((v['rank']for v in same),default=None)
            ref[label+'_value']=max((v['rating']for v in same),default=None)
        first=e+math.ceil((fc[0][1][0]-e)/p)*p
        last=e+math.floor((fc[0][1][-1]-e)/p)*p
        v=dict(first=first,last=last,period=p,sign=1,duration=d)
        g,_=all_windows(fc,v)
        ref['reset_z']=g.get('z1')
        check,_=compare(dict(FCOR=[fc[0][:4]],SFF=ss),v,dict(rp=0.,flux=0.,z1=0.),r)
        for name in ('FCOR_z','SFF_z'):ref[name]=(check or {}).get(name)
        rows.append(ref)
    return rows


def calibration(train,r):
    rng=np.random.default_rng(601000000+r.epic)
    t,y=train
    lo=max(4.,1.01*r.prv);hi=min(np.ptp(t)*.315,.96*r.pem)
    if lo>=hi:hi=min(np.ptp(t)*.39,.96*r.pem)
    if lo>=hi:raise ValueError('insufficient calibration baseline')
    p=np.exp(rng.uniform(np.log(lo),np.log(hi)))
    epoch=t[0]+p*rng.random()
    d=r.dur_h/24.*(p/r.prg)**(1./3.)*rng.uniform(.56,1.03)
    h=shape(phase(t,p,epoch),d)
    wanted=[6.,7.5,9.,11.][r.epic%4]
    depth=min(30000.,wanted*scale(t,y)/max(np.sqrt(h@h),.001))
    earlier=SimpleNamespace(**vars(r));earlier.pmin,earlier.pmax=limits(t,r)
    rows=[]
    for sg in (1,-1):
        injected=(t,y-sg*depth*h)
        dense,_=search(injected,r)
        old=paired([(r.train[0],base(*injected))],earlier,ns=60,top=RETAIN)
        a=dict(epic=r.epic,sign=sg,campaign=r.train[0],period=p,epoch=epoch,duration=d,
               desired=wanted,depth=depth,achieved=depth*np.sqrt(h@h)/scale(t,y))
        for method,hits in [('fold',dense),('seed',old)]:
            right=[v for v in hits if v['sign']==sg and matches(v,p,epoch,d)and v.get('nev',3)>=3]
            reverse=[v for v in hits if v['sign']==-sg and matches(v,p,epoch,d)and v.get('nev',3)>=3]
            a[method+'_rank']=min((v['rank']for v in right),default=None)
            a[method+'_wrong']=len(reverse)
        rows.append(a)
    return rows


def check(v,r,fc,ss):
    key=dict(epic=r.epic,tid=r.tid,sign=v['sign'],p=v['period'],first=v['first'],d=v['duration'],
             seed_rank=v['rank'],ratio=v['ratio'],flux=v['flux'],cycles=v['cycles'],folded=v['z'],
             rating=v['rating'],odd=v['odd'],weakest=v['weakest'],accepted=False)
    g,_=all_windows(fc,v)
    if not g:return dict(**key,status='missing reset'),[]
    rp=r.r*109.076*math.sqrt(max(0.,g['depth1'])*1.e-6)
    guard=dict(rp=rp,flux=v['flux'],z1=g['z1'])
    q,events=compare(dict(FCOR=[fc[0][:4]],SFF=ss),v,guard,r)
    if not q:return dict(**key,status='missing comparison'),[]
    key.update({k:z for k,z in q.items()if not k.startswith('PDC_')})
    key.update(reset_drop=g['drop1'],reset_chi=g['chi1'],reset_ratio=g['ratio1'],
               flagged=g['severe_flag'],largest=g['max_single'],n_reset=g['with_reset'])
    rank=.41*v['rating']+.35*q['score']+.24*(.56*g['z1']+.44*g['drop1'])
    rank-=.4*max(0.,math.sqrt(g['chi1'])-1.55)+.15*g['severe_flag']
    accept=(.2<rp<=2.74 and .34<=v['ratio']<=1.37 and .93*r.prv<v['period']<1.05*r.pem and
            q['n']>=3 and q['FCOR_z']>=5.05 and q['minimum']>=3.65 and g['z1']>=3.8 and
            q['drop']>=1.85 and g['drop1']>=1.47 and g['max_single']<=.82 and
            q['worst_chi']<=6.25 and g['chi1']<=8.25 and abs(v['odd'])<3.25)
    key.update(status='fitted',rank_score=rank,accepted=bool(accept))
    return key,events if accept else []


def save(name,rows):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.10g',lineterminator='\n').encode()
    if name in ('trials','tests','events','grid'):
        pin(OUT/(name+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(OUT/(name+'.csv'),b)


def run():
    start=time.monotonic()
    OUT.mkdir(exist_ok=True,parents=True)
    save('mocks',mock())
    grid=[];trials=[];tests=[];known=[];injected=[];events=[];ledger=[]
    for j,(e,r)in enumerate(roster().items()):
        train,fc,ss,meta=inputs(e,r.train[0])
        ledger.append(meta)
        h,s=search(train,r)
        grid.extend(dict(epic=e,**x)for x in s)
        trials.extend(dict(epic=e,**x)for x in h)
        if r.role=='positive_control':
            rows=controls(r,h,fc,ss)
            known.extend(rows)
            for v in rows:print('Control',v['name'],v['dip_rank'],v['rise_rank'],flush=True)
            continue
        count={1:0,-1:0}
        for v in h:
            if (v['z']<4.7 or v['rating']<4.23 or v['drop']<1.65 or
                not .15<=v['radius']<=3.05 or not .32<=v['ratio']<=1.42):continue
            if count[v['sign']]>=5:continue
            count[v['sign']]+=1
            item,ev=check(v,r,fc,ss)
            tests.append(item);events.extend(ev)
            if item['accepted']and item['rank_score']>5.10:
                print('Lead',e,v['sign'],*[round(item[k],4)for k in ('p','rp','flux','rank_score','FCOR_z','SFF_z')],flush=True)
        if e%13==0:injected.extend(calibration(train,r))
        if(j+1)%25==0:print('Completed',j+1,len(roster()),'after',round(time.monotonic()-start,2),'s',flush=True)
    kept=[];seen=set()
    for v in sorted([x for x in tests if x['accepted']],key=lambda z:(-z['rank_score'],z['epic'])):
        key=v['epic'],v['sign']
        if key not in seen:kept.append(v);seen.add(key)
    assert len(ledger)==643 and len(injected)==122 and len(known)==4
    for name,rows in [('inventory',ledger),('trials',trials),('tests',tests),('grid',grid),
                      ('leaders',kept),('events',events),('injections',injected),('controls',known)]:
        save(name,rows)
    print('Completed',len(trials),'seeds,',len(tests),'fits,',len(kept),'leaders across both signs',flush=True)


if __name__=='__main__':
    authorize(sys.argv[1]);run()
