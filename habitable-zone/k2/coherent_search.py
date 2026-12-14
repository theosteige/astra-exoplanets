"""Discovery-only K2 two-campaign folded scan and consistency checks."""
from pathlib import Path
import csv
import gzip
import math
import sys
import time
import numpy as np
import pandas as pd
from coherent_kernel import search,phase,shape,base
from coherent_data import D,inputs,roster,authorize
from search import scan as pairscan
from reset_guard import all_windows
from continuation_search import compare
from nearby_catalog import pin

OUT=Path('findings/coherent')


def matches(v,period,epoch,duration):
    if abs(v['period']/period-1.)>=.0025:return False
    return all(abs(float(phase(t,period,epoch)))<duration for t in (v['first'],v['last']))


def clocks(hits):
    for x in hits:
        x['first']=x['epoch']
        x['last']=x['epoch']+x['period']*x['cycles']


def controls(r,hits):
    rows=[]
    for v in csv.DictReader((D/'history.csv').open()):
        if int(v['epic'])!=r.epic or v['default_flag']!='1'or not v['pl_orbper'] or not v['pl_tranmid']:continue
        epoch=float(v['pl_tranmid'])
        if epoch>2.e6:epoch-=2454833
        p=float(v['pl_orbper'])
        row=dict(epic=r.epic,name=v['pl_name'],p=p,epoch=epoch)
        for sign,label in ((1,'dim'),(-1,'bright')):
            q=[h for h in hits if h['sign']==sign and matches(h,p,epoch,h['duration'])]
            row[label+'_matches']=len(q)
            row[label+'_score']=max((u['rating']for u in q),default=np.nan)
        rows.append(row)
    return rows


def calibration(train,r):
    rng=np.random.default_rng(416000000+r.epic)
    lo=max(4.,.99*r.prv);hi=min(54.,.95*r.pem)
    if hi<=lo:raise ValueError('injection outside search')
    p=np.exp(rng.uniform(np.log(lo),np.log(hi)))
    epoch=train[5][0][0]+p*rng.random()
    d=r.dur_h/24.*(p/r.prg)**(1./3.)*rng.uniform(.6,1.03)
    scale=[]
    for t,y in train.values():
        dy=np.diff(y)[np.diff(t)<.031]
        scatter=max(8.,1.04836*np.median(np.abs(dy-np.median(dy))))
        scale.append(np.sum((shape(phase(t,p,epoch),d)/scatter)**2))
    # Requested S/N is the white-noise, exactly observed idealization.
    # A cap prevents extreme single-event injections if coverage is poor.
    desired=[8.,10.,12.][r.epic%3]
    depth=min(.04e6,desired/max(1.e-8,np.sqrt(sum(scale))))
    rows=[]
    for sign in (1,-1):
        inj={c:(t,y-sign*depth*shape(phase(t,p,epoch),d)) for c,(t,y)in train.items()}
        h,_=search(inj,r)
        clocks(h)
        # Compare the older single-peak seeding algorithm on the exact
        # same mixed data stream. Its period bounds are aligned to the new scan.
        from types import SimpleNamespace
        old=SimpleNamespace(**vars(r))
        old.pmin=max(3.,.87*r.prv);old.pmax=min(73.,1.09*r.pem)
        previous=pairscan([(c,base(*inj[c]))for c in (5,18)],old,ns=60,top=20)
        row=dict(epic=r.epic,sign=sign,p=p,tc=epoch,d=d,depth=depth,wanted=desired,
                 ideal=depth*np.sqrt(sum(scale)),ideal5=depth*np.sqrt(scale[0]),ideal18=depth*np.sqrt(scale[1]))
        for key,ll in [('fold',h),('pair',previous)]:
            good=[v for v in ll if v['sign']==sign and matches(v,p,epoch,d)]
            row[key+'_match']=len(good)>0
            row[key+'_rank']=min((v['rank']for v in good),default=np.nan)
        rows.append(row)
    return rows


def ranksign(rows,tag,campaign):
    z=[q for q in rows if q['source']==tag and q['campaign']==campaign]
    if not z:return np.nan
    w=np.array([q['err']**-2 for q in z]);dep=np.array([q['depth']for q in z])
    return float(dep@w/np.sqrt(w.sum()))


def follow(r,v,fc,ss):
    key=dict(epic=r.epic,tid=r.tid,role=r.role,sign=v['sign'],seed_rank=v['rank'],
             p=v['period'],first=v['epoch'],d=v['duration'],cycles=v['cycles'],profile=v['rating'],
             folded=v['z'],fa=v['z5'],fb=v['z18'],nominal=v['radius'],ratio=v['ratio'],flux=v['flux'],
             accepted=False)
    g,guards=all_windows(fc,v)
    if not g:return dict(**key,status='missing reset fits'),[]
    rp=r.r*109.076*math.sqrt(max(0.,g['depth1'])*1.e-6)
    base=dict(rp=rp,flux=v['flux'],z1=g['z1'])
    pair,ev=compare(dict(FCOR=[u[:4] for u in fc],SFF=ss),v,base,r)
    if not pair:return dict(**key,status='unpaired'),[]
    for name in list(pair):
        if name.startswith('PDC_'):del pair[name]
    key.update(pair)
    for name in ('FCOR','SFF'):
        for c in (5,18):
            key[name+str(c)]=ranksign(ev,name,c)
    worst=np.min([key[n] for n in ('FCOR5','FCOR18','SFF5','SFF18')])
    rank=.39*v['rating']+.36*pair['score']+.25*(.55*g['z1']+.45*g['drop1'])
    rank-=.35*max(0.,math.sqrt(g['chi1'])-1.7)
    accept=(.20<rp<=2.72 and .34<=v['ratio']<=1.35 and .93*r.prv<v['period']<1.05*r.pem and
            g['z1']>=3.55 and g['drop1']>=1.20 and g['max_single']<=.83 and
            pair['minimum']>=3.60 and pair['FCOR_z']>=5.2 and pair['drop']>=1.70 and
            worst>=.85 and pair['worst_chi']<=6.25 and g['chi1']<=8.25)
    key.update(status='fitted',accepted=bool(accept),rank_score=rank,visit_min=worst,
               reset_drop=g['drop1'],reset_chi=g['chi1'],reset_ratio=g['ratio1'],
               flagged=g['severe_flag'],largest=g['max_single'],n_reset=g['with_reset'])
    return key,ev if accept else []


def save(file,rows,compact=False):
    raw=pd.DataFrame(rows).to_csv(index=False,float_format='%.10g',lineterminator='\n').encode()
    if compact:
        pin(OUT/(file+'.csv.gz'),gzip.compress(raw,compresslevel=6,mtime=0))
    else:pin(OUT/(file+'.csv'),raw)


def run():
    start=time.monotonic()
    OUT.mkdir(exist_ok=True,parents=True)
    primary=[];events=[];tests=[];masks=[];ledgers=[];injections=[];known=[];tiles=[]
    for i,(e,r)in enumerate(roster().items()):
        train,fc,ss,q,ex=inputs(e)
        ledgers+=q;masks+=ex
        positive=r.role=='positive_control'
        h,stats=search(train,r,testing=positive)
        clocks(h)
        tiles.extend(dict(epic=e,**z)for z in stats)
        primary.extend(dict(epic=e,**v)for v in h)
        if positive:
            known+=controls(r,h)
            print('Control',e,known[-1],flush=True)
            continue
        counts={}
        for v in h:
            if (v['rating']<4.40 or v['z']<4.85 or v['drop']<1.65 or
                not .16<=v['radius']<=3.05 or not .32<=v['ratio']<=1.42):
                continue
            k=v['sign'],v['n']==2
            if counts.get(k,0)>=5:continue
            counts[k]=counts.get(k,0)+1
            result,ev=follow(r,v,fc,ss)
            tests.append(result);events+=ev
            if result['accepted'] and result['sign']==1:
                print('Discovery',e,*[round(result[j],4)for j in ('p','rp','flux','rank_score','FCOR_z','SFF_z','visit_min')],flush=True)
        if e%13==0:injections+=calibration(train,r)
        if (i+1)%10==0:print('Completed',i+1,'of',len(roster()),'at',round(time.monotonic()-start,1),'s',flush=True)
    kept=[];seen=set()
    for item in sorted([t for t in tests if t['accepted']],key=lambda x:(-x['rank_score'],x['epic'])):
        key=item['epic'],item['sign'],item['n']==2
        if key not in seen:kept.append(item);seen.add(key)
    assert len(ledgers)==604 and len(injections)==50
    for name,rows in [('inventory',ledgers),('known_models',masks),('trials',primary),('tests',tests),
                      ('leaders',kept),('events',events),('injections',injections),('controls',known),('grid',tiles)]:
        save(name,rows,name in ('trials','events','tests'))
    print('Complete',len(tests),'local trials',len(kept),'ranked across both signs.',flush=True)


if __name__=='__main__':
    authorize(sys.argv[1])
    run()
