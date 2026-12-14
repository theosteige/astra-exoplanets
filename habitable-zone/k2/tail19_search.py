"""Sealed one-campaign discovery. Periodic and sparse searches use the same two signs."""
from pathlib import Path
import gzip,sys,time
import numpy as np
import pandas as pd
from coherent_data import offline
from singlefold_kernel import search
from singlefold_search import check,controls,calibration
from sparse_event_search import analysis,calibration as sparse_calibration
from tail19_data import FOLD,authorize,assigned,inputs,pin


def save(name,rows):
    out=pd.DataFrame(rows)
    b=out.to_csv(index=False,float_format='%.11g',lineterminator='\n').encode()
    if name in ('grid','periods','seeds','diagnostics','fits','events'):
        pin(FOLD/(name+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(FOLD/(name+'.csv'),b)


def periodic(r,train,fc,ss,h):
    count={1:0,-1:0}
    for v in h:
        if (v['z']<4.7 or v['rating']<4.23 or v['drop']<1.65 or
            not .15<=v['radius']<=3.05 or not .32<=v['ratio']<=1.42):continue
        if count[v['sign']]>=5:continue
        count[v['sign']]+=1
        yield check(v,r,fc,ss)


def sort(rows,key):
    return sorted(rows,key=lambda x:(-x[key],x['epic'],-x['sign']))


def run():
    start=time.monotonic()
    FOLD.mkdir(exist_ok=True,parents=True)
    names='inventory periods grid fits events controls seeds diagnostics single double sparse_injections fold_injections'
    result={k:[]for k in names.split()}
    for j,(e,(r,v))in enumerate(assigned().items(),1):
        train,fc,ss,meta=inputs(e,r.train[0])
        result['inventory'].append(meta)
        h,s=search(train,r)
        result['grid'].extend(dict(epic=e,**x)for x in s)
        result['periods'].extend(dict(epic=e,**x)for x in h)
        if r.role=='positive_control':
            k=controls(r,h,fc,ss)
            result['controls'].extend(k)
            for x in k:print('Control',x['name'],x['dip_rank'],x['rise_rank'],flush=True)
            continue
        for item,events in periodic(r,train,fc,ss,h):
            result['fits'].append(item);result['events'].extend(events)
            if item['accepted']:print('Fold',e,item['sign'],*[round(item[k],4)for k in ('p','rp','rank_score')],flush=True)
        a,b,c,d=analysis(r,train,fc,ss)
        result['seeds'].extend(dict(epic=e,**x)for x in a)
        result['diagnostics'].extend(b);result['single'].extend(c);result['double'].extend(d)
        for k,hits in [('single',c),('double',d)]:
            for x in sort(hits,'rank')[:2]:
                print(k,e,x['sign'],round(x.get('p',x.get('tc')),5),round(x['rank'],3),flush=True)
        if e%5==0:
            result['sparse_injections'].extend(sparse_calibration(r,train,fc,ss))
            if max(4.,1.01*r.prv)<min(.39*np.ptp(train[0]),.96*r.pem):
                result['fold_injections'].extend(calibration(train,r))
        if j%20==0:print('Scanned',j,'after',round(time.monotonic()-start,1),'s',flush=True)
    assert len(result['inventory'])==149 and len(result['controls'])==8
    seen=set();leaders=[]
    for v in sort([x for x in result['fits']if x['accepted']],'rank_score'):
        k=v['epic'],v['sign']
        if k not in seen:leaders.append(v);seen.add(k)
    result['leaders']=leaders
    for k in ['single','double']:result[k]=sort(result[k],'rank')
    for k,rows in result.items():save(k,rows)
    print('Completed',{k:len(v)for k,v in result.items()},flush=True)


if __name__=='__main__':
    sys.addaudithook(offline)
    authorize(sys.argv[1]);run()
