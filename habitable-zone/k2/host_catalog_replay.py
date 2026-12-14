"""Replay catalog associations against immutable queries and exact data digests."""
from pathlib import Path
import sys,gzip,json,time
from acquire import session,sha
from nearby_catalog import pin
from host_fields import roster,body,parse,STEP,OUT
from tail19_fields import OUT as EXTRA
from host_infrared import AUX


def inventory():
    r=roster()
    for root in [OUT,EXTRA]:
        for meta in sorted(root.glob('g4_*.csv.json')):
            m=json.loads(meta.read_bytes())
            yield meta,m['url'],m['params'],None
    for meta in sorted(OUT.glob('ucd_*.csv.json')):
        m=json.loads(meta.read_bytes())
        yield meta,m['url'],dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=m['query']),None
    for i in range(0,len(r),STEP):
        meta=OUT/f'wise_{i:04}.tsv.json'
        m=json.loads(meta.read_bytes())
        payload=body('wise',r.iloc[i:i+STEP]);assert sha(payload)==m['body']
        yield meta,m['url'],None,payload


def order(data):
    head,*lines=data.splitlines(keepends=True)
    perm=sorted(range(len(lines)),key=lines.__getitem__)
    return sha(head+b''.join(lines[k] for k in perm)),perm


def canonical(data,expected):
    code,_=order(data);assert code==expected['sorted_sha256'],'Catalog rows changed'
    head,*lines=data.splitlines(keepends=True)
    result=[None]*len(lines)
    for j,line in zip(expected['positions'],sorted(lines),strict=True):result[j]=line
    return head+b''.join(result)


def run(index=False,online=False):
    ref=AUX/'row_order.json.gz'
    if index and not ref.exists():checks={}
    else:checks=json.loads(gzip.decompress(ref.read_bytes()))
    for meta,url,params,payload in inventory():
        m=json.loads(meta.read_bytes());p=meta.with_suffix('.gz');key=str(p)
        if p.exists():
            raw=p.read_bytes()
        else:
            if index or not online:raise FileNotFoundError(p)
            if payload is None:
                with session().get(url,params=params,timeout=(12,90))as response:
                    response.raise_for_status();rows=response.content
            else:
                with session().post(url,data=payload,timeout=(12,120))as response:
                    response.raise_for_status();_,rows=parse(response.content,m['n'])
            b=canonical(rows,checks[key])
            raw=gzip.compress(b,mtime=0,compresslevel=9 if payload is not None else 6)
            time.sleep(.4)
        data=gzip.decompress(raw)
        if payload is None:assert sha(data)==m['sha256'],p
        else:assert sha(raw)==m['stored'],p
        if index:
            value,ids=order(data)
            checks[key]=dict(sorted_sha256=value,positions=ids)
        assert data==canonical(data,checks[key])
        pin(p,raw)
    if index:
        pin(ref,gzip.compress((json.dumps(checks,separators=(',',':'))+'\n').encode(),mtime=0))
    print('Verified catalog data and response order for',len(checks),'receipts')


if __name__=='__main__':run('--index'in sys.argv,'--restore'in sys.argv)
