"""DACE product filenames only, no archived measurements."""
from pathlib import Path
import collections,json,hashlib,requests,re
from ch_inventory import C,read,write,now,digest
HOST='https://cheops-webapp-pg.obsuksprd2.unige.ch/'
def parameters(x):
    d={p['variableName']:next(v for k,v in p.items()if k.endswith('Values'))for p in x['parameters']}
    return [dict(zip(d,values))for values in zip(*d.values())]
def payload(keys,aperture):
    return dict(fileType='lightcurves',filters={'file_key':{'equal':keys}},aperture=aperture)
def main():
    assert not (C/'allocation.json').exists()
    active={x['tic']for x in read(C/'matched.csv')if not x['excluded']}
    visits={x['file_key']:x for x in read(C/'unique.csv')if x['tic']in active}
    byid={int(x['visit_id']):k for k,x in visits.items()}
    keys=list(visits);out=[];reports=[]
    s=requests.Session();s.headers.update({'Accept':'application/json','User-Agent':'CoolHostArchiveStudy/1.0'})
    for aperture in ['default','rinf']:
        for i in range(0,len(keys),60):
            chunk=keys[i:i+60]
            body=payload(chunk,aperture);code=json.dumps(body)
            r=s.post(HOST+'download/browse',data=code,timeout=(10,45));r.raise_for_status()
            data=parameters(r.json())
            rows=[]
            for a in data:
                k=byid[int(a['visit_id'])]
                if k not in chunk:raise RuntimeError('unrequested filename in DACE list')
                f=a['file'];assert '..'not in f and f.startswith('PR') and k.split('_V')[0] in f and f.lower().endswith('.fits')
                rows.append(dict(tic=visits[k]['tic'],file_key=k,visit_id=a['visit_id'],aperture=aperture,product=f))
            reports.append(dict(utc=now(),aperture=aperture,start=i,size=len(chunk),sha256=hashlib.sha256(r.content).hexdigest(),n=len(rows)))
            out.extend(rows);print(i,aperture,len(chunk),len(rows),flush=True)
    write('products.csv',out)
    (C/'browse.json').write_text(json.dumps(dict(url=HOST+'download/browse',queries=reports,sha256=digest(C/'products.csv')),indent=2)+'\n')
    print(collections.Counter(x['aperture']for x in out))
if __name__=='__main__':main()
