"""Deterministic discovery provenance and output receipts. Raw fluxes stay outside the release."""
from ch_fetch import C,paths,roster,LOCK,put,sha
from ch_series import tess_path
from ch_scan import out
from ch_inventory import read,write,digest
from collections import Counter
from pathlib import Path
import io,gzip,json,csv
def dump(p,data):
    b=(json.dumps(data,sort_keys=True,allow_nan=False,separators=(',',':'))+'\n').encode()
    put(p,gzip.compress(b,compresslevel=6,mtime=0))
def go():
    if (C/'rv/freeze.json').exists():raise ValueError('locked')
    hosts,visits,prods,tess=roster();curves=[];phot={};res=[];dips=[]
    for k,x in visits.items():
        for ap in ('default','rinf'):
            p,m=paths(k,ap);meta=json.loads(m.read_bytes())
            if digest(p)!=meta['extract']or meta['lock']!=LOCK or meta['archive_product']!=prods[k,ap]['product']:raise ValueError(k)
            phot[k,ap]=dict(n=meta['n'],lo=meta['utc0'],time=max(abs(v)for v in meta['geocentric_bjd_tdb_error_s']))
            curves.append(dict(tic=int(x['tic']),key=k,kind=ap,utc=meta['utc'],sha256=meta['sha256'],extract=meta['extract'],bytes=meta['bytes'],aperture=meta['AP_RADI'],n=meta['n'],time_error=phot[k,ap]['time']))
            r=json.loads(out(k,ap).read_bytes())
            if r['tic']!=int(x['tic']) or r['key']!=k:raise ValueError(k)
            res.append(r)
        if phot[k,'default']!=phot[k,'rinf']:raise ValueError('inconsistent visit times')
    for t,s in sorted(tess):
        p=tess_path(t,s);r=json.loads(p.with_suffix('.json').read_bytes())
        if digest(p)!=r['extracted_sha']or int(r['tic'])!=t or int(r['sector'])!=s:raise ValueError((t,s))
        curves.append(dict(tic=t,key=s,kind=r['method'],utc=r['utc'],url=r['url'],extract=r['extracted_sha'],sha256=r['sha256'],bytes=r.get('bytes'),n=r.get('n')))
    assert len(curves)==1976
    dump(C/'products.json.gz',curves);dump(C/'scans.json.gz',res)
    stats=dict(n_raw=len(curves),n_cheops=len(visits),n_tess=len(tess),TESS_methods=dict(Counter(r['kind']for r in curves if isinstance(r['key'],int))),max_geocentric_error=max(q['time']for q in phot.values()))
    for m in ('dense','guided'):
        runs=[json.loads(p.read_bytes())for p in sorted((C/m).glob('*.json'))]
        dump(C/(m+'.json.gz'),runs)
        rows=[r for z in runs for r in z['rows']];w=[x for x in rows if x['screen']]
        stats[m]=dict(hosts=len(runs),trials=sum(a['n']for a in runs),selected=len(rows),screen=len(w),positive=sum(x['sign']==1 for x in w),negative=sum(x['sign']==-1 for x in w),forecast_positive=sum(x['sign']==1 and x['ntest']>0 for x in w),forecast_negative=sum(x['sign']==-1 and x['ntest']>0 for x in w))
    for ap in ['default','rinf']:
        a=[x for x in res if x['aperture']==ap];w=[r for x in a for r in x['peaks']];c=[r for x in a for r in x['controls']]
        stats[ap]=dict(usable=sum(x['bins']>0 for x in a),hours=sum(x['hours']for x in a),positive=sum(r['sign']==1 for r in w),negative=sum(r['sign']==-1 for r in w),covered_controls=len(c),recovered=sum(r['z']*r['sign']>=3 for r in c),reverse=sum(r['z']*r['sign']<=-3 for r in c),planets=len(set(r['name']for r in c if r['z']*r['sign']>=3)))
    stats['holdout']={'CHEOPS':0,'TESS':0}
    (C/'summary.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n');print(stats)
if __name__=='__main__':go()
