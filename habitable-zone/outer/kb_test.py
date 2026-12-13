"""Locked C18 test. The verified forecast hash is an explicit argument and download gate."""
import argparse,json,math,os
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import logsumexp
from kb_lock import A,plan,forecast
from kb_inventory import K2,write
from kb_series import K,LOCK,roster,digest,read,read_k2,star,mask,Row
from kb_fetch import check_space,urlset,decode,session,put,now,sha
from search import clean
import triage
B=K/'tests'
def verify(h):
    f=A/'freeze.json'
    if digest(f)!=h:raise ValueError('forecast hash mismatch')
    lock=json.loads(f.read_bytes())
    if lock['roster_sha256']!=LOCK:raise ValueError('allocation mismatch')
    for fn,v in lock['files'].items():
        if digest(fn)!=v:raise ValueError('changed input '+fn)
    roster();clocks,epochs=plan()
    for actual,stored in [(clocks,read(A/'clocks.csv')),(epochs,read(A/'epochs.csv'))]:
        assert len(actual)==len(stored)
        for a,b in zip(actual,stored):
            assert a.keys()==b.keys()
            for k in a:
                if isinstance(a[k],str):assert a[k]==b[k]
                else:assert math.isclose(a[k],float(b[k]),abs_tol=1.e-9,rel_tol=1.e-12)
    assert set((x['epic'],x['campaign'])for x in lock['reserved_products'])=={(c['epic'],c['campaign'])for c in clocks}
    return clocks
@lru_cache(None)
def retrieve(e,c,kind,h,download):
    if kind not in ('sff','pdc') or c!=18:raise ValueError('not C18')
    if (e,c)not in {(x['epic'],x['campaign'])for x in verify(h)}:raise ValueError('unlocked visit')
    p=B/'raw'/kind/f'{e}_c{c}.{("txt.gz"if kind=="sff"else"npz")}';m=p.with_name(f'{e}_c{c}.json')
    if not (m.is_file()and p.is_file()):
        if not download:raise RuntimeError('pass --download for previously registered visits only')
        check_space()
        for url in urlset(e,c,kind):
            r=session().get(url,timeout=(10,45))
            if not r.ok:continue
            b=r.content;ex,info=decode(e,c,kind,b)
            meta=dict(epic=e,campaign=c,kind=kind,forecast=h,utc=now(),sha256=sha(b),url=r.url,bytes=len(b),extracted=sha(ex),**info)
            put(p,ex);put(m,json.dumps(meta,indent=2).encode())
            break
    meta=json.loads(m.read_bytes())
    if meta['forecast']!=h or meta['extracted']!=digest(p) or meta['epic']!=e or meta['campaign']!=c:raise ValueError('wrong test product')
    return read_k2(p,kind),meta
def center(z,c):
    r=Row(epoch=c['epoch_bjd_tdb']-2457000.,p=c['period'],hours=c['hours'],depth=c['depth_ppm'],sign=c['sign'])
    return triage.assess({218:z},r)
def signal(z,c,mid):
    d=c['hours']/24.;v=triage.window(z,mid,d)
    if v is None:return
    C,cover,side,wn,cad=v
    if cover<.6 or side<.13:return
    dep=c['sign']*c['depth_ppm'];g=np.linspace(-2.,2.,161)*dep;ll=triage.delta(C,g)
    j=np.argmax(ll)
    return dict(z=float(np.sign(g[j]/dep)*math.sqrt(2.*max(0.,ll[j]))),fixed=float(ll[120]),opposite=float(ll[40]),depth=float(g[j]/c['sign']),cover=cover,side=side)
def test_one(c,S):
    row=dict(epic=c['epic'],label=c['label'],role=c['role'],p=c['period'],hours=c['hours'],depth_ppm=c['sign']*c['depth_ppm'])
    if c['role']in ('positive','catalog_candidate'):
        good=True
        for kind,z in S.items():
            fit=center(z,c)
            row[kind]=dict(n=fit.get('nvis',0),z=fit.get('zc',0.),depth=fit.get('depthgp'),fixed=fit.get('dln_fixed',0.),opposite=fit.get('dln_minus',0.))
            good &= bool(row[kind]['n']>=2 and row[kind]['z']>=5. and row[kind]['fixed']>0 and row[kind]['opposite']<0)
        row.update(pass_test=good);return row,[]
    ev,=list(forecast(c));mid=ev['center_bjd_tdb']-2457000.;sd=ev['timing_sigma_days'];d=c['hours']/24.
    row.update(center_bjd_tdb=ev['center_bjd_tdb'],timing_sigma_hr=sd*24.)
    good=True;zs=[]
    for kind,z in S.items():
        v=signal(z,c,mid);row[kind]=v
        if not v:good=False;continue
        ll=[];weight=[]
        for i in range(-2,3):
            a=signal(z,c,mid+i*sd)
            weight.append(-.5*i*i);ll.append(a['fixed'] if a else 0.)
        v['timing_ll']=float(logsumexp(np.array(weight)+ll)-logsumexp(weight));zs.append(v['z'])
        good &= bool(v['z']>=5. and v['fixed']>=8. and v['timing_ll']>=6. and v['opposite']<0 and abs(v['depth']-c['depth_ppm'])<=max(.45*c['depth_ppm'],2*c['depth_sigma']))
    draws=[]
    for u in range(511):
        m=1250.45+(u+.5)*(1302.55-1250.45)/511.
        if abs(m-mid)<=3.*d:continue
        obs=[signal(z,c,m)for z in S.values()]
        if not all(obs):continue
        draws.append(dict(epic=c['epic'],i=u,center_bjd_tdb=2457000.+m,sff_z=obs[0]['z'],pdc_z=obs[1]['z'],minimum_z=min(y['z']for y in obs)))
    row['n_shifts']=len(draws);row['p_shift']=None
    if len(zs)==2:
        row['p_shift']=(1+sum(x['minimum_z']>=min(zs) for x in draws))/(1.+len(draws))
        good &= bool(len(draws)>=255 and row['p_shift']<=.01/3.)
    else:good=False
    row['pass_test']=good;return row,draws
def run(h,download=False):
    clocks=verify(h);out=[];ctrl=[];used={}
    for c in clocks:
        e=c['epic'];S={}
        for kind in ('sff','pdc'):
            (t,y),meta=retrieve(e,18,kind,h,download)
            used[str(e)+'_'+kind]=meta
            free=c['period'] if c['role']in ('positive','catalog_candidate')else 0.
            z=clean(t,y,star(e),mask(e),free)
            if z is None:raise ValueError('insufficient curve')
            S[kind]=z
        result,draws=test_one(c,S);out.append(result);ctrl.extend(draws)
        print(json.dumps(result,sort_keys=True),flush=True)
    return out,ctrl,used
def main():
    p=argparse.ArgumentParser();p.add_argument('forecast_sha256');p.add_argument('--download',action='store_true')
    x=p.parse_args();out,ctrl,used=run(x.forecast_sha256,x.download)
    if ctrl:write('tests/shifts.csv',ctrl)
    put(B/'results.json',json.dumps(dict(forecast=x.forecast_sha256,utc=now(),outcomes=out,used=used),indent=2,allow_nan=False).encode())
if __name__=='__main__':main()
