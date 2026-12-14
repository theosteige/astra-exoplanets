"""An offline reader restricted to signed C5 and C18 discovery product receipts."""
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace as NS
from datetime import datetime
import csv,gzip,sys,json,re
import pandas as pd,numpy as np
from twovisit_history import R,F,CONTROL,history,geometry,allowed,alloc,ROOT,EXCLUDE
from twovisit_headers import keep,blob,rows
from acquire import D,A,sha,LOCK,sample,stamp
from coherent_data import offline
from check_products import address
from rank_k2 import bounds
from search import series,CAD
from block19_catalog import emit
from compacts_status import BASE,OPT,MASK,subset
ACTIVE=None
EARLY='2026-12-14T10:47:00+00:00'
def build():
    k=pd.read_csv(ROOT/'nominees.csv',dtype={'tid':str,'Gaia':str})
    p=pd.read_csv(ROOT/'static.csv',dtype={'gaia3':str})
    d=k.merge(p[['epic','gaia3','variable','clear']].rename(columns={'clear':'static_clear'}),on='epic',validate='one_to_one')
    assert len(d)==11 and d.Gaia.eq(d.gaia3).all()
    d=d[d.static_clear].copy()
    assert len(d)==8 and d.epic.is_unique
    d['group']=d.stratum;d['group_min']=d.nominal_external
    d['lum']=d.L;d['dur_h']=1.815*d.r*(d.prg/d.mass)**(1./3.)
    d['role']='discovery';d['later']='reserved';d['external_use']='forbidden'
    keys='epic tid Gaia tm_name ra dec pmra pmdec train test t r mass lum prv prg pmg pem dur_h role later external_use'.split()
    emit(R/'sample.csv',d[keys+'group component group_min variable q10 q16 q25 strong16 strong25'.split()])
    dt={'tid':str,'Gaia':str,'train':str}
    a=pd.read_csv(D/'coherent/controls.csv',dtype=dt)
    b=pd.read_csv(D/'compacts/controls.csv',dtype=dt)
    a['later']='forbidden'
    c=pd.concat([a,b],ignore_index=True)
    emit(R/'controls.csv',c[keys+['control']])
    v=[]
    for spec in rows(D/'history.csv'):
        e=int(spec['epic'])
        if e in CONTROL and len(CONTROL[e])==2 and spec['default_flag']=='1':
            t=float(spec['pl_tranmid'])
            v.append(dict(epic=e,planet=spec['pl_name'],period=float(spec['pl_orbper']),epoch=t-2454833 if t>2e6 else t,
               duration=float(spec['pl_trandur'])/24.,source='design/history.csv'))
    for k in rows(Path('findings/singlefold/controls.csv')):
        e=int(k['epic'])
        if e in CONTROL and len(CONTROL[e])==1:
            v.append(dict(epic=e,planet=k['name'],period=float(k['period']),epoch=float(k['epoch']),
                          duration=float(k['duration']),source='findings/singlefold/controls.csv'))
    assert len(v)==7 and set(u['epic']for u in v)==set(CONTROL)
    emit(R/'clocks.csv',pd.DataFrame(v))
    h=history();w=h[h.release].set_index(['epic','campaign','kind'])
    s=json.loads(gzip.decompress((R/'history.json.gz').read_bytes()))['receipts']
    ans=[]
    for e,t in sorted(allowed().items()):
        for j in t:
            f,b,q=[w.loc[e,j,z]for z in ('FCOR','SFF','status')]
            M=[json.loads(s[r.receipt])for r in (f,b,q)]
            assert all(datetime.fromisoformat(r.utc)<datetime.fromisoformat(EARLY)for r in (f,b,q))
            assert all(Path(r.file).exists()and Path(r.receipt).exists() for r in (f,b,q))
            ans.append(dict(epic=e,campaign=j,role=f.role,archive=f.source,FCOR=f.sha256,packed=f.packed,
                FCOR_receipt=f.meta,FCOR_n=M[0]['n'],FCOR_size=M[0]['size'],FCOR_url=f.url,
                SFF=b.sha256,SFF_receipt=b.meta,SFF_url=b.url,SFF_size=M[1]['size'],
                status=q.sha256,status_receipt=q.meta,status_url=q.url,status_channel=M[2]['channel'],status_packed=q.packed))
    emit(R/'products.csv',pd.DataFrame(ans))
@lru_cache()
def roster(live=True):
    if live and ACTIVE is None:raise RuntimeError('Need release')
    out={};orig=sample();perm=allowed();nom=alloc()
    for name in ('sample','controls'):
        for s in rows(R/(name+'.csv')):
            e=int(s['epic']);r=orig[e]
            assert e not in out and perm[e]==r.train==tuple(map(int,s['train'].split()))and r.test==(int(s['test']),)
            assert r.tid==s['tid']and s['external_use']=='forbidden'
            if name=='sample':
                assert e in nom and e not in CONTROL and nom[e]['primary']=='True'and e not in EXCLUDE
                assert s['role']=='discovery'and s['later']=='reserved'and s['group']==nom[e]['stratum']
                assert r.train==(5,18)and r.test==(16,)and not r.control and r.known=='False'
            else:
                assert e in CONTROL and s['role']=='positive_control'and s['later']=='forbidden'
            v=NS(**vars(r));v.role=s['role'];v.group=s.get('group','control')
            for k in 'r mass t lum prv prg pmg pem dur_h'.split():setattr(v,k,float(s[k]))
            assert all(abs(365.256*(v.lum/a)**.75/np.sqrt(v.mass)-b)<.001 for a,b in zip(bounds(v.t),(v.prv,v.prg,v.pmg,v.pem)))
            out[e]=v
    assert len(out)==13 and set(out)==set(perm)
    return out
@lru_cache()
def assignments():
    a=rows(R/'products.csv')
    m={(int(k['epic']),int(k['campaign'])):k for k in a}
    assert len(a)==len(m)==23 and set(m)=={(e,c)for e,r in roster(False).items()for c in r.train}
    return m
def check():
    v=roster(False);a=assignments();h=history()
    assert sha((R/'history.csv').read_bytes())==sha(h.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode())
    l=h[h.release].set_index(['epic','campaign','kind'])
    for (e,c),r in a.items():
        assert c in v[e].train and c not in v[e].test and c in (5,18)
        for k in ('FCOR','SFF','status'):
            p=l.loc[e,c,k]
            assert r[k]==p.sha256 and r[k+'_receipt']==p.meta and r[k+'_url']==p.url
            assert datetime.fromisoformat(p.utc)<datetime.fromisoformat(EARLY)
            if k=='status':assert r['status_packed']==p.packed and r[k+'_url']==address(e,c,'mast')
            if k=='FCOR':assert r['packed']==p.packed and r['archive']==p.source=='everest_light'
    g,p=geometry()
    assert set(map(tuple,g[g.epic==g.center][['epic','campaign']].values))=={k for k in a if k[0]not in CONTROL}
    print('Checked',len(v),'systems,',len(a),'spent visits,',len(p),'stamp pairs',flush=True)
def authorize(key):
    global ACTIVE
    if not __debug__:raise RuntimeError('Use Python without optimization')
    sys.addaudithook(offline)
    b=(R/'registration.json').read_bytes()
    if sha(b)!=key:raise RuntimeError('Incorrect release')
    check()
    for p,h in json.loads(b)['inputs'].items():
        if sha(Path(p).read_bytes())!=h:raise RuntimeError('Changed input '+p)
    ACTIVE=key
def permit(e,c):
    if e not in roster()or c not in (5,18)or (e,c)not in assignments()or c in roster()[e].test:raise RuntimeError('Unallocated exposure')
    return assignments()[e,c]
def open_one(e,c):
    q=permit(e,c)
    p=A/q['archive']/f'{e}_{c}.npz'
    w=A/'train'/f'{e}_c{c}.txt.gz'
    assert sha(p.read_bytes())==q['packed']and sha(p.with_suffix('.json').read_bytes())==q['FCOR_receipt']
    data=gzip.decompress(w.read_bytes())
    assert sha(data)==q['SFF']and sha(w.with_suffix('.json').read_bytes())==q['SFF_receipt']
    with np.load(p,allow_pickle=False)as d:
        t,f,flag=d['t'],d['f'],d['q'].astype(int)
    assert len(t)==int(q['FCOR_n'])and np.all(np.diff(t)>0)
    u,y=series(data)
    resets=t[(flag&1572864)!=0]
    keep=(flag&(1130799|8192|2048))==0
    x,f,flag=t[keep],f[keep],flag[keep]
    f=(f/np.median(f)-1.)*1.e6
    ids=np.clip(np.searchsorted(u,x),1,len(u)-1)
    ids-=abs(x-u[ids-1])<abs(x-u[ids])
    ok=abs(x-u[ids])<.0001
    assert len(set(ids[ok]))==sum(ok)and ok.sum()>=300 and len(u)>500
    gaps=.5*(x[1:]+x[:-1])[np.diff(x)>1.5*CAD]
    return NS(e=e,c=c,t=x[ok],f=f[ok],s=y[ids[ok]],flag=flag[ok],reset=np.unique(np.r_[gaps,resets]),n_fcor=len(x),n_sff=len(u),max_shift=np.max(abs(x[ok]-u[ids[ok]])))
def statuses(e,c):
    q=permit(e,c)
    p=A/'pdc'/f'{e}_c{c}.npz'
    result=F/'status'/f'{e}_{c}.npz'
    if p.is_file():
        import io
        assert sha(p.read_bytes())==q['status_packed']and sha(p.with_suffix('.json').read_bytes())==q['status_receipt']
        with np.load(p,allow_pickle=False)as d:
            t=d['TIME'].astype(float);v=d['SAP_QUALITY'].astype(int)
        out=io.BytesIO()
        np.savez_compressed(out,TIME=t.astype('<f8'),SAP_QUALITY=v.astype('<i4'))
        keep(result,out.getvalue())
    else:
        manifest=json.loads((F/'sha256.json').read_bytes())
        assert sha(result.read_bytes())==manifest[str(result)]
        with np.load(result,allow_pickle=False)as d:
            assert set(d.files)=={'TIME','SAP_QUALITY'}
            t=d['TIME'].astype(float);v=d['SAP_QUALITY'].astype(int)
    a=np.isfinite(t);assert t.shape==v.shape and sum(a)>700 and np.all(np.diff(t[a])>0)
    return t[a],v[a]
def flags(u):
    t,q=statuses(u.e,u.c)
    k=np.clip(np.searchsorted(t,u.t),1,len(t)-1)
    k-=abs(u.t-t[k-1])<abs(u.t-t[k])
    assert len(set(k))==len(k)and max(abs(t[k]-u.t))<.0001
    return t,q,q[k]
def channels(u):
    t,q,z=flags(u)
    m=u.flag|z
    basic=(m&BASE)==0
    clear=basic&((m&OPT)==0)
    strict=clear&((m&MASK)==0)
    flagged=np.unique(np.r_[t[(q&OPT)!=0],u.t[(u.flag&OPT)!=0]])
    audit=dict(epic=u.e,campaign=u.c,n_pair=len(m),base=basic.sum(),clean=clear.sum(),strict=strict.sum(),
               fcor_opt=int(sum((u.flag&OPT)!=0)),status_opt=int(sum((z&OPT)!=0)),
               missing=int(sum(((z&OPT)!=0)&((u.flag&OPT)==0))),timeline_opt=len(flagged))
    return NS(basic=subset(u,basic),clean=subset(u,clear),strict=subset(u,strict),marked=flagged,audit=audit)
if __name__=='__main__':
    if '--make'in sys.argv:build()
    check()
