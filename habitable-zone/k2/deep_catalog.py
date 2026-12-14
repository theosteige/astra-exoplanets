"""Build the K2-only all-phase search from static masks and signed discovery receipts."""
from pathlib import Path
from types import SimpleNamespace as NS
from datetime import datetime,timezone
from functools import lru_cache
import csv,json,gzip,io,sys
import numpy as np,pandas as pd
from acquire import D,A,sample,sha,LOCK
from nearby_catalog import pin
from block19_catalog import emit
from search import CAD,series,mad
from coherent_data import offline,scale
from singlefold_catalog import CONTROL
from rank_k2 import bounds
R=D/'deep'
B=Path('tmp/deep')
F=Path('findings/deep')
LOCKED='a08c7a3c41112dd501070f4fa3db290379f76afb9855208f4d4a250848c76b4d'
EARLY='2026-12-14T10:47:00+00:00'
ACTIVE=None

def panel():
    # Only receipt metadata are read here. No series bytes or time selections.
    panel=[]
    a=sample()
    for f in ('everest','everest2'):
        directory='everest_light'if f=='everest'else f
        cfg=D/f
        data=json.loads((cfg/'split.json').read_bytes())
        parent=sha((cfg/'split.json').read_bytes())
        assert data['parent']==LOCK
        files=data['files']if f=='everest2'else{'sample.csv':data['sample']}
        for k,v in files.items():assert sha((cfg/k).read_bytes())==v
        trained={(int(c['epic']),int(v))for c in csv.DictReader((cfg/'sample.csv').open())for v in c['train'].split()}
        approved={(int(c['epic']),int(c['camp'])):c for c in csv.DictReader((cfg/'receipts.csv').open())}
        prior={(int(c['epic']),int(c['code'])):c for c in csv.DictReader((D/'inputs.csv').open())}
        for r in roster(False).values():
            e=r.epic
            for c in r.train:
                if (e,c)not in trained:continue
                assert r.train==a[e].train and c not in a[e].test
                assert (e,c)in approved and (e,c)in prior
                p=A/directory/f'{e}_{c}.json'
                y=json.loads(p.read_bytes())
                v=A/'train'/f'{e}_c{c}.txt.json'
                s=json.loads(v.read_bytes())
                assert y['camp']==s['camp']==c and y['epic']==s['epic']==e
                assert y['split']==parent and y['sha256']==approved[e,c]['sha256']
                assert y['url']==approved[e,c]['url'] and y['n']==int(approved[e,c]['n'])
                assert s['lock']==LOCK and s['sha256']==prior[e,c]['sha256'] and not int(prior[e,c]['rows_withheld'])
                assert s['mode']=='train' and all(datetime.fromisoformat(t)<datetime.fromisoformat(EARLY)for t in [s['time'],y['utc']])
                assert p.with_suffix('.npz').is_file()and v.with_suffix('.gz').is_file()
                panel.append(dict(epic=e,campaign=c,role=r.role,source=f,archive=directory,FCOR=y['sha256'],packed=y['npz'],
                   FCOR_n=y['n'],FCOR_size=y['size'],FCOR_utc=y['utc'],FCOR_url=y['url'],SFF=s['sha256'],SFF_size=s['size'],SFF_utc=s['time'],
                   SFF_url=s['url'],FCOR_parent=parent,SFF_parent=LOCK,FCOR_receipt=sha(p.read_bytes()),SFF_receipt=sha(v.read_bytes())))
    return pd.DataFrame(panel).sort_values(['epic','campaign'])

def make():
    assert sha((B/'clear.csv').read_bytes())==LOCKED
    for k in ('guard','guarded','positions','files','inputs','returns','directions','pilot','counts','power','primary'):
        p=B/(k+('.json'if k=='inputs'else'.csv'))
        pin(R/'audit'/(p.name+('.gz'if p.suffix=='.csv'else'')),gzip.compress(p.read_bytes(),mtime=0)if p.suffix=='.csv'else p.read_bytes())
    for name in ('static.py','power.py','proposal.py','guard.py'):
        pin(R/'provenance'/name,(B/name).read_bytes())
    pin(R/'clear.csv',(B/'clear.csv').read_bytes())
    x=pd.read_csv(B/'guarded.csv',dtype={'epic':str,'tid':str,'Gaia':str,'train':str})
    assert len(x)==135 and x.clear.sum()==109
    q=x[x.clear].copy()
    fields='epic tid Gaia tm_name ra dec pmra pmdec train test t r mass lum prv prg pmg pem dur_h'.split()
    q['lum']=q.L;q['dur_h']=1.815*q.r*(q.prg/q.mass)**(1./3.)
    q['role']='discovery';q['later']='reserved';q['external_use']='forbidden'
    r=pd.read_csv(D/'singlefold/controls.csv',dtype={'epic':str,'tid':str,'Gaia':str,'train':str})
    assert set(r.epic.astype(int))==CONTROL and r.train.eq('5').all()
    r['later']='forbidden';r['external_use']='forbidden'
    keys=fields+['role','later','external_use']
    emit(R/'sample.csv',q[keys+['group','nearest','q10','q16','q25','strong16','strong25']])
    emit(R/'controls.csv',r[keys+['control']])
    panel0=panel()
    assert len(panel0)==144 and panel0.role.eq('positive_control').sum()==3
    emit(R/'products.csv',panel0)
    return check()

@lru_cache()
def roster(live=True):
    if live and ACTIVE is None:raise RuntimeError('Need release')
    original=sample()
    out={}
    m=pd.read_csv(R/'clear.csv',dtype={'train':str})
    assert sha((R/'clear.csv').read_bytes())==LOCKED
    for z in ('sample','controls'):
        for p in csv.DictReader((R/(z+'.csv')).open()):
            e=int(p['epic']);r=original[e]
            assert e not in out and r.train==tuple(map(int,p['train'].split())) and r.test==(int(p['test']),)
            assert (r.train,r.test)in [((5,18),(16,)),((6,),(17,)),((5,),(18,)),((5,),(16,))]
            assert p['external_use']=='forbidden' and r.tid==p['tid']
            if z=='sample':
                assert not r.control and r.known=='False' and p['role']=='discovery' and p['later']=='reserved'
                assert e in set(m.epic)and float(p['nearest'])>=315.
            else:
                assert e in CONTROL and r.train==(5,)and p['role']=='positive_control' and p['later']=='forbidden'
            v=NS(**vars(r))
            v.role=p['role'];v.group=p.get('group','control')
            for k in ('r','mass','t','lum','prv','prg','pmg','pem','dur_h'):setattr(v,k,float(p[k]))
            assert all(abs(365.256*(v.lum/a)**.75/np.sqrt(v.mass)-b)<.001 for a,b in zip(bounds(v.t),(v.prv,v.prg,v.pmg,v.pem)))
            out[e]=v
    assert len(out)==112
    return out

@lru_cache()
def assignments():
    rows=list(csv.DictReader((R/'products.csv').open()))
    v={(int(x['epic']),int(x['campaign'])):x for x in rows}
    assert len(v)==len(rows)==144
    assert set(v)=={(e,c)for e,r in roster(False).items()for c in r.train}
    return v

def check():
    # Independent checks from archived manifests alone.
    v=roster(False);z=assignments()
    m=pd.read_csv(R/'audit'/'guarded.csv.gz',dtype={'epic':str})
    ids=set(m.loc[m.clear,'epic'])
    assert len(ids)==109 and set(map(int,ids))==set(v)-CONTROL
    a=m[m.clear]
    assert a.nearest.ge(315.+a['pad']).all()and not a.prior_tic.any()
    c=pd.read_csv(R/'audit'/'guard.csv.gz',dtype={'epic':str})
    q=c[c.epic.isin(ids)]
    g=json.loads((R/'audit'/'inputs.json').read_bytes())
    assert len(g['guards'])==118
    for k,x in g['guards'].items():
        if k=='FFIinitial':continue
        assert q[k+'_arcsec'].min()>=max(x['limit'],315.) and not q[k+'_duplicate'].any(),k
        assert not q[k].any(),k
    for f in ('everest','everest2'):
        approved={(int(c['epic']),int(c['camp'])):c for c in csv.DictReader((D/f/'receipts.csv').open())}
        prior={(int(c['epic']),int(c['code'])):c for c in csv.DictReader((D/'inputs.csv').open())}
        for key,r in z.items():
            if r['source']!=f:continue
            assert r['FCOR']==approved[key]['sha256']and r['SFF']==prior[key]['sha256']
            assert not int(prior[key]['rows_withheld'])and r['FCOR_parent']==sha((D/f/'split.json').read_bytes())
            assert v[key[0]].role==r['role'] and r['SFF_parent']==LOCK
    print('Checked',len(v),'systems and',len(z),'prior discovery pairs,',len(g['guards']),'guard records.')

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

def open_one(e,c):
    # No network access or fallback. No observing dates outside each D receipt.
    r=roster()[e]
    if (e,c)not in assignments()or c not in r.train or c in r.test:raise RuntimeError('Unallocated exposure')
    q=assignments()[e,c]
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
if __name__=='__main__':
    if '--create'in sys.argv:make()
    else:check()
