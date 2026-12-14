"""Build the K2-only all-phase search from static masks and signed discovery receipts."""
from pathlib import Path
from types import SimpleNamespace as NS
from datetime import datetime,timezone
from functools import lru_cache
import csv,json,gzip,io,sys
import numpy as np,pandas as pd
# Historical select_sample imports the catalogue builders for definitions only.
# Use the archived copies during both full and isolated packet verification.
sys.path.insert(0,str(Path('design/interlock/imports').resolve()))
from acquire import D,A,sample,sha,LOCK
from nearby_catalog import pin
from block19_catalog import emit
from search import CAD,series,mad
from coherent_data import offline,scale
from singlefold_catalog import CONTROL
from rank_k2 import bounds
R=D/'spectators'
from spectators_history import F,group,check_prior,ROOT,PLAN
from check_products import address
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
    table=panel()
    assert len(table)==len(roster(False))
    prior=check_prior()
    old=prior[prior.source.eq('checks')].set_index('epic').sha256.to_dict()
    table['status_role']=['spent_control'if e in CONTROL else 'prior_standard'if e in old else 'status_only'for e in table.epic]
    table['status_source']=[address(e,c,'mast')for e,c in zip(table.epic,table.campaign)]
    table['standard_sha']=table.epic.map(old)
    emit(R/'products.csv',table)

@lru_cache()
def roster(live=True):
    if live and ACTIVE is None:raise RuntimeError('Need release')
    original=sample()
    out={}
    m=group()
    for z in ('sample','controls'):
        for p in csv.DictReader((R/(z+'.csv')).open()):
            e=int(p['epic']);r=original[e]
            assert e not in out and r.train==tuple(map(int,p['train'].split())) and r.test==(int(p['test']),)
            assert (r.train,r.test)in [((6,),(17,)),((5,),(18,)),((5,),(16,))]
            assert p['external_use']=='forbidden' and r.tid==p['tid']
            if z=='sample':
                assert not r.control and r.known=='False' and p['role']=='discovery' and p['later']=='reserved'
                assert m[e]['primary']=='True'and int(m[e]['center'])==e and float(p['group_min'])>=400.
            else:
                assert e in CONTROL and r.train==(5,)and p['role']=='positive_control' and p['later']=='forbidden'
            v=NS(**vars(r))
            v.role=p['role'];v.group=p.get('group','control')
            for k in ('r','mass','t','lum','prv','prg','pmg','pem','dur_h'):setattr(v,k,float(p[k]))
            assert all(abs(365.256*(v.lum/a)**.75/np.sqrt(v.mass)-b)<.001 for a,b in zip(bounds(v.t),(v.prv,v.prg,v.pmg,v.pem)))
            out[e]=v
    assert len(out)==len(pd.read_csv(R/'sample.csv'))+len(CONTROL)
    return out

@lru_cache()
def assignments():
    rows=list(csv.DictReader((R/'products.csv').open()))
    v={(int(x['epic']),int(x['campaign'])):x for x in rows}
    assert len(v)==len(rows)==len(roster(False))
    assert set(v)=={(e,c)for e,r in roster(False).items()for c in r.train}
    return v

def check():
    v=roster(False);z=assignments()
    earlier=check_prior()
    allowed={e for e,y in group().items()if y['primary']=='True'}
    group_samples=pd.read_csv(ROOT/'field.csv')
    assert len(group_samples)==7
    veto=set(json.loads((R/'geometry.json').read_bytes())['failed'])
    assert set(group_samples.loc[group_samples.clear,'epic'])-veto==set(v)-CONTROL
    assert sha(PLAN.read_bytes())==json.loads((R/'geometry.json').read_bytes())['plan_hash']

    assert (set(v)-CONTROL).issubset(allowed)
    for code in ('interlock','compacts','twovisit','deep','imaged','fill','serendip','triplet','relay'):
        assert not ((set(v)-CONTROL) & set(pd.read_csv(D/code/'sample.csv').epic))

    assert {r.train for r in v.values()}=={(5,),(6,)}
    for (e,c),q in z.items():
        assert q['status_source']==address(e,c,'mast')
        assert c in (5,6)and c not in v[e].test and v[e].train==(c,)
        if e in CONTROL:
            assert c==5 and q['status_role']=='spent_control'
            continue
        stamps=earlier[earlier.epic.eq(e)]
        for col,label in [('SFF','train'),('FCOR',q['archive'])]:
            row,=stamps[stamps.source.eq(label)].itertuples()
            assert row.campaign==c and row.sha256==q[col]and row.meta==q[col+'_receipt']
        if q['status_role']=='prior_standard':
            r,=stamps[stamps.source.eq('checks')].itertuples()
            assert r.sha256==q['standard_sha']
        else:assert q['status_role']=='status_only'and not q['standard_sha']
    for f in ('everest','everest2'):
        approved={(int(c['epic']),int(c['camp'])):c for c in csv.DictReader((D/f/'receipts.csv').open())}
        prior={(int(c['epic']),int(c['code'])):c for c in csv.DictReader((D/'inputs.csv').open())}
        for key,r in z.items():
            if r['source']!=f:continue
            assert r['FCOR']==approved[key]['sha256']and r['SFF']==prior[key]['sha256']
            assert not int(prior[key]['rows_withheld'])and r['FCOR_parent']==sha((D/f/'split.json').read_bytes())
            assert v[key[0]].role==r['role'] and r['SFF_parent']==LOCK
    print('Checked',len(v),'systems and',len(z),'prior discovery pairs.')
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
    if e not in roster():raise RuntimeError('Unallocated exposure')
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
    check()
