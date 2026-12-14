"""Audit a second discovery statistic on the original SPOC allocation.

No transfer of a sector between halves. Forecasts and claims of replication
are forbidden on any visit released before this search. Static inputs only.
"""
from pathlib import Path
from unittest.mock import patch
import datetime,gzip,sys,json,hashlib,io
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
import get_lc as lc, yield_ffi as field, revisit_inventory as ri
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'coherent'
W=Path('period_work')
R=ROOT/'reports'
SHA='cfc74c6ac20568613f473073dcf648d86aa34ee1b4212c17894f30e069d9065b'
V='210ffdb166785afe985bf26fd8004009a7425310cf1d4da0af28f1245c4595df'
def H(p):
    with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def current():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def freeze(p,b):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.is_file():assert p.read_bytes()==b,p
    else:
        with p.open('xb')as f:f.write(b)
def js(b):return (json.dumps(b,sort_keys=True,allow_nan=False,indent=1)+'\n').encode()
def csv(t):return gzip.compress(t.to_csv(index=False,float_format='%.14g').encode(),mtime=0)
def unpack(s):return {int(v)for v in str(s).split() if v not in ('nan','NA','<NA>')}
def tables():
    assert H(lc.OUT/'stars.csv')==SHA and H(lc.OUT/'visits.csv.gz')==V
    a,v=lc.init()
    assert len(a)==16468 and len(a[a.group=='split'])==8794
    return a,v

def spent():
    z=set()
    m={}
    for p in sorted([*R.glob('round*/*/scores.csv'),*R.glob('mixed*/*scores.csv')]):
        m[str(p.relative_to(ROOT))]=H(p)
        z.update(int(t)for t in pd.read_csv(p).tic)
    extra=set()
    for f in ['mixed_testing','mixed_pixels','external_pixels']:
        extra.update(int(x.name) for x in Path(f).iterdir()if x.name.isdigit())
    return z|extra,m
def nearest(x,y,coords):
    co=lambda a,rd:field.xyz(a[rd[0]].astype(float),a[rd[1]].astype(float))
    return 2*np.arcsin(np.minimum(1.,cKDTree(co(y,coords)).query(co(x,('ra16','dec16')))[0]/2.))*206264.806
def audit():
    t,v=tables()
    t=t[t.group!='pair'].copy()
    t['count_early']=[len(v[k]) for k in t.tic]
    t['count_late']=t.n-t.count_early
    t['ra']=t.ra16
    t['dec']=t.dec16
    t['cached']=[lc.path(k).is_file()for k in t.tic]
    used,logs=spent()
    old=ri.mdirs(ri.OLD)
    oc=ri.OLD/'results/search_cohorts.csv'
    old_all=set(old.tic)|set(pd.read_csv(oc).tic)
    for rel in ['data/lc','data/prep','data/focused','data/validation','data/tpf','data/sparse','results/focused']:
        old_all.update(int(p.stem) for p in (ri.OLD/rel).glob('*')if p.stem.isdigit())
    for rel in ['data/manifests/temporary_cache.csv','results/visits.csv','results/visits_catalog.csv']:
        p=ri.OLD/rel
        if p.is_file() and 'tic' in pd.read_csv(p,nrows=0):
            old_all.update(pd.read_csv(p,usecols=['tic']).tic.dropna().astype(int))
    t['prior']=t.tic.isin(used|old_all)
    t['spent']=t.tic.isin(used)
    before=ri.sources()
    more=[ROOT/'frontier/stars.csv.gz',ROOT/'far/far1/stars.csv',
          Path('ttv/innerguard/screen.csv'),Path('ttv/conservative/pairs.csv'),
          Path('ttv/fallback/pairs.csv')]
    for relative in ['new_near','other_near','more_hosts','short_hosts','ps_compact']:
        more.append(ri.OLD/'results'/f'{relative}.csv')
    filtered=[x for x in before if not str(x).startswith('survey/')]
    # Coordinates from the first campaign. An automatic match on a nearby
    # signal should never be mistaken for a new time series at this target.
    previous=pd.read_parquet(ri.IDX/'coordinates.parquet',columns=['tic','ra','dec'])
    previous=previous[previous.tic.isin(old_all)].dropna()
    assert len(previous)
    t['old_sep']=nearest(t,previous,('ra','dec'))
    m={'releases':logs,'nonreport_paths':sorted(used),'previous_count':len(old_all),
       'previous_paths':H(oc),'previous_pos':H(ri.IDX/'coordinates.parquet')}
    with patch.object(ri,'sources',lambda:filtered+more):
        t=field.fields(t,m,checkold=False)
    print('guard inputs',len(m['explicit_guards']),flush=True)
    print([(q['file'],q['same'],q['close'])for q in m['explicit_guards']if q['same']>5 or q['close']>50],flush=True)
    # Joint search protection across all of our own previous reserved-sector tests.
    previous=pd.read_csv(ROOT/'survey/stars.csv',low_memory=False)
    both=pd.read_csv(ROOT/'survey/hybrid/stars.csv.gz').drop_duplicates('tic')
    blocked=pd.concat([previous,both]).drop_duplicates('tic')
    blocked=blocked[blocked.tic.isin(used)].dropna(subset=['ra16','dec16'])
    t['past_sep']=nearest(t,blocked,('ra16','dec16'))
    # Record other late sectors from the earlier two-minute/FFI split
    # without retrieving fluxes or changing roles.
    f=pd.read_csv(ROOT/'survey/hybrid/visits.csv.gz')
    a=t.set_index('tic')
    k1=f[(f.reserved)&f.tic.isin(a.index)]
    k2=f[(~f.reserved)&f.tic.isin(a.index)]
    sr={k:unpack(row.reserve) for k,row in a.iterrows()}
    sd={k:{i for i,_,_ in v[k]} for k in a.index}
    assert all(j not in sd[k]for k,j in k1[['tic','sector']].to_numpy())
    assert all(j not in sr[k]for k,j in k2[['tic','sector']].to_numpy())
    extra={k:' '.join(map(str,sorted(set(h.sector)-sr[k])))for k,h in k1.groupby('tic')}
    t['late_only']=[extra.get(k,'')for k in t.tic]
    t['n_extra']=[len(unpack(x))for x in t.late_only]
    # nearby.csv is a static GCNS match table made by the earlier match.py.
    # Actual earlier enrolment or evidence of access is excluded above.
    inv=ri.OLD/'results/nearby.csv'
    m['static_inventory']=H(inv)
    m['previous_observation_ids']=sorted(old_all)
    t['in_old_catalog']=t.tic.isin(pd.read_csv(inv,usecols=['tic']).tic)
    every=pd.concat([previous,both]).dropna(subset=['ra16','dec16']).drop_duplicates('tic')
    assert not(set(t.tic)-set(every.tic))
    dirs=lambda a:field.xyz(a.ra16,a.dec16)
    tree=cKDTree(dirs(every))
    d,_=tree.query(dirs(t),k=2)
    assert np.max(d[:,0])<1.e-7
    t['other_sep']=2*np.arcsin(np.minimum(1.,d[:,1]/2.))*206264.806
    t['active']=(t.other_sep>315)&~t.known&~t.prior&(t.old_sep>315)&(t.guard>315)&(t.past_sep>315)
    assert np.all(t.count_late>0)
    t['check']=t['group'].eq('control')
    t['rank16']=np.minimum(t.zs*np.sqrt(t.count_early/t.n)/6.8,
                     t.zs*np.sqrt((t.count_late+.45*t.n_extra)/t.n)/4.)*1.6**2
    t=t.sort_values(['check','cached','rank16'],ascending=False)
    for name,z in t[t.active|t.check].groupby(['cached','check']):
        print(name,len(z),z.count_early.sum(),z.count_late.sum(),z.n_extra.sum(),(z.rank16>1.).sum(),(z.n>=6).sum())
    W.mkdir(exist_ok=True)
    t.to_csv(W/'eligibility.csv.gz',index=False,float_format='%.14g')
    (W/'prior_inventory.json').write_bytes(js(m))

def rv_guard(t):
    # Distinct instruments do not constitute a matched RV test if the epochs
    # are already spent. Also guard sky positions independently of any numeric ID.
    rows=[];links={}
    for dirname in ['rv_neid','rv_south']:
        path=ROOT/dirname/'protocol/protocol_and_split_lock.json'
        links[str(path.relative_to(ROOT))]=H(path)
        for r in json.loads(path.read_bytes())['targets']:
            rows.append((r['ra_deg'],r['dec_deg'],str(r.get('gaia_source_id',r.get('gaia_dr3_id')))))
    assert len(rows)==79
    a=pd.DataFrame(rows,columns=['ra','dec','source'])
    t['rv_sep']=nearest(t,a,('ra','dec'))
    t['rv_guard']=(t.rv_sep<=315)|t.source_id.astype(str).isin(a.source)
    t['consider']=t.active&~t.rv_guard
    return t,links

def freeze_inputs():
    import tess_receipts as tr
    allstars,early=tables()
    t=pd.read_csv(W/'eligibility.csv.gz',dtype={'source_id':str,'reserve':str,'late_only':str})
    t,links=rv_guard(t)
    s=allstars.set_index('tic').loc[t.tic]
    assert (t.source_id.to_numpy()==s.source_id.astype(str).to_numpy()).all()
    print('RV guard on otherwise eligible',t.query("rv_guard & active").tic.tolist(),flush=True)
    t['wave']=np.where(t.check,'control',np.where(t.consider,np.where(t.cached,'cache','restore'),'exclude'))
    eligible=t[t.wave!='exclude']
    ids=set(eligible.tic)
    link_caches={}
    source={}
    for f in sorted(tr.BASE.glob('discovery_*.jsonl.gz')):
        links[str(f)]=H(f)
        for r in tr.catalog(f):
            k=r['tic']
            if r['typ']!='spoc' or k not in ids:continue
            assert k not in link_caches
            tr.allowed('spoc',k,r['m'],(early,None,None))
            link_caches[k]=r['h'];source[k]=str(f)
    for r in eligible[eligible.cached].itertuples():
        k=r.tic
        x=tr.getentry('spoc',k,(early,None,None))
        if k not in link_caches:
            link_caches[k]=x['h'];source[k]='coherent/inplace.jsonl.gz'
        else:assert x['h']==link_caches[k]
    print('signed',len(link_caches),'in place',sum(v.startswith('coherent/') for v in source.values()),flush=True)
    assert ids==set(link_caches),list(ids-set(link_caches))[:9]
    assert set(eligible.query('check').tic)==set(allstars.query("group=='control'").tic)
    late=pd.read_csv(lc.OUT/'visits.csv.gz')
    assert late[['tic','sector']].duplicated().sum()==0
    store='coherent/inplace.jsonl.gz'
    def memos():
        for k,f in sorted(source.items()):
            if f==store:yield js1(tr.getentry('spoc',k,(early,None,None)))
    t['record']=t.tic.map(source)
    t['hash']=t.tic.map(link_caches)
    for i in eligible.itertuples():
        assert unpack(i.sectors)==unpack(i.reserve)|{o[0]for o in early[i.tic]}
        assert not (unpack(i.reserve)|unpack(i.late_only))&{o[0]for o in early[i.tic]}
    freeze(D/'inplace.jsonl.gz',gzip.compress(b''.join(memos()),mtime=0))
    freeze(D/'inventory.json',(W/'prior_inventory.json').read_bytes())
    freeze(D/'cohort.csv.gz',csv(t))
    visits=late[late.tic.isin(ids)]
    freeze(D/'cadence.csv.gz',csv(visits))
    for f in [D/'inplace.jsonl.gz',D/'inventory.json',D/'cohort.csv.gz',D/'cadence.csv.gz',D/'ALLOCATION.md',
              ROOT/'survey/hybrid/visits.csv.gz',ROOT/'survey/stars.csv',ROOT/'survey/visits.csv.gz',
              ROOT/'survey/sample.lock.json',*[ROOT/'src'/(x+'.py') for x in
              ('coherent_plan','get_lc','tess_receipts','whiten','find','select_stars','yield_ffi','revisit_inventory')]]:
        links[str(f.relative_to(ROOT))]=H(f)
    info={}
    for g,r in t.groupby('wave'):
        info[g]=list(map(int,(len(r),sum(r.count_early),sum(r.count_late),sum(r.n_extra))))
    print(info,flush=True)
    seal=D/'allocation.json'
    if not seal.exists():freeze(seal,js(dict(utc=current(),dependencies=links,counts=info)))
    assert json.loads(seal.read_bytes())['dependencies']==links
    freeze(D/'allocation.sha256',(H(seal)+'  allocation.json\n').encode())
    print(H(seal))

def js1(r):
    return (json.dumps(r,separators=(',',':'))+'\n').encode()
def verify(verify_caches=False):
    seal=D/'allocation.json'
    assert H(seal)==(D/'allocation.sha256').read_text().split()[0]
    a=json.loads(seal.read_bytes())
    for k,v in a['dependencies'].items():
        assert H(ROOT/k)==v,k
    t=pd.read_csv(D/'cohort.csv.gz',dtype={'source_id':str,'reserve':str,'late_only':str})
    t['reserve']=t.reserve.fillna('');t['late_only']=t.late_only.fillna('')
    v=pd.read_csv(D/'cadence.csv.gz')
    assert t.tic.is_unique and not v[['tic','sector']].duplicated().any()
    g=set(t[t.wave!='exclude'].tic);assert set(v.tic)==g
    assert ((t.consider==(t.active & ~t.rv_guard)) & (~t.consider| ~t.check)).all()
    roles={k:set(r.sector)for k,r in v.groupby(['tic','reserved'])}
    for r in t[t.tic.isin(g)].itertuples():
        k=r.tic
        assert roles[k,True]==unpack(r.reserve) and roles[k,False]==unpack(r.sectors)-unpack(r.reserve)
        assert not (roles[k,False]&unpack(r.late_only))
        if verify_caches and r.cached:assert H(lc.path(k))==r.hash
    return t,v

def read(r):
    # Feeding the templates any holdout is a hard error, including other
    # extractions of the same visit or an incomplete discovery archive.
    assert r.wave in ('cache','control','restore')
    assert H(lc.path(r.tic))==r.hash
    items=list(lc.unpack(r.tic))
    assert {item[0]['SECTOR']for item in items}==unpack(r.sectors)-unpack(r.reserve)
    return items
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if sys.argv[1]=='audit':audit()
    elif sys.argv[1]=='register':freeze_inputs()
    elif sys.argv[1]=='verify':
        t,v=verify(True)
        print('Verified',len(v),t.wave.value_counts().to_dict())
    else:raise ValueError(sys.argv)

