"""Build and verify a direction-disjoint FFI discovery allocation from static metadata."""
import json,hashlib,shutil,sys
from pathlib import Path
import numpy as np,pandas as pd
from yield_ffi import W,TOP,utc,hashf,offsets,cKDTree
from select_stars import hz_bound
S=TOP/'frontier'
CODE=['frontier_phase.py','frontier_discovery.py','yield_ffi.py','hybrid_ffi.py','mixed_search.py','sequences.cpp','whiten.py','find.py','select_stars.py','hybrid_design.py','get_lc.py']
FILES=['ALLOCATION.md','stars.csv.gz','sectors.csv.gz','control_receipts.json','origins.json']
def gz(x,p):
    x.to_csv(p,index=False,compression={'method':'gzip','compresslevel':6,'mtime':0},float_format='%.14g')
def build():
    assert not (S/'split.json').exists()
    r=W/'population.csv.gz';a=pd.read_csv(r)
    g=Path('ffi2/roster.csv');b=pd.read_csv(g);wide=b[b.tars_ok]
    a['wide']=np.minimum.reduce([2*np.arcsin(cKDTree(offsets(wide,'ra','dec',y)).query(offsets(a,'ra','dec',y))[0]/2)*206264.806 for y in [0,5,11]])
    gate=(a.wide>1070)&(a.sep>335)&((a.gal_b.abs()>5)|(a.floor>=.75))&(a.ruwe<1.29)
    a=a[gate].copy()
    a['tier']=np.select([a.floor>=.5,a.floor>=.4],['A','B'],default='C')
    a['order']=np.arange(len(a))+1
    assert not set(a.source_id)&set(b.source_id)
    assert not set(a.source_id)&{int(p.stem)for p in Path('ffi/train').glob('*.json')if p.stem.isdigit()}
    assert not a.known.any() and a.guard.min()>315 and a.match2min.min()>315 and a.ecl.abs().min()>=15
    c=Path('ffi/cohort.csv');v=Path('ffi/sectors.csv.gz');p=Path('ffi/positive_controls.csv')
    ctr=pd.read_csv(c,low_memory=False).iloc[:6].merge(pd.read_csv(p)[['target','tic','period_published']],how='left',left_on='control',right_on='target')
    assert len(ctr)==6 and ctr.tic.notna().all()
    ctr['tier']='check';ctr['order']=np.arange(len(ctr))-5
    visits=pd.read_csv(v)
    z=pd.concat((ctr,a),ignore_index=True)
    for nm,seff in zip(['prv','prg','pmg','pem'],hz_bound(z.teff)):
        z[nm]=365.256*(z.lum/seff)**.75/np.sqrt(z.mass)
    z['td']=24*.07562*z.rad*(z.prg/z.mass)**(1/3)
    z['hzmin']=np.maximum(2.,.76*z.prv)
    z['hzmax']=np.minimum(145.,1.22*z.pem)
    cols='order tier source_id name_2mass ra dec pmra pmdec parallax tmag gal_b ecl rad mass teff lum ruwe ipd_frac_multi_peak n nlate noise d t floor guard match2min wide sep prv prg pmg pem td hzmin hzmax control tic period_published'.split()
    z=z[cols]
    z['tic']=z.tic.fillna(0).astype('int64')
    v0=visits[visits.source_id.isin(z.source_id)].copy()
    v0=v0.merge(z[['source_id','order','tier']],on='source_id',validate='m:1').sort_values(['order','sec'])
    v0['role']=np.select([v0.sec.gt(55),v0.tier.eq('check')],['closed','spent'],default='explore')
    assert not v0.duplicated(['source_id','sec']).any()
    assert (v0[v0.sec<=55].groupby('source_id').size().reindex(z.source_id).values==z.n).all()
    control={}
    for i in ctr.source_id:
        f=Path(f'ffi/train/{i}.json')
        u=json.loads(f.read_bytes())['sectors']
        assert {int(s)for s in u}==set(v0.loc[v0.source_id.eq(i)&v0.role.eq('spent'),'sec'])
        control[str(i)]={s:{k:d[k] for k in ['sha256','size','retrieved_utc']}for s,d in u.items()}
    (S/'control_receipts.json').write_text(json.dumps(control,indent=1)+'\n')
    gz(z,S/'stars.csv.gz');gz(v0,S/'sectors.csv.gz')
    shutil.copyfile(W/'origins.json',S/'origins.json')
    q=json.loads((S/'origins.json').read_bytes())
    assert all(hashf(f)==v for f,v in q['parent'].items())
    assert any(i['file']==str(g)and i['sha256']==hashf(g)for i in q['explicit_guards'])
    print('n',len(a),a.groupby('tier').n.agg(['size','sum']),pd.crosstab(v0.tier,v0.role))
    return {'population':hashf(r),'source_control':hashf(p),'source_tars':hashf(g),'source_beta':hashf('ffi/frontier_proposal.json')}
def lock():
    pre=build()
    inputs={str(f.relative_to(TOP)):hashf(f)for f in [TOP/'src'/k for k in CODE]+[S/k for k in FILES]}
    path=S/'split.json'
    j=dict(utc=utc(),permit='Only S1-55 TGLC products labelled explore or spent. Every other measurement stays closed.',sources=pre,inputs=inputs)
    with path.open('x')as h:json.dump(j,h,indent=1);h.write('\n')
    path.with_suffix('.sha256').write_text(hashf(path)+'  split.json\n')
    print(hashf(path));verify()
def verify():
    p=S/'split.json'
    assert hashf(p)==p.with_suffix('.sha256').read_text().split()[0]
    doc=json.loads(p.read_bytes())
    for k,h in doc['inputs'].items():assert hashf(TOP/k)==h,k
    z=pd.read_csv(S/'stars.csv.gz',low_memory=False);v=pd.read_csv(S/'sectors.csv.gz')
    assert z.source_id.is_unique and z.order.is_unique
    assert v.sec.between(1,112).all()and (v.role.eq('closed')==v.sec.gt(55)).all()
    assert (v[v.role.ne('closed')].role.eq('spent')==v[v.role.ne('closed')].tier.eq('check')).all()
    assert not v.duplicated(['source_id','sec']).any()
    assert ((z.set_index('source_id').n.sort_index()-v[v.role.ne('closed')].groupby('source_id').size())==0).all()
    assert ((z.set_index('source_id').nlate.sort_index()-v[v.sec.between(56,110)].groupby('source_id').size())==0).all()
    sc=z[z.tier.ne('check')]
    assert sc.source_id.min()>0 and sc.guard.min()>315 and sc.wide.min()>1070 and sc.sep.min()>335
    assert z.hzmin.min()>0 and (z.hzmax>z.hzmin).all()
    obs={int(k):tuple(t.itertuples(index=False))for k,t in v[v.role.ne('closed')].groupby('source_id',sort=False)}
    return z,obs,json.loads((S/'control_receipts.json').read_bytes())
if __name__=='__main__':
    if sys.argv[1]=='lock':lock()
    elif sys.argv[1]=='build':build()
    elif sys.argv[1]=='check':print(len(verify()[0]),hashf(S/'split.json'))

