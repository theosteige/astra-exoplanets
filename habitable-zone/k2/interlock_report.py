"""Inventory and reconcile all signed outcomes. This never opens a discovery flux stream."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from interlock_catalog import R,F,CONTROL,sha,emit,assignments,authorize
from interlock_history import keep,blob
from interlock_status import AUTH,S,verify_one
from interlock_decide import calibration
SHA='31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e'
REMOTE='89b3ed03f458cb3b233e2ac0e16f72f8decf908e'
def table(k):
    p=F/(k+'.csv')
    return pd.read_csv(p if p.is_file()else F/(k+'.csv.gz'))
def optional(data,k):
    return data.get(k,pd.Series(np.nan,index=data.index))
def audit():
    authorize(SHA)
    release=json.loads(AUTH.read_bytes())
    assert release['registration_sha256']==SHA and release['commit']==REMOTE
    assert release['utc']>='2026-12-14T13:01:25'
    n=w=m=f=0; receipts=[]
    pairs=assignments()
    for e,c in sorted(pairs):
        if e in CONTROL:continue
        v=pairs[e,c]
        p=S/f'{e}_{c}.npz'
        fail=S/'failures'/f'{e}_{c}.json'
        if fail.exists():
            assert not p.exists() and len(json.loads(fail.read_bytes()))==4
            f+=1;continue
        verify_one(e,c)
        with np.load(p,allow_pickle=False)as d:
            assert set(d.files)=={'TIME','SAP_QUALITY'}and d['TIME'].shape==d['SAP_QUALITY'].shape
            n+=len(d['TIME']);w+=int(np.isfinite(d['TIME']).sum())
        b=json.loads(p.with_suffix('.json').read_bytes())
        receipts.append({k:b[k]for k in ('epic','campaign','role','start','end','url','sha256','n_raw','saved')})
        m+=len(b['failed'])
    assert len(receipts)+f==36
    emit(F/'status_inventory.csv',pd.DataFrame(receipts))
    transport=(F/'TRANSPORT.txt').read_text()
    t=[x for x in transport.splitlines()if x[:9].isdigit()]
    assert len(t)==36 and len(transport.split('RuntimeError: Disk floor'))==2
    for text,r in zip(t,receipts):
        e,c,role,nraw=text.split()
        assert (int(e),int(c),role)==(r['epic'],r['campaign'],r['role'])
    assert receipts[28]['end']<'2026-12-14T13:02:59'and receipts[29]['start']>='2026-12-14T13:03:56'
    print('Status-only inputs' ,len(receipts),'failures',f,'retries',m,'points',n,'finite',w)
    s=pd.read_csv(R/'sample.csv')
    def science(k):
        d=table(k);return d[d.epic.isin(s.epic)].copy()
    q=science('status');g=science('grid');v=science('ranks');z=science('tests')
    qc=table('controls');u=table('injections')
    assert set(q.epic)==set(s.epic)and len(q)==36 and q.missing_status.sum()==f
    assert len(qc)==8 and len(u)==216
    assert set(u.epic)==set(s.epic)and set(qc.epic)==CONTROL
    assert not qc.duplicated(['planet','sign']).any() and not u.duplicated(['epic','radius','sign']).any()
    assert not z.duplicated(['epic','rank','sign']).any()
    assert len(v[v.selected])==len(z)
    assert (z.legacy_pass==(z.screen&z.profile_pass)).all()
    assert not (z.finite_pass&~optional(z,'dt_gate').eq(True)).any()
    assert not (z.finite_pass&~optional(z,'dt_confirm').eq(True)).any()
    c=calibration(qc)
    decision=json.loads((F/'decision.json').read_bytes())
    assert all(c[k]==decision[k]for k in c)
    assert g.phases_or_pairs.sum()==decision['phases']
    print('Masks',q[['n_pair','base','clean','strict','status_opt','missing','timeline_opt','usable']].sum().to_dict())
    print('Periods',g[['periods','phases_or_pairs','eligible']].sum().to_dict())
    print('Retained ranks',v.groupby('sign').size().to_dict())
    for k in ('dt_gate','dt_confirm'):
        z[k]=optional(z,k).eq(True)
    z['n_local']=optional(z,'n_local').fillna(0).astype(int)
    z['supported']=optional(z,'n_usable').fillna(0).astype(int)
    counts=z.groupby('sign').agg(diagnosed=('epic','size'),stars=('epic','nunique'),screen=('screen','sum'),profile=('profile_pass','sum'),
        legacy=('legacy_pass','sum'),robust=('robust','sum'),cells=('n_local','sum'),supported=('supported','sum'),
        gate=('dt_gate','sum'),confirm=('dt_confirm','sum'),finite=('finite_pass','sum')).reset_index()
    print(counts.to_string(index=False));emit(F/'signed_totals.csv',counts)
    print(qc.reindex(columns='planet sign dip_rank rise_rank profile_pass dt_gate ln_dt_impulse ln_dt_pulses dt_z'.split()).round(4).to_string(index=False))
    print('Calibration',c)
    u['coverage']=optional(u,'n_clean').ge(3)
    u['visible']=u.usable&u.coverage
    u['available_pass']=u.end_to_end&u.visible
    totals=u.groupby(['radius','sign']).agg(n=('epic','size'),usable=('usable','sum'),visible=('visible','sum'),rank=('matched','sum'),
      screen=('screen','sum'),profile=('profile','sum'),legacy=('legacy_pass','sum'),robust=('robust','sum'),finite=('end_to_end','sum'),
      finite_visible=('available_pass','sum')).reset_index()
    print(totals.to_string(index=False));emit(F/'injection_totals.csv',totals)
    old=table('prior_overlap')
    assert set(old.epic)<=set(s.epic)and old.matched.ge(0).all()
    old=old.groupby(['epic','sign','rank']).matched.sum().reset_index()
    x=z.merge(old,on=['epic','sign','rank'],how='left',validate='one_to_one')
    print('Earlier summary',x.groupby('sign').matched.agg(['count',lambda y:y.gt(0).sum()]).to_dict())
    xi=x.merge(s[['epic','tid','train','test','group','prv','prg','pmg','pem','r','mass','lum']],on=['epic','group'],validate='many_to_one')
    xi=xi.sort_values(['sign','finite_pass','dt_gate','combined','epic','rank'],ascending=[False,False,False,False,True,True])
    h=xi.drop_duplicates(['epic','sign'])
    names='epic sign rank period epoch combined R flux protected_z dt_z ln_common ln_dt_impulse ln_dt_pulses matched screen dt_gate finite_pass'.split()
    emit(F/'primary_by_star.csv',h.reindex(columns=names+['p_dt','e_dt','d_dt','prv','prg','pmg','pem','tid','train','test','group']))
    print(h[h.sign.eq(1)].reindex(columns=names).head(10).round(4).to_string(index=False))
    return c
def seal():
    assert (F/'RESULTS.md').is_file()
    for line in (F/'context_lock.txt').read_text().splitlines()[2:]:
        h,p=line.split();assert h==sha(Path(p).read_bytes())
    assert (F/'context/clocks.csv.gz').is_file()
    items={p for p in F.rglob('*')if p.is_file()and p.name!='sha256.json'}
    items.update([Path('interlock_report.py'),Path('interlock_context.py'),Path('run_interlock.py'),Path('design/fill/model.json'),R/'registration.json',R/'seal.json'])
    keep(F/'sha256.json',blob({str(k):sha(k.read_bytes())for k in sorted(items)}))
    print('Result digest',sha((F/'sha256.json').read_bytes()))
if __name__=='__main__':
    audit()
    if '--seal'in sys.argv:seal()
