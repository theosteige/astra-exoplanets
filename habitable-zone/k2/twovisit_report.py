"""Reconcile signed discovery outcomes after scoring, including controls and all misses."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from twovisit_catalog import R,F,CONTROL,rows,sha,keep,blob,emit,assignments,authorize
from twovisit_strict import gate
from twovisit_run import AUTH
SHA='fa6c5390e4dd619d4d469490d2a7edb9f3ff8aa8e0dd4c3faef593cb8ee07c75'
def table(k):
    p=F/(k+'.csv')
    return pd.read_csv(p if p.is_file()else F/(k+'.csv.gz'))
def audit():
    authorize(SHA)
    assert json.loads(AUTH.read_bytes())['registration_sha256']==SHA
    n=0
    for e,c in assignments():
        p=F/'status'/f'{e}_{c}.npz'
        with np.load(p,allow_pickle=False)as d:
            assert set(d.files)=={'TIME','SAP_QUALITY'}and d['TIME'].shape==d['SAP_QUALITY'].shape
            n+=len(d['TIME'])
    print('Status-only arrays',len(assignments()),'points',n)
    s=pd.read_csv(R/'sample.csv')
    def science(k):
        d=table(k);return d[d.epic.isin(s.epic)].copy()
    q=science('status');g=science('grid');v=science('ranks');z=science('tests')
    print('Masks',q[['n_pair','base','clean','strict','status_opt','missing','timeline_opt','usable']].sum().to_dict())
    print('Periods',g[['periods','phases_or_pairs','eligible']].sum().to_dict())
    assert set(q.epic)==set(s.epic)and len(q)==16
    qc=table('controls');u=table('injections')
    assert len(qc)==14 and len(u)==48
    assert set(u.epic)==set(s.epic)and set(qc.epic)==set(CONTROL)
    assert not qc.duplicated(['planet','sign']).any()and not u.duplicated(['epic','radius','sign']).any()
    assert not z.duplicated(['epic','rank','sign']).any()
    assert (z.pass_every==(z.screen&z.profile_pass)).all()and not (z.strict_triage&~z.pass_every).any()
    print('Retained ranks',v.groupby('sign').size().to_dict())
    print(z.groupby('sign').agg(diagnosed=('epic','size'),stars=('epic','nunique'),screen=('screen','sum'),profile=('profile_pass','sum'),joint=('pass_every','sum'),strict=('strict_triage','sum')).to_string())
    a=qc[qc.sign.eq(1)].copy();a['hit']=a.dip_rank.between(1,6);a['both']=a.epic.isin([212072539,212154564])
    m=qc[qc.sign.eq(-1)]
    passed=a.hit.sum()>=5 and a[a.both].hit.sum()>=2 and a.profile_pass.sum()>=5 and m.profile_pass.sum()<=1
    print(a[['planet','dip_rank','rise_rank','shape_n','shape_z','profile_pass']].round(2).to_string(index=False))
    print('Control eligibility',passed,'correct',a.hit.sum(),'dual',a[a.both].hit.sum(),'positive',a.profile_pass.sum(),'inverted',m.profile_pass.sum())
    u['available']=(u.n_clean5>0)&(u.n_clean18>0)&((u.n_clean5+u.n_clean18)>=3)
    w=u.groupby(['radius','sign']).agg(n=('epic','size'),available=('available','sum'),fixed=('fixed_shape','sum'),rank=('matched','sum'),
      screen=('screen','sum'),profile=('profile','sum'),joint=('end_to_end','sum'),strict=('strict_triage','sum')).reset_index()
    print(w.to_string(index=False));emit(F/'injection_totals.csv',w)
    h=z.sort_values('combined',ascending=False).drop_duplicates(['epic','sign'])
    print(h[h.sign==1][['epic','rank','period','epoch','combined','R','flux','protected_z','profile5_z','profile18_z','shape_z','screen','pass_every','strict_triage']].round(4).to_string(index=False))
    print(z[z.pass_every][['epic','sign','rank','period','combined','R','shape_z','strict_triage']].round(4).to_string(index=False))
    return passed
def seal():
    assert (F/'RESULTS.md').is_file()
    items={p for p in F.rglob('*')if p.is_file()and p.name!='sha256.json'}
    items.update([Path('twovisit_report.py'),Path('twovisit_context.py'),R/'registration.json',R/'seal.json'])
    keep(F/'sha256.json',blob({str(k):sha(k.read_bytes())for k in sorted(items)}))
    print('Result digest',sha((F/'sha256.json').read_bytes()))
if __name__=='__main__':
    audit()
    if '--seal'in sys.argv:seal()
