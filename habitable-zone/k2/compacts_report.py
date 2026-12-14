"""Read-only score and transport audit, subsequent to the exploratory search."""
from pathlib import Path
import json,sys
import pandas as pd,numpy as np
from compacts_history import R,F,sha,blob,keep,emit
from compacts_status import AUTH,verify_one
from compacts_catalog import authorize,assignments,CONTROL
from compacts_remnant import run as check_new
KEY='7fa263d33dc4d412a6fb8d1190dae65cbecdbae7c1983838ec2fd58c1cf695f9'
COMMIT='3dd15aa65794d229787d37f7428e399d677c013d'
def get(k):
    p=F/(k+'.csv')
    return pd.read_csv(p if p.exists()else p.with_suffix('.csv.gz'))
def audit():
    assert json.loads(AUTH.read_bytes())['registration_sha256']==KEY
    assert json.loads(AUTH.read_bytes())['commit']==COMMIT
    authorize(KEY);check_new()
    for e,c in assignments():
        if e in CONTROL:continue
        verify_one(e,c)
    g=pd.read_csv(R/'sample.csv')
    d=get('tests');z=d[~d.epic.isin(CONTROL)].copy()
    a=get('ranks');a=a[a.epic.isin(g.epic)]
    h=get('status');h=h[h.epic.isin(g.epic)]
    u=get('injections');c=get('controls');k=get('grid');k=k[k.epic.isin(g.epic)]
    assert len(g)==22 and len(h)==22 and set(g.epic)==set(h.epic)==set(u.epic)
    assert len(u)==132 and len(c)==8
    assert not u.duplicated(['epic','sign','radius']).any()
    assert not c.duplicated(['epic','sign','planet']).any()
    assert not z.duplicated(['epic','sign','rank']).any()
    assert set(z.epic).issubset(set(g.epic))
    assert (z.pass_every==(z.screen&z.profile_pass)).all()
    print('Exposure masks')
    print(h[['n_pair','base','clean','strict','status_opt','missing','timeline_opt','usable']].sum().to_dict())
    print('Trial counts')
    print(k[['periods','phases_or_pairs','eligible']].sum().to_dict())
    print('Signed retained',a.groupby('sign').size().to_dict())
    print(z.groupby('sign').agg(diagnosed=('epic','size'),stars=('epic','nunique'),screen=('screen','sum'),profile=('profile_pass','sum'),joint=('pass_every','sum')).to_string())
    print('Controls')
    print(c[['planet','sign','dip_rank','rise_rank','shape_n','shape_z','profile_pass']].round(2).to_string(index=False))
    print('Injections')
    w=u.assign(enough=u.n_clean>=3).groupby(['radius','sign']).agg(n=('epic','size'),enough=('enough','sum'),rank=('matched','sum'),screen=('screen','sum'),profile=('profile','sum'),passed=('end_to_end','sum')).reset_index()
    print(w.to_string(index=False))
    print('Top dimmings')
    print(z[z.sign==1].nlargest(8,'combined')[['epic','rank','combined','period','epoch','duration','R','shape_n','shape_z','shape_wing','ln_pulses','screen','pass_every']].round(3).to_string(index=False))
    emit(F/'injection_totals.csv',w)
    return z,g
def seal():
    assert (F/'RESULTS.md').exists()
    items={p for p in F.rglob('*')if p.is_file()and p.name!='sha256.json'}
    items.update({Path('compacts_report.py'),Path('compacts_remnant.py'),Path('compacts_context.py'),Path('compacts_geometry.py'),R/'registration.json',R/'seal.json'})
    keep(F/'sha256.json',blob({str(k):sha(k.read_bytes())for k in sorted(items)}))
    print('Result digest',sha((F/'sha256.json').read_bytes()))
if __name__=='__main__':
    audit()
    if '--seal'in sys.argv:seal()
