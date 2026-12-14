"""Summarize verified K2 discovery outputs without requiring any archive data."""
from pathlib import Path
import json,sys
import numpy as np,pandas as pd
from deep_catalog import R,F,sha
from block19_catalog import emit,pin
from deep_freeze import verify
KEY='b8e80c37cbdf9dedb0f9ca4aa71a34f3b616d2762d1bd5e3752e82d4a10b873e'
RAW=('inventory.csv','detrending.csv','grid.csv.gz','ranks.csv.gz','tests.csv.gz','events.csv.gz','peaks.csv.gz','residues.csv.gz','controls.csv','injections.csv')
def digest(name,files):
    blob=(json.dumps({str(p):sha(p.read_bytes()) for p in sorted(files)},indent=2)+'\n').encode()
    pin(F/name,blob)
    return sha(blob)
def checkfile(name):
    for p,h in json.loads((F/name).read_bytes()).items():assert sha(Path(p).read_bytes())==h,p
def signed(u):
    rows=[]
    for k,g in u.groupby(['injected_radius','sign']):
        hit=g['dip_rank']if k[1]>0 else g['rise_rank'];op=g['rise_rank']if k[1]>0 else g['dip_rank']
        covered=g.available.ge(3);strong=covered&g.z.ge(8.)
        rows.append(dict(radius=k[0],sign=k[1],total=len(g),at_least_3=covered.sum(),ranked=hit.gt(0).sum(),wrong=op.gt(0).sum(),
               first=hit.eq(1).sum(),matched=g.match_top6.sum(),screened=g.end_to_end.sum(),n_high=strong.sum(),
               ranked_high=(strong&hit.gt(0)).sum(),screened_high=(strong&g.end_to_end).sum()))
    return pd.DataFrame(rows)

def run():
    verify(KEY)
    data={k.split('.')[0]:pd.read_csv(F/k)for k in RAW}
    inv=data['inventory'];tests=data['tests'];ranks=data['ranks'];injections=data['injections']
    controls=data['controls']
    v=pd.read_csv(R/'sample.csv');ids=set(v.epic)
    P=pd.read_csv(R/'products.csv')
    assert len(inv)==len(P)==144 and set(zip(P.epic,P.campaign))==set(zip(inv.epic,inv.campaign))
    assert set(injections.epic)==ids and len(injections)==218 and injections.groupby('epic').sign.sum().eq(0).all()
    assert len(controls)==4 and set(controls.epic).isdisjoint(ids) and controls.epic.nunique()==3
    assert len(tests)==len(tests.drop_duplicates(['epic','rank','sign']))
    assert set(tests.epic).issubset(set(inv.epic))
    print('raw digest',digest('raw_sha256.json',[F/f for f in RAW]))
    x=tests[tests.epic.isin(ids)].copy()
    assert x['group'].ne('control').all()
    y=x[x.screen].sort_values('combined',ascending=False)
    leaders=y.drop_duplicates(['epic','sign'])
    # The following lookups are descriptive. Keep both signed populations,
    # including all independent diagnostic failures and all seed aliases.
    book=v[['epic','tid','r','prv','prg','pmg','pem','train','test','q16','q25']]
    emit(F/'leaders.csv',leaders.merge(book,on='epic',validate='many_to_one'))
    summary0=[]
    for label,g in [('all',v),*list(v.groupby('group'))]:
        for sg in (1,-1):
            q=x[(x.sign==sg)&x.epic.isin(g.epic)]
            sel=q[q.screen]
            top=leaders[(leaders.sign==sg)&leaders.epic.isin(g.epic)]
            r=ranks[ranks.epic.isin(g.epic)&ranks.sign.eq(sg)]
            summary0.append(dict(group=label,sign=sg,opportunities=len(g),ranks=len(r),tested=len(q),clocks=len(sel),
                stars=len(top),above6=int((top.combined>=6.).sum()),above7=int((top.combined>=7.).sum()),above8=int((top.combined>=8.).sum()),
                highest=top.combined.max(),median=top.combined.median()))
    sig=pd.DataFrame(summary0);emit(F/'comparison.csv',sig)
    cal=signed(injections);emit(F/'recovery.csv',cal)
    m=controls[['planet','dip_rank','rise_rank','n','z','drop','odd']]
    print('controls\n',m.round(3).to_string(index=False))
    print('signed\n',sig.round(3).to_string(index=False))
    print('injection\n',cal.to_string(index=False))
    print('first dimming per host')
    fields='epic group rank period epoch duration R combined protected_n protected_z fc_z ss_z protected_drop protected_odd near_power'.split()
    print(leaders[leaders.sign.eq(1)][fields].head(14).round(5).to_string(index=False))
    print('first brightening per host')
    print(leaders[leaders.sign.eq(-1)][fields].head(6).round(5).to_string(index=False))
    print('omitted or failed highest')
    print(x[~x.screen&x.sign.eq(1)].sort_values('combined',ascending=False).drop_duplicates('epic')[fields+['optimistic','shape','corroborated','credible','support']].head(6).round(3).to_string(index=False))
    return data
if __name__=='__main__':
    if '--check'in sys.argv:checkfile('sha256.json')
    run()
    if '--manifest'in sys.argv:
        files=[p for p in F.rglob('*')if p.is_file()and p.name!='sha256.json']
        files+=list(map(Path,('deep_report.py','deep_opportunity.py','deep_context.py','deep_margin.py','imaged_power.py','design/pdc_inputs.csv','design/fill/schedule.json','design/fill/model.json','design/deep/seal.json','design/deep/registration.json')))
        print('result digest',digest('sha256.json',files))
