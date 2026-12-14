"""Audit the supplementary census without opening observation files."""
from pathlib import Path
import json,sys
import pandas as pd
import numpy as np
from faint19_data import NEW,RESULTS,sha,pin,emit,read,authorize,groups,masked
from extended19_stress import test

SEAL='277d719e758b13afdd8c1d7de2b09dd2255810c411fcd187dc00dc2b782a70e4'
KEY=['epic','rank','sign']


def table(name):
    path=RESULTS/(name+'.csv')
    if not path.exists():path=RESULTS/(name+'.csv.gz')
    return read(path)


def verify():
    a=json.loads((RESULTS/'authorized.json').read_bytes())
    q=json.loads((RESULTS/'results.json').read_bytes())
    assert q['plan']==a['plan']==SEAL==sha((NEW/'plan.json').read_bytes())
    for key,h in q['products'].items():assert sha(Path(key).read_bytes())==h
    x=table('inventory')
    assert len(x)==460 and x.epic.is_unique
    s=x[x.role=='discovery']
    assert len(s)==441 and set(s.epic)==set(read(NEW/'sample.csv').epic)
    assert s.retained.sum()==1073575 and s.excluded.sum()==376367
    assert not ((s.L_archived_edge>=s.left)|(s.R_archived_edge<s.right)).any()
    for side in ('L','R'):
        assert (x[side+'_shutter_d'].dropna()>=.25).all()
    assert (x.analysis_gap_d.dropna()>=19.50).all()
    controls=x[x.role=='masked_control']
    assert len(controls)==19
    prior=table('matched')
    prior=prior[prior.donor.notna()].copy()
    assert (prior.native_left>=prior.matched_left).all()and(prior.native_right>=prior.matched_right).all()
    assert set(prior.donor.astype(str)).isdisjoint(set(controls.epic))
    print('Retained',len(s),'complete',sum(s.complete),'incomplete',s.loc[~s.complete,'epic'].tolist())
    print('Raw and shutter gap',s.nearest_gap_d.min(),s.analysis_gap_d.min(),s.analysis_gap_d.median())
    print('Controls',len(prior),'matched',prior.donor.notna().sum(),
          'removed',int((prior.native_left+prior.native_right-prior.matched_left-prior.matched_right).sum()))
    return s


def calibrate():
    known=table('known')
    assert not known.duplicated(['epic','sample','name','sign']).any()
    print('All published controls')
    print(known.groupby(['sample','in_grid','sign','can_repeat']).recovered.agg(['size','sum']))
    covered=known[known.in_grid&known.can_repeat]
    print('Misses',covered.loc[(covered.sign==1)&~covered.recovered,['sample','name']].to_dict('records'))
    t=table('injection');d=t[~t.missing].copy()
    assert not d.duplicated(['epic','family','sign']).any()
    v=d.groupby(['epic','family'],as_index=False).agg(n=('sign','size'),balance=('sign','sum'),
                                                     clock_p=('p','nunique'),clock_e=('e','nunique'))
    assert (v.n==2).all()and (v.balance==0).all()and(v.clock_p==1).all()and(v.clock_e==1).all()
    print('Synthetic unavailable',sum(t.missing),'prior matches',d.prior_match.sum())
    print(d.groupby(['family','sign','can_repeat']).recovered.agg(['size','sum']))
    hist=d.groupby(['family','sign','radius','can_repeat'],as_index=False).agg(n=('epic','size'),
        recovered=('recovered','sum'),prior=('prior_match','sum'))
    emit(RESULTS/'sensitivity.csv',hist)


def review():
    x=verify();calibrate()
    grid=table('grid');a=grid[grid['sample']=='discovery']
    print('Search stars',a.epic.nunique(),'phases',a.phase_count.sum(),'supported phases',a.supported.sum())
    q=table('fold');q=q[q['sample']=='discovery']
    f=table('review')
    detail=table('events')
    assert not q.duplicated(KEY).any()and not f.duplicated(KEY).any()
    views=detail.groupby(KEY,as_index=False).agg(n_event=('center','size'),peak=('top','max'),
            min_npeer=('peers','min'),common_stack=('z_peer','max'),worst_anti=('anti','max'),
            worst_opposite=('peak_wing','max'),leverage=('core_share','max'))
    g=f.merge(views,on=KEY,how='left',validate='one_to_one')
    g=g.merge(q[KEY+['min_arm','n','first_forecast','max_loss','min_coverage','order','z']],on=KEY,validate='one_to_one')
    g=g.merge(read(NEW/'sample.csv')[['epic','tid','Gaia','tm_name','train','Tmag','mass','r','t','sectors','prv','prg','pmg','pem','imaging']],on='epic',validate='many_to_one')
    g['nominal']=g.optimistic&(g.radius<=2.5)
    assert len(g)==len(f)
    counts=[]
    for sg in (1,-1):
        for name,b in [('retained',q),('initial',g),('supported',g[g.supported]),('review',g[g.review]),
                       ('nominal_review',g[g.review&g.nominal]),('rocky_review',g[g.review&g.nominal&(g.radius<=1.6)])]:
            z=b[b.sign==sg]
            counts.append(dict(sign=sg,stage=name,rows=len(z),stars=z.epic.nunique()))
    counts=pd.DataFrame(counts);emit(RESULTS/'counts.csv',counts)
    print(counts.to_string(index=False))
    follow=g[g.supported].sort_values(['review','sign','z_clean'],ascending=False)
    emit(RESULTS/'support.csv',follow)
    print('Dim support')
    print(follow[follow.sign==1]['epic tid train period epoch ratio radius z_clean z_raw drop_min core_min common severe opposing review nominal'.split()].round(4).to_string(index=False))
    print('AO rows')
    print(g[g.imaging.notna()][['epic','sign','period','z_clean','supported','review']].round(3).head(20).to_string(index=False))
    if not len(follow):return
    edge=table('edge')
    valid=edge[edge.valid].copy()
    out=[]
    for keys,group in valid.groupby(KEY+['model','degree','width']):
        m={k:v for k,v in zip(KEY+['model','degree','width'],keys)}
        z=lambda h:m['sign']*h.u.sum()/np.sqrt(h.w.sum())if len(h)else np.nan
        good=group[group.truncated==False]
        side=group[group.truncated==True]
        out.append(dict(**m,bracket=len(good),partial=len(side),z_regular=z(good),z_partial=z(side),
                        z_all=z(group)))
    w=pd.DataFrame(out);emit(RESULTS/'edge_summary.csv.gz',w)
    for r in follow[(follow.sign==1)&follow.review].itertuples():
        v=w[(w.epic==r.epic)&(w['rank']==r.rank)&(w.sign==r.sign)]
        print('Edge',r.epic,r.rank,len(v),v.z_all.min(),v.z_all.max(),v.partial.max(),v.z_partial.median())


def release():
    q=json.loads((RESULTS/'results.json').read_bytes())
    items={Path(k)for k in q['products']}
    items.update(RESULTS/k for k in ('authorized.json','results.json','sensitivity.csv','counts.csv','support.csv','REPORT.md'))
    if (RESULTS/'edge_summary.csv.gz').exists():items.add(RESULTS/'edge_summary.csv.gz')
    items.update((Path('postfaint.py'),Path('extended19_stress.py'),Path('postextended.py'),Path('masked_review.py')))
    items.update(RESULTS/v for v in ('review_diagnostics.csv','visible.csv') if (RESULTS/v).exists())
    items.update(RESULTS/('stress_'+v+'.csv')for v in ('combined','models','events','harmonics','gap'))
    items.update(Path(k+'.py')for k in ('gap_projection','masked_review','visible_review'))
    items.update(RESULTS/k for k in ('projection.csv.gz','projection_events.csv.gz','visible.csv',
        'review_diagnostics.csv','cadence_coverage.csv','nearby_flux.csv.gz'))
    for docname in ('CONDITIONAL.md','conditional_inputs.json'):
        items.add(Path('findings/unused19')/docname)
    doc={str(k):sha(k.read_bytes())for k in sorted(items)}
    pin(RESULTS/'release.json',(json.dumps(doc,indent=2)+'\n').encode())
    print('Release',len(doc),sha((RESULTS/'release.json').read_bytes()))


if __name__=='__main__':
    review()
    if '--stress'in sys.argv:
        authorize(SEAL)
        test(table('support'),groups(),masked,RESULTS)
    if '--release'in sys.argv:release()
