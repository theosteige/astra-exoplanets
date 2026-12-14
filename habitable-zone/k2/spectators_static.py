"""Offline replay of the group, prior-visit, header and static-only catalog audit."""
from pathlib import Path
from spectators_history import D,R,B,ROOT,GUARD,PLAN,rows,sha,blob,keep,emit,group,check_prior
from spectators_headers import geometry
from interlock_field import review
import sys,io,gzip,csv,json,math
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from singlefold_catalog import table
V=R/'audit'
C=V/'sources'
F=V/'fields'
COLS={'epic':str,'tid':str,'Gaia':str,'center':str,'train':str,'test':str}
TESS={'survey','hybrid','FFIused','past_nearby','past_other_near','TESSprior','earlier'}
def stage():
    for x in 'census guard filter_roles chronology catalogs setup derive'.split():
        keep(C/(x+'.py'),(B/(x+'.py')).read_bytes())
    keep(C/'allocate.py',Path('design/interlock/audit/sources/allocate.py').read_bytes())
    keep(V/'PROPOSAL.md',(B/'PROPOSAL.md').read_bytes())
    for k in 'member guard guarded strata accepted prospective components all_pairs late directions files positions tess_roles tess_footprint tess_receipts_full'.split():
        p=B/(k+'.csv')
        keep(V/(k+'.csv.gz'),gzip.compress(p.read_bytes(),mtime=0))
    for k in 'inputs tess_history catalog_plan'.split():
        keep(V/(k+'.json'),(B/(k+'.json')).read_bytes())
    p=Path('../ttv/cascade/pairs.csv')
    assert sha(p.read_bytes())=='f34fcf5071455c6748950f56a723092e06b62f08f3ee47844ff14223b1bfc978'
    emit(V/'cascade.csv',pd.read_csv(p,usecols=['KIC','ra','dec']))
    for p in (B/'fields').rglob('*'):
        if p.is_file():
            assert p.suffix in ('.gz','.json')
            keep(V/p.relative_to(B),p.read_bytes())
def load(n):
    return pd.read_csv(V/(n+'.csv.gz'),dtype=COLS)
def audit():
    g=json.loads((V/'inputs.json').read_bytes())['guards']
    assert len(g)==135 and TESS<=set(g)
    x=load('strata');z=load('guard');m=x[x.group_admit]
    assert len(x)==len(z)==54 and len(m)==37 and m.component.nunique()==m.primary.sum()==7
    assert m.primary.equals(m.epic.eq(m.center))and not z.peers_duplicate.any()
    assert set(m.epic)==set(str(v)for v in group())and m.prior_tic.sum()==0
    assert (m.idproof&m.ntic.eq(1)&m.epochcheck.lt(2.)&m.alternate_product.notna()&m.prior.isna()).all()
    assert (m.TESS.eq('forbidden')&m.other_external.eq('forbidden')).all()
    assert m.protected_nearest.ge(400.+m['pad']).all()
    for k,r in g.items():
        if k in ('FFIinitial','peers')or k in TESS:continue
        assert z.loc[m.index,k+'_arcsec'].ge(max(400.,r['limit'])+m['pad']).all(),k
        assert not z.loc[m.index,[k,k+'_duplicate']].any().any(),k
    for j,y in m.iterrows():
        allowed=set(str(y.exclusions).split('|'))-{'nan',''}
        assert allowed<=TESS and (not y.group_clear or not allowed)
    assert x.group_admit.equals(x.admit.groupby(x.component).transform('all'))
    status=load('tess_roles');receipts=load('tess_receipts_full');key=['tid','sector','product']
    assert status.empty and receipts.empty
    assert m.train.isin(['5','6']).all()and m.test.isin(['17','18']).all()
    cascade=pd.read_csv(V/'cascade.csv')
    assert len(cascade)==35 and cascade.dec.min()-x.dec.max()>.5
    assert not set(x.epic)&set(pd.read_csv('design/interlock/audit/member.csv.gz',dtype=COLS).epic)
    assert not set(x.epic)&set(pd.read_csv('design/repeat079/passages.csv',dtype=COLS).epic)
    assert not set(load('late').epic)&set(m.epic)
    assert {'212596094','212790999'}<=set(load('late').epic)
    assert len(check_prior())==55
    import importlib.util
    spec=importlib.util.spec_from_file_location('interlock_allocate',C/'allocate.py')
    graph=importlib.util.module_from_spec(spec);spec.loader.exec_module(graph)
    t=table(D/'sample.csv');pos=graph.rows(t);n,s,_=pos.shape
    edges=cKDTree(pos.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200.)),output_type='ndarray')//s
    i,j=np.unique(edges[edges[:,0]!=edges[:,1]],axis=0).T
    nc,lab=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)),directed=False)
    assert nc==2363 and n==5156
    prior=load('late')
    tree=cKDTree(graph.rows(prior).reshape(-1,3))
    close=[];swept={}
    for u in m[m.primary].itertuples():
        b=t.index[t.epic==u.epic][0]
        subset=t.index[lab==lab[b]]
        assert set(t.iloc[subset].epic)==set(m[m.center==u.epic].epic)
        assert set(t.iloc[subset].train)=={u.train}and set(t.iloc[subset].test)=={u.test}
        assert u.train in ('5','6') and u.test in (('16','18')if u.train=='5'else('17',))
        gaps=[graph.sep(pos[i],pos[j])for i in subset for j in subset if i<j]
        pairs=[graph.sep(pos[b],pos[j])for j in subset if j!=b]
        assert min(gaps)<150. and min(pairs)>=150.
        assert np.isclose(min(pairs),u.dtarget) and np.isclose(min(gaps),u.dgroup)
        assert len(subset)>=3 and u.test==('18' if u.train=='5' else '17')
        swept[u.epic]=len(subset);close.extend(gaps)
        near=tree.query(pos[subset].reshape(-1,3),workers=1)[0].min()
        assert np.degrees(2.*np.arcsin(.5*near))*3600.>405.
    print('Graph',nc,'components,',len(m),'clear members, minimum',min(close))
    q=load('prospective')
    assert set(q.epic)==set(m[m.primary].epic)
    pilot=pd.read_csv('design/deep/audit/power.csv.gz',dtype=COLS)
    for k in 'prv prg pmg pem mass r t q16 q25'.split():
        assert np.allclose(q[k],pilot.set_index('epic').loc[q.epic,k],rtol=1e-12,atol=1e-10)
    direct,changes=review('spectators',V)
    assert direct.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode()==(ROOT/'field.csv').read_bytes()
    dates={'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','https://vizier.idia.ac.za/viz-bin/asu-tsv','https://vizier.cds.unistra.fr/viz-bin/asu-tsv'}
    for r in m[m.primary].itertuples():
        for tag in ('gaia','vsx'):
            fn=f'{tag}_{r.epic}.tsv.json';p=F/fn
            if (F/'recovered'/fn).exists():p=F/'recovered'/fn
            o=json.loads(p.read_bytes())
            assert o['url']in dates and o['params']['-c']=='%.9f %+.9f'%(r.ra16,r.dec16)
    return m,direct,q,swept
def finish(key,write=False):
    m,calc,q,swept=audit()
    h,pairs,miss=geometry(key)
    info=dict(plan_hash=key,failed=sorted(miss),stamps=len(h),received=sum(o['received_compressed']for o in h.values()),
              decoded=sum(o['decoded_bytes']for o in h.values()),minimum_primary_pixels=float(pairs[pairs.primary].exterior_pixels.min()),minimum_spectator_pixels=float(pairs[~pairs.primary].exterior_pixels.min()),close_spectator_pairs=int((~pairs.primary&~pairs.separate).sum()))
    assert len(h)==21 and len(pairs)==100 and not miss
    assert info['minimum_primary_pixels']>=12 and info['close_spectator_pairs']>0
    assert not set(map(int,m.epic)) & {211331236,211916756,211579112}
    q=q[q.epic.isin(calc[calc.clear].epic)&~q.epic.astype(int).isin(miss)].copy().sort_values('epic')
    q['component_size']=q.epic.map(swept)
    q['channel']=[h[int(e)]['channel']for e in q.epic]
    q['lum']=q.L;q['dur_h']=1.815*q.r*(q.prg/q.mass)**(1./3.)
    q['role']='discovery';q['later']='reserved';q['external_use']='forbidden';q['group']=q.stratum
    q['group_min']=q.epic.map(m.groupby('center').protected_nearest.min())
    q['variable']=q.epic.map(calc.set_index('epic').variable)
    cols='epic tid Gaia tm_name ra dec pmra pmdec train test t r mass lum prv prg pmg pem dur_h role later external_use group component_size group_min variable channel q10 q16 q25 strong16 strong25 teff16 teff25 timed16 timed25'.split()
    out=q[cols]
    if write:
        keep(R/'geometry.json',blob(info));emit(R/'stamp_pairs.csv',pairs);emit(R/'sample.csv',out)
        keep(R/'controls.csv',Path('design/deep/controls.csv').read_bytes())
    assert json.loads((R/'geometry.json').read_bytes())==info
    for path,df in [(R/'sample.csv',out),(R/'stamp_pairs.csv',pairs)]:
        assert path.read_bytes()==df.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode()
    print('Sample',len(q),'spectators',sum(q.component_size)-len(q),'min primary gap',info['minimum_primary_pixels'],'close spectators',info['close_spectator_pairs'])
    print(out.groupby(['group','train','test']).agg(n=('epic','size'),q10=('q10','sum'),q16=('q16','sum'),q25=('q25','sum'),teff16=('teff16','sum'),teff25=('teff25','sum')).round(4).to_string())
if __name__=='__main__':
    if '--stage'in sys.argv:stage();audit()
    elif '--make'in sys.argv:finish(sys.argv[2],write=True)
    else:finish(sha(PLAN.read_bytes()))
