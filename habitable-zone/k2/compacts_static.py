"""Check static masks, sky components, variable flags, provenance and campaign footprints offline."""
from pathlib import Path
from compacts_history import ROOT,R,GUARD,rows,sample,sha,blob,keep,geometry,emit,group,check_prior
import sys,io,gzip,csv,json,math
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from singlefold_catalog import table
from acquire import D
B=Path('tmp/compacts')
V=R/'audit'
C=V/'sources'
F=V/'fields'
COLS={'epic':str,'tid':str,'Gaia':str,'center':str,'train':str,'test':str}
def stage():
    for k in ('allocate','components','guard','tiny','context','cone'):
        keep(C/(k+'.py'),(B/(k+'.py')).read_bytes())
    dnames='member guard returns initial peers spent directions connections components prospects positions files field'.split()
    for n in dnames:
        p=B/(n+'.csv')
        keep(V/(n+'.csv.gz'),gzip.compress(p.read_bytes(),mtime=0))
    for n in ('rv','inputs'):
        keep(V/(n+'.json'),(B/(n+'.json')).read_bytes())
    for p in (B/'fields').glob('*.tsv.*'):
        assert p.suffix in ('.gz','.json')
        keep(F/p.name,p.read_bytes())
    assert gzip.decompress(Path('design/deep/audit/pilot.csv.gz').read_bytes())==Path('tmp/deep/pilot.csv').read_bytes()
def load(n):
    return pd.read_csv(V/(n+'.csv.gz'),dtype=COLS)
def audit():
    meta=json.loads((V/'inputs.json').read_bytes());rv=json.loads((V/'rv.json').read_bytes())
    assert len(meta['guards'])==123 and rv['epochs']==49 and rv['nearest']>400.
    x=pd.read_csv(GUARD,dtype=COLS);z=load('guard')
    assert len(z)==len(x)==177
    assert (load('member').epic==x.epic).all()
    assert set(x.loc[x.group_clear,'epic'].astype(int))==set(group())
    assert x.group_clear.equals(x.clear.groupby(x.component).transform('all'))
    m=x.loc[x.group_clear]
    assert m.primary.sum()==30 and len(m)==81 and m.component.nunique()==30
    assert (m.epic==m.center).equals(m.primary)
    assert m.idproof.all()and m.ntic.eq(1).all() and m.epochcheck.lt(2.).all()and not m.prior_tic.any()
    assert m.nearest.ge(400.+m['pad']).all()and m.prior.fillna('').eq('').all()and m.alternate_product.notna().all()
    for k,r in meta['guards'].items():
        if k in ('FFIinitial','peers'):continue
        assert z.loc[m.index,k+'_arcsec'].ge(max(400.,r['limit'])+m['pad']).all(),k
        assert not z.loc[m.index,[k,k+'_duplicate']].any().any(),k
    assert not z.loc[m.index,'peers_duplicate'].any()
    # Recalculate graph from original positions and proper motion. The
    # per-group rule applies to every member of a connected component.
    sys.path.insert(0,str(C.resolve()))
    import allocate as a
    t=table(D/'sample.csv')
    pos=a.rows(t);n,l,_=pos.shape
    pairs=cKDTree(pos.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200.)),output_type='ndarray')//l
    i,j=np.unique(pairs[pairs[:,0]!=pairs[:,1]],axis=0).T
    nc,lab=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)),directed=False)
    assert nc==2363 and n==5156
    pset=set(load('returns').epic)
    close=[];swept={}
    for u in m[m.primary].itertuples():
        b=t.index[t.epic==u.epic][0]
        subset=t.index[lab==lab[b]]
        assert set(t.iloc[subset].epic)==set(m[m.center==u.epic].epic)
        assert set(t.iloc[subset].train)=={u.train}and set(t.iloc[subset].test)=={u.test}
        assert not pset.intersection(t.iloc[subset].epic)
        gaps=[a.sep(pos[i],pos[j]) for i in subset for j in subset if i<j]
        assert min(gaps)>=150. and len(subset)>=2
        swept[u.epic]=len(subset);close.extend(gaps)
    print('Graph',nc,'components,',len(m),'clear members, minimum',min(close))
    import tiny,context
    tiny.P=V
    assert len(list(F.glob('*.tsv.gz')))==60 and len(list(F.glob('*.tsv.json')))==60
    calc=pd.DataFrame([context.one(r,m[m.center==r.epic]) for r in m[m.primary].itertuples()])
    assert calc.to_csv(index=False,float_format='%.14g').encode()==gzip.decompress((V/'field.csv.gz').read_bytes())
    assert calc.matched.all()and calc.clear.sum()==22
    # No duty-cycle estimand can be derived by opening the reserve dates.
    pilot=pd.read_csv('design/deep/audit/pilot.csv.gz',dtype=COLS)
    q=load('prospects')
    assert set(q.epic)==set(m[m.primary].epic)
    for k in 'prv prg pmg pem mass r t q16 q25'.split():
        assert np.allclose(q[k],pilot.set_index('epic').loc[q.epic,k],rtol=1e-12,atol=1e-10)
    assert len(check_prior())==130
    return m,calc,q,swept
def finish():
    m,calc,q,swept=audit()
    h,pairs=geometry()
    assert len(h)==81 and set(h)==set(group())
    assert pairs.separate.all()and pairs.exterior_pixels.min()>=12.
    emit(R/'stamp_pairs.csv',pairs)
    assert not set(map(int,m.epic)) & {211331236,211916756,211579112}
    q=q[q.epic.isin(calc[calc.clear].epic)].copy().sort_values('epic')
    q['component_size']=q.epic.map(swept)
    q['channel']=[h[int(e)]['channel']for e in q.epic]
    q['lum']=q.L;q['dur_h']=1.815*q.r*(q.prg/q.mass)**(1./3.)
    q['role']='discovery';q['later']='reserved';q['external_use']='forbidden'
    q['group_min']=q.epic.map(m.groupby('center').nearest.min())
    q['variable']=q.epic.map(calc.set_index('epic').variable)
    cols='epic tid Gaia tm_name ra dec pmra pmdec train test t r mass lum prv prg pmg pem dur_h role later external_use group component_size group_min variable channel q10 q16 q25 strong16 strong25'.split()
    out=q[cols]
    emit(R/'sample.csv',out)
    keep(R/'controls.csv',Path('design/deep/controls.csv').read_bytes())
    print('Sample',len(q),'spectator positions',sum(q.component_size)-len(q),'min pixel gap',pairs.exterior_pixels.min())
    print('Nominal transiting effective host counts',q[['q10','q16','q25']].sum().round(4).to_dict())
if __name__=='__main__':
    if '--stage'in sys.argv:stage()
    if '--finish'in sys.argv:finish()
    else:audit()
