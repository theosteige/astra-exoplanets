"""Portable checks using archived metadata only. Never access exposure archives here."""
from pathlib import Path
import sys,io,csv,json,gzip
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from twovisit_history import R,ROOT,keep,sha,allowed,CONTROL,alloc
from twovisit_headers import rows
from singlefold_catalog import table
from acquire import D
P=Path('tmp/twovisit');V=R/'audit';S=V/'sources'
DT={s:str for s in ('epic','tid','Gaia','center','train','test','gaia3')}
def stage():
    for p in sorted(P.glob('*.py')):keep(S/p.name,p.read_bytes())
    for s in ('allocate.py',):keep(S/s,(D/'compacts/audit/sources'/s).read_bytes())
    for p in sorted(P.glob('*.csv')):keep(V/(p.name+'.gz'),gzip.compress(p.read_bytes(),mtime=0))
    for p in sorted(P.glob('*.json')):keep(V/p.name,p.read_bytes())
    for p in sorted((P/'fields').glob('*.tsv.*')):
        assert p.suffix in ('.gz','.json')
        keep(V/'fields'/p.name,p.read_bytes())
    assert gzip.decompress((D/'deep/audit/power.csv.gz').read_bytes())==Path('tmp/deep/power.csv').read_bytes()
def load(k):return pd.read_csv(V/(k+'.csv.gz'),dtype=DT)
def audit():
    x=load('strata');m=x[x.group_admit];z=load('guard')
    a=pd.read_csv(ROOT/'members.csv',dtype=DT)
    assert len(x)==len(z)==22 and (load('member').epic==x.epic).all()
    assert len(m)==16 and len(a)==16 and m.epic.tolist()==a.epic.tolist() and a.center.eq(a.epic).equals(a.primary)
    assert len(m[m.primary])==11 and len(m[m.primary &m.group_clear])==8
    assert m.ntic.eq(1).all()and m.idproof.all()and m.epochcheck.lt(2.).all()and not m.prior_tic.any()
    assert m.nominal_external.ge(400.+m['pad']).all()and m.prior.fillna('').eq('').all()and m.alternate_product.notna().all()
    assert m.TESS.eq('forbidden').all()and m.other_external.eq('forbidden').all()
    assert m.remnant_near.min()>400 and m.remnant_sha.nunique()==1
    assert m.test.eq('16').all()and m.train.eq('5 18').all()
    meta=json.loads((V/'inputs.json').read_bytes());g=meta['guards']
    assert len(g)==126 and len(meta['intentional_repeats'])==22
    exempt={'212006149':{'FFIused'},'212095962':{'survey','hybrid','past_nearby'},'211725796':{'survey','hybrid','past_nearby'}}
    for i,w in m.iterrows():
        allow=exempt.get(w.center,set())
        assert bool(allow)==(w.stratum=='K2_only_prior_TESS')
        assert (set(w.exclusions.split('|')) if pd.notna(w.exclusions)else set())==allow
        for k,r in g.items():
            if k in ('FFIinitial','peers')or k in allow:continue
            assert z.loc[i,k+'_arcsec']>=max(400.,r['limit'])+w['pad']and not z.loc[i,k]and not z.loc[i,k+'_duplicate'],(k,i)
    assert not z.loc[m.index,'peers_duplicate'].any()
    h=load('tess_roles');d=load('tess_receipts')
    assert len(d)==6 and set(h.tid)=={'197245487','46378258','178178120'}
    assert h.TESS.eq('forbidden').all()
    assert set(h[h.allocation.eq('reserved')].sector)=={45}
    assert len(h.drop_duplicates(['tid','sector','product']))==13
    assert set(h[h['product'].eq('tg')&h.allocation.eq('discovery')].sector)=={44,45,46}
    assert set(h[h['product'].eq('tg')&h.allocation.eq('not training')].sector)=={71,72}
    for k in d.itertuples():
        assert k.sector in (44,46,72)and k.tid in ('197245487','46378258')and len(k.sha256)==64
    sys.path.insert(0,str(S.resolve()))
    import allocate as tool
    original=table(D/'sample.csv')
    v=tool.rows(original);n,r,_=v.shape
    edges=cKDTree(v.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200.)),output_type='ndarray')//r
    i,j=np.unique(edges[edges[:,0]!=edges[:,1]],axis=0).T
    nc,lab=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)),directed=False)
    assert n==5156 and nc==2363
    old=load('returns')
    assert len(old[old.reasons.str.contains('16_')])==616
    others=old[old.reasons.str.contains('16_|17_')];s=tool.rows(others)
    tree=cKDTree(s.reshape((-1,3)))
    distances=[]
    for w in a[a.primary].itertuples():
        k=original.index[original.epic==w.epic][0];ii=original.index[lab==lab[k]];b=original.iloc[ii]
        assert set(b.epic)==set(a[a.center.eq(w.epic)].epic)
        assert b.train.eq('5 18').all()and b.test.eq('16').all()
        assert b.known.eq('False').all()and b.control.eq('').all()
        id0=old[old.epic.isin(b.epic)]
        assert len(id0)==len(b)
        assert all({k.split('_')[0]for k in r.reasons.split('|')}=={'18'}for r in id0.itertuples())
        u=tree.query(v[ii].reshape((-1,3)))[0]
        arc=np.rad2deg(2.*np.arcsin(.5*u.min()))*3600
        assert arc>405.
        distances.extend([tool.sep(v[i],v[j])for i in ii for j in ii if i<j])
    assert min(distances)>=150.
    import tiny,context
    tiny.P=V
    assert len(list((V/'fields').glob('*.tsv.gz')))==22 and len(list((V/'fields').glob('*.tsv.json')))==22
    calc=pd.DataFrame([context.one(r,a[a.center==r.epic])for r in a[a.primary].itertuples()])
    assert calc.to_csv(index=False,float_format='%.14g').encode()==(ROOT/'static.csv').read_bytes()
    assert set(calc[calc.clear].epic.astype(int))==set(allowed())-set(CONTROL)
    q=pd.read_csv(ROOT/'nominees.csv',dtype=DT)
    power=pd.read_csv(D/'deep/audit/power.csv.gz',dtype=DT).set_index('epic')
    for k in 'q10 q16 q25 strong16 strong25 prv prg pmg pem r mass t'.split():
        assert np.allclose(q[k],power.loc[q.epic,k],rtol=1.e-12,atol=1.e-10),k
    for k in ('sample','controls'):
        table0=pd.read_csv(R/(k+'.csv'),dtype=DT)
        assert table0.external_use.eq('forbidden').all()
        if k=='sample':
            assert set(table0.epic)==set(calc[calc.clear].epic)
            assert set(table0.epic).issubset(set(table(D/'coherent/sample.csv').epic))
            assert not (set(table0.epic)&set(table(D/'deep/sample.csv').epic))
    print('Static reconstruction',len(m),'members,',len(g),'guards,',len(distances),'within group pairs,',calc.clear.sum(),'nominated')
if __name__=='__main__':
    if '--stage'in sys.argv:stage()
    audit()
