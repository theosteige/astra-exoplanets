"""C18 comparison preflight using campaigns, file labels, hashes and directions only."""
import sys
sys.path.insert(0,'design/interlock/imports')
import json,gzip,csv,re
from pathlib import Path
from types import SimpleNamespace as NS
from functools import lru_cache
from collections import Counter
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0,'design/interlock/audit/sources')
from allocate import rows,sep
from singlefold_catalog import stellar,table
from acquire import D,A,LOCK,sample,sha,stamp
from pdc import PLAN as MISSION
from block19_catalog import emit,pin
from compacts_headers import blob

TMP=Path('tmp/repeat079')
R=D/'repeat079'
S=R/'audit'
F=Path('findings/repeat079')
TARGET=211636079
POSITIVES=(212072539,212154564)
EXCLUDE=(211407372,211604848,TARGET)
COMPARISONS=[D/'fill_return/control_stars.csv',D/'fill_return/challenge/independent.csv',D/'fill_track/sample.csv']
BENIGN={'','prior','unmasked_prior','K2primary','K2coherent','extra_track','fill_chall','fill_period','extra_drift','superstamp'}
ORIGINAL=Path('design/interlock/audit/sources/allocate.py')
MASTER='31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e'
def source():
    for name in ['member.csv','all.csv','late.csv','guard.csv','guarded.csv','files.csv','positions.csv','inputs.json','static.py','guard.py']:
        b=(TMP/name).read_bytes()
        if name.endswith('.csv'):pin(S/(name+'.gz'),gzip.compress(b,mtime=0))
        else:pin(S/name,b)
    p=D/'interlock/registration.json';assert sha(p.read_bytes())==MASTER
    for f in (D/'stellar.csv',D/'sample.csv',ORIGINAL):
        assert sha(f.read_bytes())==json.loads(p.read_bytes())['inputs'][str(f)]
    paths=[p for p in sorted(D.rglob('sample.csv'))if 'repeat079'not in str(p)]
    assert len(paths)==33
    pin(S/'sample_hashes.json',blob({str(p):sha(p.read_bytes())for p in paths}))
def files():
    led=json.loads((S/'sample_hashes.json').read_bytes())
    assert len(led)==33
    for path,h in led.items():assert sha(Path(path).read_bytes())==h
    return [Path(p)for p in led]
def compare(a,b):
    dist,i=cKDTree(b.reshape(-1,3)).query(a.reshape(-1,3))
    k=np.degrees(2.*np.arcsin(.5*dist)).reshape(len(a),-1)*3600.
    j=np.argmin(k,axis=1);best=np.arange(len(a))
    return k[best,j],i.reshape(k.shape)[best,j]//b.shape[1]
def direction_guard():
    main=table(D/'sample.csv')
    catalog=main.set_index('epic')
    g=table(S/'guarded.csv.gz');allrows=table(S/'all.csv.gz')
    assert len(g)==164 and len(allrows)==166
    assert sha(gzip.decompress((S/'guarded.csv.gz').read_bytes()))=='c2afe5dda594571d5cd34b4240cf3840b76b06519025a43c00141f07ab37aa38'
    assert sha((S/'inputs.json').read_bytes())=='9e2182abf08701f4e0ccf0b3c80f121a4c2ee2195364c4872361348f79c47414'
    assert len(json.loads((S/'inputs.json').read_bytes())['guards'])==139
    assert set(allrows.epic)-set(g.epic)==set(map(str,POSITIVES))
    prior=pd.concat([table(p)for p in COMPARISONS],ignore_index=True)
    assert set(allrows.epic).isdisjoint(prior.epic)and len(prior)==prior.epic.nunique()==277
    assert set(allrows.epic).isdisjoint(map(str,EXCLUDE))
    inputs=main.set_index('epic',drop=False).loc[allrows.epic].reset_index(drop=True)
    assert (inputs.epic==allrows.epic).all()
    assert inputs.train.eq('5 18').all()and inputs.test.eq('16').all()
    q=rows(inputs)
    labels=[];positions=[]
    for src in files():
        for row in csv.DictReader(src.open()):
            if '18'not in (row.get('test')or'').split():continue
            ep=row['epic']
            default=catalog.loc[ep].to_dict()if ep in catalog.index else {}
            ra=row.get('ra16')or row.get('ra')or default.get('ra')
            dec=row.get('dec16')or row.get('dec')or default.get('dec')
            assert ra and dec
            positions.append(dict(epic=ep,tid=row.get('tid')or default.get('tid',''),Gaia=row.get('Gaia')or default.get('Gaia',''),
              ra=float(ra),dec=float(dec),origin=str(src)))
    protection=pd.DataFrame(positions)
    assert {str(e)for e in EXCLUDE}<=set(protection.epic)
    allrows['gap_H18'],ix=compare(q,rows(protection))
    allrows['nearest_H18']=protection.epic.to_numpy()[ix]
    for col in ('epic','Gaia','tid'):assert not (set(allrows[col])&set(protection[col]))-{''}
    old=main[main.epic.isin(prior.epic)]
    assert len(old)==277 and set(old.train)=={'5 18'}and set(old.test)=={'16'}
    allrows['gap_fill'],ix=compare(q,rows(old))
    allrows['nearest_fill']=old.epic.to_numpy()[ix]
    assert np.max(abs(allrows.other_comp.astype(float)-allrows.gap_fill))<1.e-5
    others=table(S/'late.csv.gz')
    other=others[~others.epic.isin(main[main.train.eq('5 18')].epic)]
    allrows['other_visits_gap'],ix=compare(q,rows(other))
    allrows['nearest_other']=other.epic.to_numpy()[ix]
    primary=allrows.merge(g[['epic','exclusions','prior','prior_tic','epochcheck','idproof','clear','pad']],on='epic',how='left',sort=False)
    assert np.array_equal(primary.epic.values,allrows.epic.values)
    primary['positive']=primary.epic.isin(map(str,POSITIVES))
    primary['eligible']=False;primary['strict']=False
    primary['Kp_diff']=abs(primary.Kp.astype(float)-float(catalog.loc[str(TARGET)].mag))
    for i,t in enumerate(primary.itertuples()):
        if t.positive:
            assert t.gap_H18>405. and t.gap_fill>400.
            primary.loc[i,'eligible']=True
            continue
        pass_ids=t.prior==''and t.prior_tic=='False'and t.idproof=='True'and int(t.ntic)==1 and float(t.epochcheck)<2.
        act=set(t.exclusions.split('|'))
        guard=act<=BENIGN and t.gap_H18>405. and t.gap_fill>150. and t.other_visits_gap>405.
        primary.loc[i,'eligible']=pass_ids and guard
        primary.loc[i,'strict']=t.clear=='True'
    ordered=primary[primary.eligible].sort_values(['positive','strict','Kp_diff','epic'],ascending=[False,False,True,True])
    chosen=[];primary['prior_gap']=np.nan;primary['keep']=False
    for i in ordered.index:
        gap=min((sep(q[i],q[j])for j in chosen),default=648000.)
        primary.loc[i,'prior_gap']=gap
        if gap>405.:
            chosen.append(i);primary.loc[i,'keep']=True
    out=primary.iloc[chosen].copy()
    assert out.positive.sum()==2 and out.epic.is_unique and out.tid.is_unique and out.Gaia.is_unique
    return out,primary,protection
def receipt_rows(selected):
    p=table(D/'pdc_inputs.csv')
    s=table(D/'inputs.csv')
    ev=pd.concat([table(D/n/'receipts.csv').assign(name=n)for n in ('everest','everest2')])
    info=[];record={}
    for item in selected.itertuples():
        e=int(item.epic);r=sample()[e]
        assert e not in EXCLUDE and r.train==(5,18) and 18 not in r.test
        j,=p[(p.epic==item.epic)&p.code.eq('18')].itertuples()
        a,=s[(s.epic==item.epic)&s.code.eq('18')].itertuples()
        t,=ev[(ev.epic==item.epic)&ev.camp.eq('18')].itertuples()
        assert a.rows_withheld=='0' and not a.raw_sha256_if_different and t.status=='available'
        folder={'everest':'everest_light','everest2':'everest2'}[t.name]
        meta=[]
        for path in [A/'pdc'/f'{e}_c18.json',A/'train'/f'{e}_c18.txt.json',A/folder/f'{e}_18.json']:
            raw=path.read_bytes();o=json.loads(raw)
            assert int(o['epic'])==e and o['camp']==18
            record[str(path)]=raw.decode();meta.append(o)
        m,w,f=meta
        assert j.sha256==m['sha256'] and int(j.channel)==int(m['channel'])and m['lock']==MISSION
        assert a.sha256==w['sha256'] and w['mode']=='train' and w['lock']==LOCK
        assert f['sha256']==t.sha256 and f['split']==sha((D/t.name/'split.json').read_bytes())
        role='known' if item.positive else 'strict'if item.strict else 'same_role'
        info.append(dict(epic=e,tid=item.tid,Gaia=item.Gaia,ra=item.ra,dec=item.dec,pmra=item.pmra,pmdec=item.pmdec,
            mag=item.Kp,dmag=item.Kp_diff,role=role,matched=item.Kp_diff<=.5,channel=int(j.channel),campaign=18,
            firstD=5,reserve_forbidden=16,TESS='forbidden',gap_H18=item.gap_H18,other_visits_gap=item.other_visits_gap,prior_gap=item.prior_gap,
            target=item.target,old_fill=item.gap_fill,folder=folder,FCOR=t.sha256,FCOR_packed=f['npz'],SFF=a.sha256,SAP=j.sha256,
            SAP_packed=m['npz'],time_ev=f['utc'],time_mission=m['utc']))
    return pd.DataFrame(info),record
def prepare():
    source()
    x,u,h=direction_guard()
    products,meta=receipt_rows(x)
    emit(R/'passages.csv',products)
    emit(S/'potential.csv.gz',u)
    emit(S/'assigned_C18.csv.gz',h)
    pin(S/'receipts.json.gz',gzip.compress(blob(meta),mtime=0))
    print('Guards',(len(h),h.epic.nunique()),'eligible',u.eligible.sum(),'selected',len(x))
    print(products.groupby('role').agg(n=('epic','size'),match=('matched','sum'),nearest=('gap_H18','min'),other_visits=('other_visits_gap','min'),
        oldfill=('old_fill','min'),pair=('prior_gap','min')).round(2).to_string())
if __name__=='__main__':prepare()
