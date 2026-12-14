"""Earlier discovery receipts for a hypothetical timing transfer. No return or network reader."""
from pathlib import Path
from types import SimpleNamespace as NS
from datetime import datetime,timezone
import sys,gzip,json,hashlib
sys.path.insert(0,'design/interlock/imports')
import numpy as np,pandas as pd
from acquire import sha
from block19_catalog import emit,pin
from repeat079_select import rows,table,compare,sep
from compacts_headers import blob
import interlock_catalog,compacts_catalog,spectators_catalog
import interlock_status,compacts_status,spectators_status
D=Path('design');O=Path('findings')
R=D/'transfer_mock';F=O/'transfer_mock'
TMP=Path('tmp/transfer')
MODULES={'compacts':(compacts_catalog,compacts_status),'interlock':(interlock_catalog,interlock_status),'spectators':(spectators_catalog,spectators_status)}
REG={'interlock':'31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e',
'compacts':'7fa263d33dc4d412a6fb8d1190dae65cbecdbae7c1983838ec2fd58c1cf695f9',
'spectators':'42da547ac75e7abf3a071157f161673ac4a18e448ccaaac1ca9499b9e4b7abf7'}
SIGNED={'interlock':'23bad8e61e08311c889e5f8168e5373f0af3ff84e39d36278380e947e987cc8e',
'compacts':'e30810649bb0dade29f1e00f39da38bd913587a96d3df0615fe18925b2819f7f',
'spectators':'ad5c2832c1f9266de66861b51e1fffaeb109032cd1bbf4faa095942bcac4cf14',
'neighbor_aliases':'82e1343998a2ed643cc932d255f4bcacca820c510608d6d9789d812b7b6d9e24'}
DIPS=(211840719,212464711)
UNUSED={211636079,211604848,211407372,212596094,212790999,212572350}
ACTIVE={}
def stamp():
    return datetime.now(timezone.utc).isoformat()
def verify(sources):
    for name in sources:
        doc=O/name/'sha256.json'
        assert sha(doc.read_bytes())==SIGNED[name]
        for p,h in json.loads(doc.read_bytes()).items():assert sha(Path(p).read_bytes())==h,p
        if name in REG:
            doc=D/name/'registration.json'
            assert sha(doc.read_bytes())==REG[name]
            for p,h in json.loads(doc.read_bytes())['inputs'].items():assert sha(Path(p).read_bytes())==h,p
def census():
    pool=table(R/'member.csv.gz')
    seen=table(R/'earlier.csv.gz')
    assert len(pool)==66 and pool.epic.is_unique and pool.tid.is_unique
    c=table(D/'spectators/controls.csv')
    for name in MODULES:
        a=pool[pool.origin==name]
        base=table(D/name/'sample.csv')
        if name=='spectators':base=pd.concat([base,c],ignore_index=True)
        assert set(a.epic)==set(base.epic)and set(a.tid)==set(base.tid)
    pos=rows(pool)
    distance,ids=compare(pos,rows(seen))
    mutual=np.array([min(sep(x,y)for j,y in enumerate(pos)if j!=i)for i,x in enumerate(pos)])
    assert np.allclose(pool.nearest.astype(float),mutual,rtol=1.e-9)
    assert np.allclose(pool.late_sep.astype(float),distance,rtol=1.e-9)
    assert (seen.epic.iloc[ids].to_numpy()==pool.late_epic.values).all()
    eligible=(distance>405.)&(mutual>405.)&~pool.type.eq('protected')
    assert (eligible==pool.pass_guard.eq('True')).all()
    rejected=pool[~eligible]
    assert set(rejected.epic)==set(c.epic)|{'211604848','211636079','212596094','212790999'}
    assert set(rejected[rejected.type=='positive'].late_reason)=={'18_cache_test'}
    m=pool[(eligible|pool.type.eq('positive'))&~pool.epic.isin(map(str,UNUSED))].copy()
    assert m.type.value_counts().to_dict()==dict(analog=54,positive=3,science=4)
    assert set(m[m.type=='science'].epic)=={'211840719','212464711','211836339','212662489'}
    assert m.train.isin(['5','6']).all()and m.test.isin(['16','17','18']).all()
    assert m.external_use.eq('forbidden').all()
    m['role']=m.type
    out=[]
    for name,t in m.groupby('origin'):
        products=table(D/name/'products.csv').set_index('epic')
        for v in t.itertuples():
            p=products.loc[v.epic]
            assert str(p.campaign)==str(v.train)and p.campaign!=str(v.test)
            meta=O/name/'status'/f'{v.epic}_{p.campaign}.json'
            if v.type=='positive':st='controls';qsha=sha(Path('design/returnpair/band/paired_status.json.gz').read_bytes())
            else:
                st=str(meta);qsha=sha(meta.read_bytes())
                assert json.loads(meta.read_bytes())['details']['fields']==['TIME','SAP_QUALITY']
            out.append(dict(epic=v.epic,tid=v.tid,Gaia=v.Gaia,ra=v.ra,dec=v.dec,pmra=v.pmra,pmdec=v.pmdec,primary=v.type,
              prior=v.origin,code=p.campaign,forbidden=v.test,band_G=v.G,Kp=v.mag,label=p.role,
              fcor=p.packed,sff=p.SFF,fc_label=p.FCOR_receipt,sf_label=p.SFF_receipt,
              status=st,status_sha=qsha,geometry_time='synthetic_only',TESS='forbidden',all_other='forbidden'))
    emit(R/'visits.csv',pd.DataFrame(out).sort_values('epic').reset_index(drop=True))
def clocks():
    q=pd.read_csv(O/'spectators/context/clocks.csv.gz')
    z=q[q.pass_primary|((q.epic==211840719)&(q.sign==-1)&(q['rank']==1))].copy()
    assert len(q)==79 and q.pass_primary.sum()==7 and len(z)==8
    alias=z[(z.epic==212464711)&(z.sign==1)].copy();assert len(alias)==1
    alias['epoch']+=alias.period;alias['period']*=2.
    z['model']='primary'
    z.loc[~z.pass_primary,'model']='failed_bright_control'
    alias['model']='double_odd'
    z=pd.concat([z,alias],ignore_index=True)
    z['pair']=z.epic.isin(DIPS)
    z['clock']=[str(e)+('_dip' if sg==1 else '_rise')+str(i)+('_x2' if m=='double_odd'else'')for e,sg,i,m in zip(z.epic,z.sign,z['rank'],z.model)]
    assert z.groupby(['epic','sign']).size().to_dict()=={(211840719,1):1,(211840719,-1):1,(212464711,1):2,(212464711,-1):2,(211836339,-1):1,(212662489,-1):2}
    z=z[['clock','epic','sign','rank','period','epoch','duration','campaign','pass_primary','model','pair']]
    emit(R/'clocks.csv',z.sort_values('clock').reset_index(drop=True))
def arm(stage):
    if stage not in ('timing','comparison'):raise RuntimeError('Invalid stage')
    if not __debug__:raise ValueError('Use assertions')
    sources={'spectators','neighbor_aliases'}if stage=='timing'else set(SIGNED)
    verify(sources)
    names={'spectators'}if stage=='timing'else set(REG)
    for nm in names:MODULES[nm][0].authorize(REG[nm])
    data=pd.read_csv(R/'visits.csv')
    allowed={'science'}if stage=='timing'else {'analog','positive'}
    ACTIVE.clear();ACTIVE.update({int(v.epic):v for v in data.itertuples()if v.primary in allowed})
    assert len(ACTIVE)==(4 if stage=='timing'else 57)
    assert not set(ACTIVE)&UNUSED
def earlier(e,c):
    if e not in ACTIVE or c not in (5,6)or c!=ACTIVE[e].code:raise RuntimeError('Unallocated discovery visit')
    v=ACTIVE[e];cat,status=MODULES[v.prior]
    r=cat.roster()[e]
    assert r.train==(c,)and r.test==(int(v.forbidden),)
    meta=cat.assignments()[e,c]
    assert meta['packed']==v.fcor and meta['SFF']==v.sff
    assert meta['SFF_receipt']==v.sf_label and meta['FCOR_receipt']==v.fc_label
    if v.primary!='positive':assert sha(Path(v.status).read_bytes())==v.status_sha
    data=cat.open_one(e,c)
    return r,status.channels(data)
if __name__=='__main__':
    assert sys.argv[1:]==['--stage']
    for src,name in [('prior','earlier'),('all','member')]:pin(R/(name+'.csv.gz'),gzip.compress((TMP/(src+'.csv')).read_bytes(),mtime=0))
    pin(R/'allocation_source.py',(TMP/'pop.py').read_bytes())
    verify(set(SIGNED));census();clocks()
    print('Stage complete with no observations')
