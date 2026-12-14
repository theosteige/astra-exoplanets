"""Catalog and D receipt intersection only. No actual time-series values read."""
from pathlib import Path
import sys,os
sys.path.insert(0,'.')
sys.path.insert(1,'design/interlock/audit/sources')
from allocate import rows,sep
from singlefold_catalog import stellar,visits,table
from acquire import D,A,sha
from scipy.spatial import cKDTree
import pandas as pd,numpy as np,json
from block19_catalog import emit
P=Path('tmp/repeat079')
K=211636079
WD=Path('tmp/spectators')
KEY='e86bf24eec9819f31d49f9edeab59a2ac6d867762f21d6b402e9fecb02b897d1'
CMP=[D/'fill_return/control_stars.csv',D/'fill_return/challenge/independent.csv',D/'fill_track/sample.csv']
def main():
    q=table(D/'sample.csv');xyz=rows(q);hist=visits(Path('..'))
    d=pd.concat([table(D/n/'receipts.csv').assign(directory=n)for n in ('everest','everest2')])
    f=d[(d.camp=='18')&d.status.eq('available')];assert len(f)==366 and f.epic.is_unique
    used=pd.concat([table(p)for p in CMP]);assert used.epic.nunique()==len(used)==277
    assert not {str(K),'211604848','211407372'}&set(f.epic)
    a=q[q.epic.isin(f.epic)&~q.epic.isin(used.epic)]
    assert len(a)==166 and set(a.train)=={'5 18'}and set(a.test)=={'16'}
    cp=a[a.known.eq('True')];z=a[a.known.eq('False')]
    assert set(cp.epic)=={'212072539','212154564'} and z.control.eq('').all()
    assert len(z)==164 and set(hist[hist.epic.isin(z.epic)].epic)==set(z.epic)
    for row in hist[hist.epic.isin(z.epic)].itertuples():assert {x.split('_')[0]for x in row.reasons.split('|')}=={'18'}
    emit(P/'late.csv',hist)
    catalog=stellar()
    rec=[];allrec=[]
    ix=q.index[q.epic.eq(str(K))][0];prior=q[q.epic.isin(used.epic)]
    def distances(a,b):
        return np.degrees(2.*np.arcsin(.5*cKDTree(xyz[b.index].reshape(-1,3)).query(xyz[a.index].reshape(-1,3))[0].reshape(len(a),-1).min(axis=1)))*3600.
    p=q[q.train.eq('5 18')]
    h=q[~q.train.eq('5 18')]
    for tag,dst in [('target',q.loc[[ix]]),('other_comp',prior),('k2_other',h),('k2_h18',q[q.test.eq('18')])]:
        a=a.copy();a[tag]=distances(a,dst)
    for v in a.itertuples():
        item=catalog.get(int(v.epic),{})
        out=dict(component=v.epic,center=v.epic,primary=True,epic=v.epic,tid=v.tid,Gaia=item.get('GAIA')or v.Gaia,
           tm_name=v.tm_name,ra=float(item.get('ra')or v.ra),dec=float(item.get('dec')or v.dec),pmra=item.get('pmRA')or 0.,
           pmdec=item.get('pmDEC')or 0.,train=v.train,test=v.test,Tmag=item.get('Tmag')or'',G=item.get('GAIAmag')or'',
           Kp=v.mag,ntic=v.ntic,target=v.target,other_comp=v.other_comp,k2_other=v.k2_other,k2_h18=v.k2_h18)
        allrec.append(out)
        if v.known=='False':rec.append(out)
    for name,t in [('member',rec),('all',allrec)]:emit(P/(name+'.csv'),pd.DataFrame(t))
    l=WD/'catalog_plan.json';assert sha(l.read_bytes())==KEY
    p=WD/'guard.py';assert sha(p.read_bytes())==json.loads(l.read_bytes())['source_digests'][str(p)]
    txt=p.read_text().replace("tmp/spectators","tmp/repeat079")
    j=txt.index("        ('interlock',")
    txt=txt[:j]+"""        ('spectators',D/'spectators/footprints/members.csv',KEYS,False),
        ('spectators_extra',Path('tmp/spectators/member.csv'),KEYS,False),
        ('fill_period',D/'fill_return/control_stars.csv',('epic','tid',None,'ra','dec'),False),
        ('fill_chall',D/'fill_return/challenge/independent.csv',('epic','tid',None,'ra','dec'),False),
"""+txt[j:]
    assert "if __name__=="in txt
    txt=txt[:txt.index("    u=table(RUN/'directions.csv')")]
    (P/'guard.py').write_text(txt)
    print(a.groupby('known')[['target','other_comp','k2_other','k2_h18']].min())
    print('Targets',len(rec),len(allrec),'within .50',sum(abs(float(x['Kp'])-16.736)<.5 for x in rec))
if __name__=='__main__':main()
