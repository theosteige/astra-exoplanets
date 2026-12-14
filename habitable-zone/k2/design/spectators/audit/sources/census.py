"""Identify previously excluded same-role groups whose close pair consists of spectators."""
from pathlib import Path
import sys
sys.path.insert(0,'.')
sys.path.insert(1,'design/interlock/audit/sources')
from allocate import rows,sep,Y
from singlefold_catalog import visits,stellar,table
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from acquire import D,sha
import numpy as np,pandas as pd,json,gzip
ROOT=Path('tmp/spectators')
I=D/'interlock'
key='31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e'
def main():
    seal=I/'registration.json';assert sha(seal.read_bytes())==key
    required=['design/sample.csv','design/stellar.csv','design/interlock/audit/initial.csv.gz','design/interlock/audit/late.csv.gz','design/interlock/audit/components.csv.gz','design/interlock/audit/sources/allocate.py','design/interlock/audit/member.csv.gz']
    inputs=json.loads(seal.read_bytes())['inputs']
    for src in required:assert inputs[src]==sha(Path(src).read_bytes())
    x=pd.read_csv(I/'audit/initial.csv.gz',dtype={'epic':str,'tid':str,'Gaia':str,'train':str,'test':str})
    x=x[x.why.eq('near')].sort_values(['component','q16','strong25','epic'],ascending=[True,False,False,True])
    old=pd.read_csv(I/'audit/components.csv.gz',dtype={'center':str}).set_index('component')
    assert len(x)==37 and x.component.nunique()==30
    prior=table(I/'audit/member.csv.gz');known=table(D/'history.csv')
    late=visits(Path('..'));oldlate=table(I/'audit/late.csv.gz')
    assert set(oldlate.epic)<=set(late.epic)
    late.to_csv(ROOT/'late.csv',index=False)
    cat=table(D/'sample.csv');g=stellar();v=rows(cat)
    n,ll,_=v.shape
    edges=cKDTree(v.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200.)),output_type='ndarray')//ll
    a,b=np.unique(edges[edges[:,0]!=edges[:,1]],axis=0).T
    count,lab=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)),directed=False)
    assert count==2363
    reserved=cKDTree(rows(late).reshape(-1,3))
    full=[];members=[];batches=[]
    for comp,subset in x.groupby('component'):
        t=subset.iloc[0];h=cat[lab==comp]
        assert old.loc[comp,'center']==t.epic and old.loc[comp,'why']=='near'
        assert len(h)==int(t.n)<=10 and not h.known.eq('True').any() and not h.control.ne('').any()
        assert not (set(h.epic)&(set(prior.epic)|set(known.epic)))
        assert len(h.drop_duplicates(['train','test']))==1
        assert h.ntic.eq('1').all() and h.tid.is_unique and not h.tid.eq('').any()
        i=cat.index[cat.epic.eq(t.epic)][0];assert lab[i]==comp
        scores=[]
        for j in h.index:
            for k in h.index:
                if j>=k:continue
                scores.append(dict(center=t.epic,epic_a=cat.loc[j,'epic'],epic_b=cat.loc[k,'epic'],primary_pair=i in (j,k),minimum=sep(v[j],v[k])))
        full.extend(scores)
        lo=min(y['minimum']for y in scores)
        assert abs(lo-t.minimum)<1.e-6 and lo<150.
        primary=min(y['minimum']for y in scores if y['primary_pair'])
        gap=np.min(reserved.query(v[h.index].reshape(-1,3))[0])
        gap=np.degrees(2.*np.arcsin(.5*gap))*3600.
        take=primary>=150.
        batches.append(dict(center=t.epic,train=t.train,test=t.test,n=len(h),close=lo,dtarget=primary,earlier=gap,admit=take))
        if not take:continue
        assert gap>405. and not(set(h.epic)&set(late.epic))and not(set(h.tid)&set(late.tid))
        assert t.train in ('5','6') and t.test in ('16','17','18')
        sources=[str(g.get(int(r.epic),{}).get('GAIA')or r.Gaia or '')for r in h.itertuples()]
        assert all(sources)and len(set(sources))==len(h)and not (set(sources)&set(late.Gaia))
        for r in h.itertuples():
            item=g[int(r.epic)]
            members.append(dict(component=comp,center=t.epic,primary=r.epic==t.epic,epic=r.epic,tid=r.tid,
                Gaia=item.get('GAIA')or r.Gaia,tm_name=r.tm_name,ra=float(item.get('ra')or r.ra),dec=float(item.get('dec')or r.dec),
                pmra=item.get('pmRA')or 0.,pmdec=item.get('pmDEC')or 0.,train=r.train,test=r.test,Tmag=item.get('Tmag'),
                G=item.get('GAIAmag'),Kp=r.mag,ntic=r.ntic,dtarget=primary,dgroup=lo))
    m=pd.DataFrame(members);d=x[x.epic.isin(m[m.primary].epic)]
    assert m.epic.is_unique and len(d)==9 and d.component.nunique()==9
    for label,frame in [('member',m),('directions',d),('components',pd.DataFrame(batches)),('all_pairs',pd.DataFrame(full))]:
        frame.to_csv(ROOT/(label+'.csv'),index=False,float_format='%.15g')
    print(len(m),'members, nearest primary to spectator',m.dtarget.min(),'markers',sha((ROOT/'member.csv').read_bytes()))
    print(d[['epic','tid','train','test','r','q16','q25','n']].round(3).to_string(index=False))
if __name__=='__main__':main()
