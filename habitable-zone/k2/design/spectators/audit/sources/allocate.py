"""Visit partitions per original EPIC group, using catalog coordinates and filename history alone."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from singlefold_catalog import visits,stellar,sph,table
from acquire import sha
from itertools import product
P=Path('tmp/compacts')
Y=(1998.5,2000,2015,2016,2017.5,2019,2027,2029)
dtype={'epic':str,'Gaia':str,'tid':str,'train':str,'test':str}
def xyz(ra,dec):
 a=np.deg2rad(ra);b=np.deg2rad(dec)
 return np.stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)),axis=-1)
def rows(src):
 s=stellar()
 positions=[]
 for k in src.itertuples():
    g=s.get(int(k.epic),{})
    ra=float(g.get('ra')or k.ra);dec=float(g.get('dec')or k.dec)
    pmra=float(g.get('pmRA')or 0.);pmdec=float(g.get('pmDEC')or 0.)
    pts=[(float(k.ra),float(k.dec))]+[(ra+(t-2000)*pmra/3.6e6/np.cos(np.deg2rad(dec)),dec+(t-2000)*pmdec/3.6e6) for t in Y]
    positions.append(xyz(*np.array(pts).T))
 return np.asarray(positions)
def sep(X,Y):
 return 3600.*np.rad2deg(2.*np.arcsin(.5*np.linalg.norm(X[None,:,:]-Y[:,None,:],axis=-1))).min()
def create():
 x=pd.read_csv('tmp/deep/pilot.csv',dtype=dtype)
 # Combined K2SFF/EVEREST discovery-only cases. No test identities or dates chosen on scores.
 x=x[x.has_ev & x.blend.lt(.09) & ~x.isolated & x.nearest_original.ge(150.) & ~x.k2_excluded.eq(True)].copy().reset_index(drop=True)
 b=table(Path('design/sample.csv'))
 x=x.merge(b[['epic','train','test']],on=['epic','train','test'],validate='one_to_one')
 v=visits(Path('..'))
 v.to_csv(P/'returns.csv',index=False,float_format='%.15g')
 seen=dict(zip(v.epic,v.reasons))
 for k in x.itertuples():
    if k.epic in seen: assert set(r.split('_')[0]for r in seen[k.epic].split('|'))<=set(k.train.split())
 print('Screened',len(x),'historic records',len(v),flush=True)
 X=rows(x);B=rows(b);V=rows(v)
 def near(A):
    t=cKDTree(A.reshape((-1,3)))
    return [np.unique([j//A.shape[1]for hits in t.query_ball_point(x,2*np.sin(np.deg2rad(410/3600/2)))for j in hits])for x in X]
 peers=[];peers2=[];ok=np.ones(len(x),bool);groups=[];block=[]
 for i,(r,ix,nv,ns)in enumerate(zip(x.itertuples(),near(B),near(V),near(X))):
    group={r.epic};bad=[]
    for j in ix:
        h=b.iloc[j]
        if h.epic==r.epic:continue
        dist=sep(X[i],B[j])
        if dist>=405.:continue
        status=[]
        if (h.train,h.test)!=(r.train,r.test):status.append('other_role')
        if dist<=150.:status.append('close')
        if h.tid==r.tid or h.Gaia==r.Gaia:status.append('duplicate_identity')
        if h.known=='True'or h.control:status.append('known_neighbor')
        if h.epic in seen:status.append('spent_neighbor')
        group.add(h.epic);bad+=status
        peers.append(dict(epic=r.epic,neighbor=h.epic,d_min=dist,train=r.train,test=r.test,train2=h.train,test2=h.test,
           tid2=h.tid,gaia2=h.Gaia,reasons='|'.join(status)))
    for j in nv:
        h=v.iloc[j]
        if h.epic==r.epic:continue
        dist=sep(X[i],V[j])
        if dist<=405.:
            bad.append('spent_visit')
            peers2.append(dict(epic=r.epic,neighbor=h.epic,d_min=dist,history=h.reasons))
    for j in ns:
        if j!=i and sep(X[i],X[j])<=405.:bad.append('mutual_candidate')
    groups.append(group)
    block.append(dict(epic=r.epic,n_group=len(group),reasons='|'.join(sorted(set(bad))),group_ids=' '.join(sorted(group))))
    ok[i]=not bad
 # A group cannot serve two discovery directions, even when their centers are widely separated.
 for i,a in enumerate(groups):
    if any(a&b for j,b in enumerate(groups)if i!=j):
        block[i]['reasons']+='|shared_blocks'
        ok[i]=False
 x['eligible']=ok
 z=pd.DataFrame(block)
 x=x.merge(z,on='epic',validate='one_to_one')
 for key,u in [('initial',x),('peers',pd.DataFrame(peers)),('spent',pd.DataFrame(peers2)),('directions',x[ok])]:
    p=P/(key+'.csv')
    u.to_csv(p,index=False,float_format='%.15g')
    print(key,len(u),sha(p.read_bytes()))
 print(x.groupby('eligible').agg(n=('epic','size'),q16=('q16','sum'),q25=('q25','sum')).round(2))
 print(x.loc[ok].groupby(['train','test']).agg(n=('epic','size'),q16=('q16','sum'),q25=('q25','sum')).round(2))
 print(x.loc[ok].nlargest(6,'q16')[['epic','tid','Gaia','train','test','q16','r','n_group']].round(3))
if __name__=='__main__':create()
