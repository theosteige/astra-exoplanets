"""Exact prior K2 405 arcsec components, all epochs against all epochs."""
from allocate import *
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def components():
 b=table(Path('design/sample.csv'))
 x=pd.read_csv(P/'directions.csv',dtype=dtype)
 seen=table(P/'returns.csv')
 loc=rows(b);n,w,k=loc.shape
 print(n,'starting directions',flush=True)
 # Exact threshold rather than k nearest. Include all faces and any proper motion orientation.
 pairs=cKDTree(loc.reshape(-1,3)).query_pairs(2*np.sin(np.deg2rad(405./3600/2)),output_type='ndarray')//w
 a,t=np.unique(pairs[pairs[:,0]!=pairs[:,1]],axis=0).T
 h,l=connected_components(coo_matrix((np.ones(len(a)),(a,t)),shape=(n,n)),directed=False)
 b['component']=l
 print(h,'components',len(a),'pairs',flush=True)
 src=b.index[b.epic.isin(x.epic)]
 data=[]
 for i,j in zip(a,t):
    d=sep(loc[i],loc[j])
    assert d<=405.00001 and l[i]==l[j]
    if l[i] in set(l[src]):
       data.append(dict(component=l[i],a=b.epic[i],b=b.epic[j],minimum=d))
 connections=pd.DataFrame(data)
 connections.to_csv(P/'connections.csv',index=False,float_format='%.15g')
 comp=[];members=[]
 g=stellar()
 for comp_id in sorted(set(l[src])):
    q=b[b.component.eq(comp_id)]
    centers=q[q.epic.isin(x.epic)]
    reasons=[]
    if len(centers)!=1:reasons.append('multiple')
    if (q.known=='True').any()or q.control.ne('').any():reasons.append('known')
    if len(q.drop_duplicates(['train','test']))>1:reasons.append('incompatible')
    if q.epic.isin(seen.epic).any():reasons.append('history')
    if q.ntic.ne('1').any()or q.tid.duplicated().any():reasons.append('other TIC')
    if connections.loc[connections.component.eq(comp_id),'minimum'].min()<150.:reasons.append('close')
    if q.tid.eq('').any()or any(int(e)not in g for e in q.epic):reasons.append('missing')
    comp.append(dict(component=comp_id,n=len(q),centers=' '.join(centers.epic),reason='|'.join(reasons)))
    if reasons:continue
    for r in q.itertuples():
        v=g[int(r.epic)]
        members.append(dict(component=comp_id,center=centers.epic.iloc[0],primary=r.epic==centers.epic.iloc[0],epic=r.epic,
            tid=r.tid,Gaia=v.get('GAIA')or r.Gaia,tm_name=r.tm_name,ra=float(v.get('ra')or r.ra),dec=float(v.get('dec')or r.dec),
            pmra=v.get('pmRA'),pmdec=v.get('pmDEC'),train=r.train,test=r.test,Tmag=v.get('Tmag'),G=v.get('GAIAmag'),Kp=r.mag,ntic=r.ntic))
 summary=pd.DataFrame(comp);all0=pd.DataFrame(members)
 summary.to_csv(P/'components.csv',index=False)
 all0.to_csv(P/'member.csv',index=False,float_format='%.15g')
 print(summary.reason.value_counts().head(12));print(all0.groupby('primary').size())
 print(all0.isna().sum()[lambda t:t>0]);print(all0.groupby(['train','test','primary']).size())
if __name__=='__main__':components()
