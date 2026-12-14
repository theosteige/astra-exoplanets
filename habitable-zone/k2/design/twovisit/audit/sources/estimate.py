"""Static campaign compatibility check, C5+C18 with C16 strictly unopened."""
from pathlib import Path
from allocate import rows,sep
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from singlefold_catalog import table
from acquire import D
dest=Path('tmp/twovisit')
def main():
 x=table(D/'sample.csv');d=x[x.train.eq('5 18')&x.test.eq('16')].copy()
 b=pd.read_csv('tmp/deep/power.csv',dtype={'epic':str,'train':str,'test':str})
 d0=pd.read_csv(D/'deep/sample.csv',dtype={'epic':str})
 k=pd.read_csv('tmp/compacts/returns.csv',dtype=str);k=k[k.reasons.str.contains('16_')]
 print('C16 relevant IDs',len(k))
 # Complete geometric adjacency, all-to-all across the same epochs as the prior header cohort.
 p=rows(x);n,l,_=p.shape
 edges=cKDTree(p.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200.)),output_type='ndarray')//l
 i,j=np.unique(edges[edges[:,0]!=edges[:,1]],axis=0).T
 count,lab=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(n,n)),directed=False)
 x['component']=lab
 l0=rows(k)
 flags=[]
 for label,s in x[x.epic.isin(d.epic)].groupby('component'):
    h=x[x.component.eq(label)]
    if len(s)!=len(h):continue
    known=h.known.eq('True').any()or h.control.ne('').any()
    count=len(h)
    if count>10:continue
    minimum=min([sep(p[a],p[b])for a in h.index for b in h.index if a<b]+[9999.])
    a=cKDTree(l0.reshape((-1,3))).query(p[h.index].reshape((-1,3)))[0].min()
    dist=3600.*np.rad2deg(2*np.arcsin(.5*a))
    repeat=h.epic.isin(d0.epic).any()
    for r in h.itertuples():flags.append(dict(epic=r.epic,component=label,count=count,minimum=minimum,known=known,deep=repeat,nearest_return=dist))
 u=pd.DataFrame(flags).merge(b,on='epic',how='left',validate='one_to_one')
 ev=set().union(*(set(table(D/f/'sample.csv').epic)for f in ('everest','everest2')))
 u['everest']=u.epic.isin(ev)
 subset=u[(u.minimum>=150)&(u.nearest_return>=405.)&~u.known&~u.deep&u.everest]
 print('unspent groups',len(subset),subset.component.nunique())
 print(subset.groupby([subset.q16.notna(),subset.clean.fillna(False),subset['count'].gt(1)]).agg(n=('epic','size'),q16=('q16','sum'),q25=('q25','sum')).round(2))
 z=subset[subset.clean.eq(True)&subset.blend.lt(.09)&((subset.q16>.03)|(subset.q25>.15))]
 print('first potential',len(z),z.component.nunique())
 print(z[['epic','tid','component','count','r','q16','q25','nearest_return']].nlargest(8,'q16').round(3))
 u.to_csv(dest/'initial.csv',index=False)
if __name__=='__main__':main()
