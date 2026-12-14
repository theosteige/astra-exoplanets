"""Static compatibility audit on the previous repeated-campaign census."""
from pathlib import Path
import sys
sys.path.insert(0,'.')
sys.path.insert(1,'tmp/compacts')
from allocate import rows,sep,Y
from singlefold_catalog import visits,stellar,table
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from acquire import D
import numpy as np,pandas as pd,json,gzip,re
ROOT=Path('tmp/interlock')
def main():
    # Campaign role comparisons are predeclared. The primary and its entire
    # sky component must share the original train and test roles.
    v=visits(Path('..'));old=table(D/'compacts/audit/returns.csv.gz')
    assert set(old.epic)<=set(v.epic)
    never={211407372:18,212744106:17,212563850:17,212563954:17,212621588:17,
           212596094:17,212790999:17,212005981:16,211642289:16}
    v.to_csv(ROOT/'late.csv',index=False)
    assert all(any(('%d_'%c)in x for x in v[v.epic.eq(str(e))].reasons) for e,c in never.items() if e not in (211407372,212744106))
    print('late visits',len(v),len(old),'added',sorted(set(v.epic)-set(old.epic)))
    b=table(D/'sample.csv');n=len(b);p=rows(b);Y0=p.shape[1]
    edges=cKDTree(p.reshape((-1,3))).query_pairs(2*np.sin(np.deg2rad(405./7200)),output_type='ndarray')//Y0
    a,s=np.unique(edges[edges[:,0]!=edges[:,1]],axis=0).T
    count,lab=connected_components(coo_matrix((np.ones(len(a)),(a,s)),shape=(n,n)),directed=False)
    b['component']=lab;g=stellar()
    known=set(table(D/'history.csv').epic)
    prior=set(map(str,never))
    prior|=set().union(*(set(table(D/k/'sample.csv').epic)for k in ('deep','twovisit','compacts','imaged','fill','serendip','relay','triplet')))
    prior|=set(table(D/'twovisit/footprints/members.csv').epic)
    prior|=set(table(D/'compacts/footprints/members.csv').query("group_clear=='True'").epic)
    # Original alternatives never spent here otherwise, no known controls.
    y=pd.read_csv('tmp/deep/power.csv',dtype={'epic':str,'tid':str,'Gaia':str,'train':str,'test':str})
    x=y[y.has_ev & y.clean & y.blend.lt(.09)& y.Gaia.notna() & ((y.q16>=.035)|(y.q25>=.18))].copy()
    x=x.merge(b[['epic','component']],on='epic',validate='one_to_one')
    x=x.sort_values(['component','q16','strong25','epic'],ascending=[True,False,False,True])
    print('power qualifying',len(x),'preliminary')
    tags=[];members=[];reserved={}
    # A previous 18 exposure on a 5+18 D case is acceptable only when C16 is
    # the nominated test and all C18 group members share that same role.
    for mode in ('5','6','5 18'):
        data=v[v.reasons.str.contains('16_|17_'if mode=='5 18'else'16_|17_|18_')].copy()
        r=rows(data);reserved[mode]=(data,cKDTree(r.reshape(-1,3)))
    for group,w in x.groupby('component',sort=True):
        h=b[b.component==group];t=w.iloc[0];center=t.epic
        who=set(h.epic);why=[]
        if len(h)>10:why.append('large')
        if h.known.eq('True').any()or h.control.ne('').any()or (known & who):why.append('known')
        if len(h.drop_duplicates(['train','test']))>1:why.append('different_role')
        if h.ntic.ne('1').any()or h.tid.duplicated().any()or h.tid.eq('').any():why.append('ambiguous')
        sources=[str(g.get(int(m.epic),{}).get('GAIA')or m.Gaia or'')for m in h.itertuples()]
        if not all(sources)or len(set(sources))<len(sources):why.append('gaia')
        if prior&who:why.append('assigned')
        close=min([sep(p[i],p[j])for i in h.index for j in h.index if i<j]+[1.e6])
        if close<150.:why.append('near')
        data,tr=reserved[t.train]
        dist,ix=tr.query(p[h.index].reshape(-1,3))
        j=ix[np.argmin(dist)]//Y0
        prior_sep=np.degrees(2.*np.arcsin(np.min(dist)*.5))*3600.
        if prior_sep<=405 or who&set(data.epic)or set(h.tid)&set(data.tid)or (set(sources)-{''})&set(data.Gaia):why.append('spent')
        if t.train=='5 18':
            early=v[v.epic.isin(h.epic)]
            if len(early)!=len(h)or not early.reasons.str.contains('18_').all():why.append('no_D_evidence')
        tags.append(dict(component=group,n=len(h),center=center,n_power=len(w),role=t.train,test=t.test,minimum=close,
           earlier=prior_sep,earlier_id=data.iloc[j]['epic'],why='|'.join(why)))
        if why:continue
        for r in h.itertuples():
            v0=g[int(r.epic)]
            members.append(dict(component=group,center=center,primary=r.epic==center,epic=r.epic,tid=r.tid,Gaia=v0.get('GAIA')or r.Gaia,
             tm_name=r.tm_name,ra=float(v0.get('ra')or r.ra),dec=float(v0.get('dec')or r.dec),
             pmra=v0.get('pmRA')or 0.,pmdec=v0.get('pmDEC')or 0.,train=r.train,test=r.test,Tmag=v0.get('Tmag'),G=v0.get('GAIAmag'),Kp=r.mag,ntic=r.ntic))
    z=pd.DataFrame(tags);m=pd.DataFrame(members)
    x=x.merge(z[['component','why','minimum','earlier','n_power','n']],on='component',validate='many_to_one')
    d=x[x.epic.isin(m[m.primary].epic)]
    print('rejected',z.why.value_counts().head(12).to_dict())
    print('primary',len(d),'members',len(m))
    print(d.groupby(['train','test']).agg(n=('epic','size'),q16=('q16','sum'),q25=('q25','sum'),strong16=('strong16','sum')).round(3).to_string())
    print(d[['epic','tid','r','prv','G','train','test','q16','q25','n']].nlargest(15,'q16').round(3).to_string(index=False))
    for label,o in [('initial',x),('components',z),('member',m),('directions',d)]:
        o.to_csv(ROOT/(label+'.csv'),index=False,float_format='%.15g')
if __name__=='__main__':main()
