"""Earliest D-only C5+C18 reranking prospects using field-compatible masks."""
from pathlib import Path
from singlefold_catalog import visits,table
from acquire import D
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from allocate import rows,Y,sep
from rank_k2 import stellar
R=Path('tmp/twovisit')
dt={n:str for n in ('epic','tid','Gaia','train','test')}
def main():
  y=pd.read_csv(R/'initial.csv',dtype={'epic':str})
  x=pd.read_csv('tmp/deep/power.csv',dtype=dt)
  v=visits(Path('..'));v.to_csv(R/'returns.csv',index=False,float_format='%.15g')
  loc=rows(v)
  b=table(D/'sample.csv')
  p=rows(b)
  # Every member must have same planned visits and no previous C16 or C17.
  other=D/'compacts/audit/member.csv.gz'
  vbad=v[v.reasons.str.contains('16_|17_')]
  w=rows(vbad)
  z=y[(y.minimum>=150)&(y.nearest_return>=405.)&~y.known&~y.deep&y.everest&y.clean.eq(True)&y.blend.lt(.09)&((y.q16>.03)|(y.q25>.15))].copy()
  z=z.sort_values(['component','q16','q25','epic'],ascending=[True,False,False,True])
  prim=z.drop_duplicates('component')
  q=x.merge(prim[['component','epic']],validate='one_to_one')
  q.to_csv(R/'directions.csv',index=False,float_format='%.15g')
  G=stellar();a=[];alternates=[]
  ty=cKDTree(w.reshape((-1,3)))
  groups=[]
  for c,r in prim.groupby('component'):
    qq=y.loc[y.component.eq(c)]
    members=b[b.epic.isin(qq.epic)].copy();assert len(qq)==len(members)
    center=r.epic.iloc[0]
    u=p[members.index]
    d=np.rad2deg(2.*np.arcsin(ty.query(u.reshape((-1,3)))[0].min()/2.))*3600.
    assert (members.train=='5 18').all()and(members.test=='16').all()
    labels=v[v.epic.isin(members.epic)]
    assert not labels.reasons.str.contains('16_|17_').any()
    veto=[]
    if d<=405:veto.append('prior_proximity')
    if members.ntic.ne('1').any()or members.tid.duplicated().any()or members.tid.eq('').any():veto.append('ambiguous')
    gaia=[str(G.get(int(k.epic),{}).get('GAIA') or k.Gaia or '') for k in members.itertuples()]
    if ''in gaia or len(set(gaia))!=len(members):veto.append('gaia')
    if any(k.Gaia and k.Gaia!=g for k,g in zip(members.itertuples(),gaia)):veto.append('gaia_mismatch')
    if len(labels)!=len(members):veto.append('visit_roles')
    if any(int(e)not in G for e in members.epic):veto.append('catalog')
    if members.control.ne('').any() or members.known.eq('True').any():veto.append('known')
    groups.append(dict(component=c,n=len(members),center=center,others=' '.join(members.epic[members.epic.ne(center)]),
       neighbors=qq.minimum.min(),distance=d,veto='|'.join(veto)))
    if veto:continue
    for k in members.itertuples():
       g=G[int(k.epic)]
       a.append(dict(component=c,center=center,primary=k.epic==center,epic=k.epic,tid=k.tid,Gaia=g.get('GAIA')or k.Gaia,tm_name=k.tm_name,
                  ra=float(g.get('ra')or k.ra),dec=float(g.get('dec')or k.dec),pmra=g.get('pmRA'),pmdec=g.get('pmDEC'),
                  train=k.train,test=k.test,Tmag=g.get('Tmag'),G=g.get('GAIAmag'),Kp=k.mag,ntic=k.ntic))
  u=pd.DataFrame(a);gg=pd.DataFrame(groups)
  gg.to_csv(R/'components.csv',index=False,float_format='%.15g');u.to_csv(R/'member.csv',index=False,float_format='%.15g')
  print(gg.to_string(index=False));print(len(z),len(q),len(gg),len(u))
if __name__=='__main__':main()
