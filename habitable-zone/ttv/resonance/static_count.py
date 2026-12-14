"""Rank unassigned Kepler footprints, without opening observations or metadata that encode event times."""
import os,sys,csv,json,gzip
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent;T=D.parent;E=T/'elongated'
def xyz(ra,dec):
 a,b=np.deg2rad(ra),np.deg2rad(dec)
 return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]).T
def clear():
 q=pd.read_csv(E/'targetable.csv.gz',dtype={'st_quarters':str})
 more=pd.read_csv(E/'metadata.csv')
 mask=cKDTree(xyz(more.ra,more.dec));dist,ind=mask.query(xyz(q.ra,q.dec));q['recent']=dist*206264.8
 q['peer_min']=np.minimum(q.recent,q.old)
 q=q[(q.plausible)&(q.recent>128.)&(q.nq>=4)&(q.events>=2.65)].copy()
 q['band']=np.select([q.old<90.,q.old<110.,q.old<125.],['60-90','90-110','110-125'],default='125+')
 q['est16']=q.z16x*np.sqrt(q.events)
 q['est24']=q.z25x*np.sqrt(q.events)*(.96**2)
 q['rho']=q.Mass/q.Rad**3
 q['harm']=np.where(q.known>0,q.prv/q['last'].clip(.1),np.inf)
 return q
if __name__=='__main__':
 q=clear()
 for label,qq in q.groupby('band'):
  print(label,len(qq),qq.KIC.nunique())
  for cat,v in [('all',qq),('multi',qq[qq.known>=2]),('known',qq[qq.known>=1]),('short',qq[qq.prv<110]),('M',qq[(qq.Rad<.56)&(qq.Teff<4100)]),('fast',qq[qq.prv<75]),('sensitive',qq[(qq.est16>10)&(qq.events>4.)]),('reachable',qq[(qq.est24>10)&(qq.events>5.)])]:
   print(' ',cat,len(v),'prior_known',int(sum(v.known>0)),'close',int(sum(v.harm<2.5)), 'N>4',sum(v.events>4.), '1.6>10',sum((v.est16>10)&(v.events>4.)), '2.4>10',sum((v.est24>10)&(v.events>4.)))
 axes='KIC band known last prv Teff Rad kepmag z16x events est16 est24 nq'.split()
 print('best no overlap',q[(q.band=='125+')&(q.events>3.9)].nlargest(10,'est16')[axes].round(3).to_string(index=False))
 print('known 125+',q[(q.band=='125+')&(q.known>0)].nlargest(12,'est16')[axes].round(3).to_string(index=False))
 print('known 90–125',q[(q.band.isin(['90-110','110-125']))&(q.known>0)].nlargest(12,'est16')[axes].round(3).to_string(index=False))
