"""Forecast sensitivity and freeze the GCNS-host discovery sample.

Only the positions, published stellar catalog, sector geometry and exclusion
record enter the selection. No light curve or detector value enters here.
"""
from nearby_catalog import N, pin, save, sph
from rank_k2 import bounds
from acquire import sha,stamp
from scipy.spatial import cKDTree
from pathlib import Path
import numpy as np,pandas as pd, json,sys

def eligible():
 g=pd.read_csv(N/'potential.csv',dtype={'tid':str,'Gaia':str,'camps':str})
 a=pd.read_csv(N/'guards.csv')
 s=g.merge(a[['epic','excluded','MEarth_match']],on='epic',validate='one_to_one')
 return s[~s.excluded].copy()
def geometry():
 import tess_stars2px as point
 g=eligible();dec=g.dec.to_numpy();ra=g.ra.to_numpy()
 # Epoch 2022.5 approximates the midpoint of S1 through S110.
 x=ra+6.5*g.pmra.to_numpy()/(3.6e6*np.cos(np.deg2rad(dec)));y=dec+6.5*g.pmdec.to_numpy()/3.6e6
 t=point.tess_stars2px_function_entry(g.epic.to_numpy(),x,y)
 a=pd.DataFrame(dict(epic=t[0],sector=t[3],camera=t[4],ccd=t[5],col=t[6],row=t[7]))
 a=a[a.sector.between(1,110)&a.col.between(57,2081)&a.row.between(13,2037)]
 assert not a.duplicated(['epic','sector']).any()
 save('positions.csv',a)
 pin(N/'geometry.json',(json.dumps(dict(implementation='tess-point',sha256=sha(Path(point.__file__).read_bytes()),epoch=2022.5,sector_min=1,sector_max=110),indent=2)+'\n').encode())
 print('predicted positions',len(a),a.epic.nunique(),flush=True)
def select():
 m=eligible();g=pd.read_csv(N/'positions.csv')
 m['sectors']=m.epic.map(g.groupby('epic').sector.agg(lambda x:' '.join(map(str,sorted(set(x)))))).fillna('')
 m['n']=m.epic.map(g.groupby('epic').sector.nunique()).fillna(0).astype(int)
 for i,k in enumerate(('prv','prg','pmg','pem')):
  m[k]=365.256*(m.lum/m.teff.map(lambda t:bounds(t)[i]))**.75/m.mass**.5
 m['dur_h']=1.815*m.rad*(m.prg/m.mass)**(1./3.)
 m['depth1']=1.e6/(109.076*m.rad)**2
 m['snr1']=m.depth1/np.hypot(75.,105.*10**(.243*(m.k2_kepmag-12.)))*np.sqrt(m.dur_h/.49*68/m.prg)
 m['snr_tess1']=m.depth1*np.sqrt(m.dur_h*20*m.n/m.prg)/np.hypot(60.,220.*10**(.255*(m.tmag-10.)))
 m['repeat']=m.camps.str.contains(' ')
 m['mode']=np.where(m['repeat'],'repeat',np.where(m.MEarth_match,'MEarth','TESS'))
 # Use the first campaign for discovery. The earlier fragment of campaign
 # 11 is always reserved, even for an otherwise single-visit star.
 m['train']=m.camps.str.split().str[0].astype(int).replace({10:102,11:112})
 def reserve(x):
  codes=[]
  for k in map(int,x.split()):
   if k==11:codes.extend([111,112])
   elif k==10:codes.extend([101,102])
   else:codes.append(k)
  active={11:112,10:102}.get(int(x.split()[0]),int(x.split()[0]))
  return ' '.join(str(k)for k in codes if k!=active)
 m['test']=m.camps.map(reserve)
 m['score']=np.minimum(m.snr1/8.,m.snr_tess1/4.)
 m['pmin']=np.maximum(1.7,m.prv*.82);m['pmax']=np.minimum(75.,m.pem*1.23)
 durable=(m.n>=2)&(m.score>=1./2.15**2)&(m.prv<=36)&(m.k_msig_2mass<.08)
 m=m[m['repeat']|m.MEarth_match|durable].copy()
 m=m.sort_values(['repeat','MEarth_match','score','epic'],ascending=[False,False,False,True]).reset_index(drop=True)
 tree=cKDTree(sph(m,'ra','dec'));reject=set()
 for i in range(len(m)):
  if i not in reject:reject.update(j for j in tree.query_ball_point(tree.data[i],300./206264.806)if j>i)
 m=m[~m.index.isin(reject)].iloc[:185].copy()
 m=m.rename(columns={'rad':'r','teff':'t','k2_kepmag':'mag','MEarth_match':'MEarth'})
 cols='epic tid Gaia tm_name ra dec pmra pmdec camps train test mode MEarth sectors n mag tmag r mass t lum prv prg pmg pem pmin pmax dur_h depth1 snr1 snr_tess1 score'.split()
 return m[cols]

def prepare():
 m=select()
 if len(m)<150 or len(m)>185:raise ValueError('outside scope')
 for col in ('epic','tid','Gaia','tm_name'):assert not m[col].duplicated().any()
 save('sample.csv',m)
 p=N/'split.json';t=json.loads(p.read_bytes())['utc']if p.exists()else stamp()
 files=['potential.csv','guards.csv','sources.json','positions.csv','geometry.json','sample.csv']
 record=dict(utc=t,n=len(m),hashes={k:sha((N/k).read_bytes())for k in files},
   fields='All train and test columns list K2 campaign codes. A blank test means no separate K2 campaign. C101 is not presumed usable. Sector numbers are predicted possible geometric coverage only.',
   design='Entire assigned K2 training campaign, EVEREST FCOR and K2SFF. No other K2 campaign is used in discovery. TESS, ground and RV values stay closed. Any holdout access requires a new timestamped prediction and prior-access audit. Prior K2 control stars only.',
   controls='Run the original 12 FCOR controls identically. Use signed transit and anti-transit searches. No credit for different reductions of the same exposures as independent recovery.')
 pin(p,(json.dumps(record,indent=2)+'\n').encode())
 print('selection',len(m),m['mode'].value_counts().to_dict(),m.train.value_counts().to_dict(),'estimated 1.6',sum(m.score*1.6**2>=1))
 print('sample',record['hashes']['sample.csv'],'split',sha(p.read_bytes()))
if __name__=='__main__':
 if '--geometry'in sys.argv:geometry()
 prepare()
