"""Metadata selection for the late K pilot. Never reads TESS or K2 time series."""
from select_sample import catalogue_data,hz
from acquire import A,D,write,sha,stamp
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
import csv,gzip,hashlib,io,sys,json

BASE=D/'latek'
def pin(p,b):
 if p.is_file():assert b==p.read_bytes(),str(p)+' differs'
 else:write(p,b)
def candidates():
 q,k,sources=catalogue_data()
 members=set()
 for f in (D/'sample.csv',D/'external/sample.csv',D/'blocked/sample.csv',Path('findings/secondary/212609826/combined/detector_controls.csv')):
  members.update(pd.read_csv(f,usecols=['epic'],dtype=str).epic.astype(int))
 q=q[(~q.index.isin(members))&(q.ntic==1)&q.tid.notna()&q.ra.notna()&q.dec.notna()&~q.known].copy()
 q=q[q.camps.map(lambda v:v[0]!=16 and len(v)>1)]
 q['mag']=q.k2_kepmag.fillna(q.Kpmag);q['r']=q.Rstar.fillna(q.k2_rad);q['t']=q.Teff.fillna(q.k2_teff)
 q['mass']=q.Mstar.where(q.Mstar.between(.075,.96)).fillna(q.k2_mass).fillna(q.r).clip(.075,.96)
 q['origin']=np.where(q.Rstar.notna(),'HU','EPIC');q['tid']=q.tid.astype('Int64')
 q['all']=q.camps.map(lambda v:' '.join(map(str,v)))
 triple=q['all']=='5 16 18'
 color=q.mag-q.k2_kmag
 good=(q.mag.between(8,16.8))&(q.tm_name.notna())&(color>1.15)
 normal=(q.r.between(.075,.98)&q.mass.between(.075,.96)&q.t.between(2400.,5250.))
 red=(color>2.7)&(q.mag<16.2)
 loose=good&(normal|red)&(triple|(q.mag<=15.3))
 z=q[loose]['tid Gaia tm_name ra dec all count origin t r mass mag k2_kmag'.split()].reset_index()
 z=z.sort_values('epic').drop_duplicates(['tid']).reset_index(drop=True)
 pin(BASE/'potential.csv',z.to_csv(index=False,lineterminator='\n').encode())
 pin(BASE/'metadata.json',(json.dumps({k:{a:b[a]for a in ['url','sha256','size']}for k,b in sources.items()},indent=2,sort_keys=True)+'\n').encode())
 print('Metadata candidates',len(z),z.groupby('all').size(),flush=True)

def sph(x,a,b):
 ra,dec=np.deg2rad(x[[a,b]].astype(float).to_numpy()).T
 return np.stack((np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)),axis=1)

def guard_catalogs(root,extra=()):
 # Publicly archived geometric summaries make reprocessing possible without
 # accessing the other studies. Full input rosters remain with those teams.
 yield 'K2primary',D/'sample.csv',105.,('epic','tid','Gaia','ra','dec')
 for stage in ['external','blocked']:yield 'K2'+stage,D/stage/'sample.csv',105.,('epic','tid','Gaia','ra','dec')
 yield 'K2controls',Path('findings/secondary/212609826/combined/detector_controls.csv'),105.,('epic',None,None,'ra','dec')
 yield 'outerK2',root/'outer/kbridge/eligible.csv',105.,('epic','tic','gaia','ra','dec')
 yield 'outerTESS',root/'outer/target_list.csv',105.,(None,'tic',None,'ra','dec')
 yield 'survey',root/'survey/stars.csv',105.,(None,'tic','source_id','ra16','dec16')
 yield 'hybrid',root/'survey/hybrid/stars.csv.gz',105.,(None,'tic','source_id','ra16','dec16')
 yield 'FFIinitial',root/'ffi/cohort.csv',300.,(None,None,'source_id','ra','dec')
 yield 'FFIfrontier',root/'ffi/frontier_proposal.csv',300.,(None,None,'source_id','ra','dec')
 for i,f in enumerate(extra):
  yield 'FFI'+str(i+2),Path(f),300.,(None,None,'source_id','ra','dec')
def guards(root,extra=()):
 z=pd.read_csv(BASE/'potential.csv',dtype=str,keep_default_na=False);x=sph(z,'ra','dec')
 out=pd.DataFrame(dict(epic=z.epic,excluded=False))
 journal={}
 for label,p,limit,cols in guard_catalogs(root,extra):
  a,b,c,u,v=cols
  y=pd.read_csv(p,dtype=str,usecols=[i for i in cols if i],keep_default_na=False)
  dup=np.zeros(len(z),bool)
  for i,k in zip([a,b,c],['epic','tid','Gaia']):
   if i:dup|=z[k].isin(set(y[i].values)-{'','nan','None'}).to_numpy()
  for i in (u,v):y[i]=pd.to_numeric(y[i],errors='coerce')
  y=y[np.isfinite(y[u])&np.isfinite(y[v])]
  dist,_=cKDTree(sph(y,u,v)).query(x,workers=1)
  sep=np.rad2deg(2*np.arcsin(np.clip(dist/2.,0,1)))*3600
  out[label]=np.round(sep,3);out[label+'_duplicate']=dup
  m=dup|(sep<limit)
  out['excluded']|=m
  journal[label]=dict(limit_arcsec=limit,n=len(y),sha256=sha(p.read_bytes()),n_excluded=int(m.sum()))
  print(label,len(y),int(m.sum()),'excluded',flush=True)
 pin(BASE/'guard_reports.csv',out.to_csv(index=False,lineterminator='\n').encode())
 pin(BASE/'guard_inputs.json',(json.dumps(journal,indent=2,sort_keys=True)+'\n').encode())
 print('Eligible',len(out)-int(out.excluded.sum()))
if __name__=='__main__':
 if sys.argv[1]=='initial':candidates()
 elif sys.argv[1]=='guards':guards(Path(sys.argv[2]),sys.argv[3:])
 else:raise ValueError(sys.argv[1])
