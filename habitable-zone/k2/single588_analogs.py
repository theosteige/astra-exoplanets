"""K2 C17 single-visit comparison fields. Uses astrometric metadata only."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from latek_candidates import guard_catalogs,sph,cKDTree
from optics_plan import ROOT as PREVIOUS,pin,sha
from single588_plan import OUT
ROOT=OUT/"test_design"
E='212621588'
N=18
def read():
 a=Path('archive')
 f=pd.read_csv(a/'k2ticxmatch_20210831.csv.gz',dtype=str,keep_default_na=False)
 m=pd.read_csv(a/'nasa_k2.csv',dtype=str,keep_default_na=False)
 known=pd.read_csv(a/'k2pandc.csv',dtype=str,usecols=['epic_hostname','epic_candname','tic_id'],keep_default_na=False)
 # Exclude both confirmed hosts and previously reported candidates/false positives.
 host=set(known.epic_hostname.str.extract(r'(\d{9})')[0])|set(known.epic_candname.str.extract(r'(\d{9})')[0])
 tid=set(known.tic_id.str.extract(r'(\d+)')[0])
 center=sph(f[f.epic==E],'ra','dec')[0]
 f=f[(f.campaign=='17')&~f.epic.duplicated(keep=False)&~f.tid.duplicated(keep=False)&~f.epic.isin(host)&~f.tid.isin(tid)&(f.tid!='')]
 m=m[~m.epic_number.duplicated(keep=False)&(m.k2_campaign_str=='17')]
 r=f[['epic','tid','ra','dec']].merge(m[['epic_number','k2_kepmag','k2_kmag']],left_on='epic',right_on='epic_number',validate='1:1').drop(columns='epic_number')
 r['kp']=pd.to_numeric(r.pop('k2_kepmag'),errors='coerce')
 r['kmag']=pd.to_numeric(r.pop('k2_kmag'),errors='coerce')
 r['sep_deg']=np.rad2deg(2*np.arcsin(np.linalg.norm(sph(r,'ra','dec')-center,axis=1)/2))
 # No color restriction. Match apparent brightness as closely as practical.
 r=r[r.sep_deg.between(600./3600.,2.5)&r.kp.between(13.65,15.15)].copy()
 r['rank_metric']=r.sep_deg+.35*abs(r.kp-14.361)
 return r.sort_values(['rank_metric','epic']).reset_index(drop=True)
def guards(r,directory):
 tables=list(guard_catalogs(directory,[directory/'ffi2/roster.csv']))
 tables.extend([('K2late',Path('design/latek/sample.csv'),300.,('epic','tid','Gaia','ra','dec')),('K2near',Path('design/nearby/sample.csv'),300.,('epic','tid','Gaia','ra','dec')),('K2controls2',Path('findings/secondary/211904757/controls/members.csv'),300.,('epic',None,None,'ra','dec')),('MEarth',directory/'outer/mearth/active.csv.gz',300.,(None,None,None,'ra','dec'))])
 tables.append(('earlierC17',PREVIOUS/'analog.csv',300.,('epic','tid',None,'ra','dec')))
 x=sph(r,'ra','dec');out=pd.DataFrame(dict(epic=r.epic,excluded=False))
 journal={}
 for label,p,_,cols in tables:
  a,b,c,u,v=cols
  z=pd.read_csv(p,dtype=str,usecols=[i for i in cols if i],keep_default_na=False)
  dup=np.zeros(len(r),bool)
  for i,k in ((a,'epic'),(b,'tid')):
   if i:dup|=r[k].isin(set(z[i].values)-{'','nan','None'}).to_numpy()
  for i in (u,v):z[i]=pd.to_numeric(z[i],errors='coerce')
  z=z[np.isfinite(z[u])&np.isfinite(z[v])]
  d,_=cKDTree(sph(z,u,v)).query(x,workers=1)
  sep=np.rad2deg(2*np.arcsin(d/2))*3600
  out[label]=np.round(sep,3);out[label+'_duplicate']=dup
  m=dup|(sep<300);out['excluded']|=m
  journal[label]=dict(limit_arcsec=300,n=len(z),sha256=sha(p.read_bytes()),n_excluded=int(m.sum()))
 pin(ROOT/'analog_guard.csv',out.to_csv(index=False,lineterminator='\n').encode())
 pin(ROOT/'analog_inputs.json',(json.dumps(journal,indent=2,sort_keys=True)+'\n').encode())
def choose(r):
 g=pd.read_csv(ROOT/'analog_guard.csv',dtype={'epic':str})
 assert (g.epic==r.epic).all()
 x=sph(r,'ra','dec');ids=[]
 for i in np.flatnonzero(~g.excluded):
  if any(np.linalg.norm(x[i]-x[j])<2*np.sin(np.deg2rad(300./3600.)/2)for j in ids):continue
  ids.append(i)
  if len(ids)==N:break
 q=r.iloc[ids];assert len(q)==N
 pin(ROOT/'analog.csv',q.to_csv(index=False,lineterminator='\n').encode())
 earlier=pd.read_csv(PREVIOUS/'analog.csv',dtype={'epic':str,'tid':str})
 shared=pd.concat([earlier.assign(shared=True),q.assign(shared=False)],ignore_index=True)
 w=pd.read_csv('design/sample.csv',dtype={'epic':str},usecols=['epic','ra','dec'])
 x=sph(shared,'ra','dec')
 for e in ['212621588','212563850','212563954']:
  a=sph(w[w.epic==e],'ra','dec')[0]
  distances=2*np.arcsin(np.linalg.norm(x-a,axis=1)/2)*206264.806
  shared['arcsec_'+e]=distances
  assert distances.min()>=300.
 assert not shared.epic.duplicated().any()and not shared.tid.duplicated().any()
 pin(ROOT/'shared.csv',shared.to_csv(index=False,lineterminator='\n').encode())
 print('All',len(shared),'min distances',shared[['arcsec_'+e for e in ['212621588','212563850','212563954']]].min().round(1).to_dict())
 print('Candidates, guarded, selected',len(r),sum(g.excluded),len(q),'Kp range',q.kp.min(),q.kp.max(),'Separation deg range',q.sep_deg.min(),q.sep_deg.max())
 print(sha((ROOT/'analog.csv').read_bytes()))
if __name__=='__main__':
 r=read()
 if len(sys.argv)>1:guards(r,Path(sys.argv[1]))
 choose(r)
