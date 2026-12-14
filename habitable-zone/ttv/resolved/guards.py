"""Metadata-only position guards for resolved prime-Kepler targets, no release capability."""
from pathlib import Path
from collections import defaultdict
import re,os,hashlib,json,csv
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
D=Path(__file__).resolve().parent
TT=D.parent;S=TT.parent;OLD=Path(os.environ['OLD'])
def digest(p):
 with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(p.read_text())
def xyz(arr,y):
 a,b,u,v=arr.T
 a=np.radians(a+u*y/3.6e6/np.cos(np.radians(b)))
 b=np.radians(b+v*y/3.6e6)
 return np.column_stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)))
def distance(a,b):
 # Include all epoch pairings, guarding frame mismatches and older astrometry.
 q=np.full(len(a),np.inf);yrs=[-17.5,-16.,-5.,0.,11.]
 for yr in yrs:
  t=cKDTree(xyz(b,yr))
  for y in yrs:
   d=t.query(xyz(a,y))[0];q=np.minimum(q,2.*np.arcsin(d/2.)*206264.80625)
 return q
def guard():
 olda=read(TT/'ridge/inherited.json');oldb=read(TT/'ridge/guard_extra.json')['sources']
 names=set(olda)|set(oldb)
 names.update('PROJECT/'+p for p in ['outer/nirps/checked.csv','outer/nirps/clean_all.csv','k2/design/reseed/sample.csv','ttv/ridge/roster.csv','ttv/side/scenes.json','survey/stars.csv','survey/hybrid/stars.csv.gz','survey/hybrid_v0/stars.csv.gz','survey/controls.csv','survey/prior_visits.csv','survey/prior_to_gj.csv'])
 names.update('PROJECT/'+p for p in ['outer/uves/identities.csv','k2/design/unused19/sample.csv','k2/design/extended19/sample.csv','k2/design/block19/sample.csv','ttv/short/metadata.csv','ttv/short/roster.csv','astra-exoplanets/habitable-zone/revisit/allocation.csv.gz'])
 from bridge import fields
 gal,links,ambig=fields()
 targets=list(csv.DictReader((D/'targets.csv').open()));g=[gal[t['KIC']][0]for t in targets]
 x=np.array([[float(t['ra']),float(t['dec']),0.,0.]for t in targets])
 u=np.array([[float(t['ra']),float(t['dec']),float(t['pmra']or 0.),float(t['pmdec']or 0.)]for t in g])
 resolved={}
 tic=[t['TIC']or resolved.get(t['KIC'],{}).get('TIC','')for t in targets];ids=[j['source_id']for j in g];kic=[int(t['KIC'])for t in targets]
 kepler=['/ttv/bonus/','/ttv/side/','/ttv/frontier/','/kepler/','/temper/','/ttv/short/']
 timing=['/ttv/singles/','/ttv/sample.csv']
 tess=['/revisit/','/survey/','/ffi/','/ffi2/','/ttv/ridge/','/outer/target_list','/outer/late/','/ttv/horizons/']
 keys=['kepler','timing','tess','other'];limits=dict(zip(keys,[120.,180.,315.,400.]))
 n=len(x);near={k:np.full(n,np.inf)for k in keys};seen=[[]for q in x]
 ref={};prior=set();legacy=[]
 use=['ra16','dec16','ra','dec','RA','Dec','DEC','ra_deg','dec_deg','pmra','pmdec','sy_pmra','sy_pmdec','target_name','host','star','TIC ID','TIC','tic','tid','tic_id','source_id','Gaia','gaia','GaiaDR3','dr4','gaia3','gaia_dr3_id','KIC','donor']
 def coords(df):
  axes=next(((a,b)for a,b in [('ra16','dec16'),('ra','dec'),('ra_deg','dec_deg'),('RA','Dec'),('RA','DEC')]if a in df and b in df),None)
  if not axes:return None
  a,b=axes;col=df[[a,b]].copy();col.columns=['ra','dec']
  for v in ['pmra','pmdec']:
   col[v]=df[v]if v in df else df.get('sy_'+v,0.)
  return col.apply(pd.to_numeric,errors='coerce').dropna(subset=['ra','dec']).fillna(0.).to_numpy(dtype=float)
 def add(name,df,h,group):
  def identifiers(keys):
   return {e for col in keys if col in df for value in df[col]for e in re.findall(r'(?<![0-9])[0-9]{5,22}(?![0-9])',str(value))}
  tids=identifiers(['TIC ID','TIC','tic','tid','tic_id'])
  gids=identifiers(['source_id','Gaia','gaia','GaiaDR3','dr4','gaia3','gaia_dr3_id'])
  kids=identifiers(['KIC','donor'])
  if group=='tess':prior.update(map(int,tids))
  vec=coords(df)
  ref[name]=dict(kind=group,rows=len(df),ncoords=len(vec)if vec is not None else 0,sha256=h)
  sep=np.full(n,np.inf)
  if vec is not None and len(vec):
   sep=np.minimum(distance(x,vec),distance(u,vec))
  exact=np.array([str(a)in kids or b in tids or c in gids for a,b,c in zip(kic,tic,ids)])
  for j in np.where(exact|(sep<limits[group]))[0]:
   seen[j].append(dict(guard=group,source=name,exact=bool(exact[j]),sep=None if not np.isfinite(sep[j])else round(sep[j],5)))
  near[group]=np.minimum(near[group],np.where(exact,0.,sep))
 for name in sorted(names):
  kind,key=name.split('/',1);p=dict(PROJECT=S,OLD=OLD,CACHE=OLD.parent)[kind]/key
  if kind=='CACHE'or key in ['ffi/mamajek.txt','ttv/horizons/visits.csv.gz','ttv/horizons/stars.csv.gz','data/index/local.parquet','data/index/coordinates.parquet']:continue
  if key.endswith('numeric_entries'):
   z=sorted({int(a.name.split('.')[0])for a in p.parent.iterdir()if a.name.split('.')[0].isdigit()})
   h=hashlib.sha256(('\n'.join(map(str,z))+'\n').encode()).hexdigest()
   add(name,pd.DataFrame({'tic':z}),h,'tess');continue
  group='tess'if kind=='OLD'or any(v in name for v in tess)else 'timing'if any(v in name for v in timing)else 'kepler'if any(v in name for v in kepler)else 'other'
  if p.suffix=='.json':
   vals=read(p);df=pd.DataFrame([r['d']for r in vals]if key=='ttv/side/scenes.json'else vals)
  elif p.suffix=='.parquet':df=pd.read_parquet(p,columns=['tic']).drop_duplicates()
  else:df=pd.read_csv(p,dtype=str,keep_default_na=False,usecols=lambda c:c in use)
  if key=='outer/coralie/grouped.csv':df=df[df.target_name.isin(pd.read_csv(p.parent/'stellar.csv').host)];assert len(df)==5
  if key=='outer/spirou/guard.csv':df=df[df.target_name.isin(pd.read_csv(p.parent/'stars.csv').star)];assert len(df)==7
  add(name,df,digest(p),group)
 path=OLD/'data/index/coordinates.parquet'
 l=pd.read_parquet(path,columns=['tic','ra','dec']);l=l[l.tic.isin(prior)].drop_duplicates()
 add('OLD/data/index/coordinates.parquet',l,digest(path),'tess')
 extra=pd.DataFrame(dict(ra=[350.40604,130.026779,199.67312,43.2537,133.0417283,132.8199581,132.8434793],dec=[17.29039,19.092878,-10.3674,16.85,11.9246778,11.9442886,12.0048191]))
 add('manual',extra,hashlib.sha256(extra.to_csv(index=False).encode()).hexdigest(),'other')
 out=[]
 peer=cKDTree(xyz(x,0.)).query(xyz(x,0.),k=2)[0][:,1];peer=2*np.arcsin(peer/2.)*206264.80625
 assert ref['PROJECT/k2/design/unused19/sample.csv']['sha256']=='80850e55717f299a398322ace79d752e9213f078d802b215194c25a825cb1215'
 assert ref['PROJECT/k2/design/extended19/sample.csv']['sha256']=='7c9f5e65d3ac8cfa4672c025af84502e1c614884861392adb308edb3bafe4e5d'
 assert ref['PROJECT/k2/design/block19/sample.csv']['sha256']=='e2785f9c7e9481443b2ef2807595e47be538b8294fe5d7ee2b3cbc669c32754f'
 for i,a in enumerate(kic):
  d={k:round(float(near[k][i]),5)for k in keys}
  out.append(dict(KIC=a,**d,tess_flag=int(d['tess']<=315.),peer=round(peer[i],4),conflict=int(any(d[k]<=limits[k]for k in ['kepler','timing','other'])or peer[i]<=120.)))
 with (D/'guards.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 (D/'guards.json').write_text(json.dumps(dict(inputs=ref,thresholds=limits,overlaps=dict(zip(kic,seen))),indent=1)+'\n')
 print('sets',len(ref),'KIC',len(kic),'minima',{k:np.min(near[k])for k in keys},'min pair',peer.min())
 print('conflicts',[a['KIC']for a in out if a['conflict']],'TESS',sum(a['tess_flag']for a in out))
 if any(a['conflict']for a in out):print('detailed conflicts',[(a['KIC'],[t for t in seen[i]if t['guard']!='tess'])for i,a in enumerate(out)if a['conflict']][:10])
if __name__=='__main__':guard()
