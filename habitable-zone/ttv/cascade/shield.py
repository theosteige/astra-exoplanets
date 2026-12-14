"""Metadata-only position guards for prime Kepler host reanalysis, no release capability."""
from pathlib import Path
from collections import defaultdict,Counter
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
 q=np.full(len(a),np.inf);yrs=[-17.5,-16.,-8.5,-5.,0.,11.]
 for yr in yrs:
  t=cKDTree(xyz(b,yr))
  for y in yrs:
   d=t.query(xyz(a,y))[0];q=np.minimum(q,2.*np.arcsin(d/2.)*206264.80625)
 return q
def guard():
 from identity import limit
 import pyarrow as pa
 pa.set_cpu_count(1);pa.set_io_thread_count(1)
 limit()
 olda=read(TT/'ridge/inherited.json');oldb=read(TT/'ridge/guard_extra.json')['sources']
 names=set(olda)|set(oldb)
 names.update('PROJECT/'+p for p in ['outer/nirps/checked.csv','outer/nirps/clean_all.csv','k2/design/reseed/sample.csv','ttv/ridge/roster.csv','ttv/side/scenes.json','survey/stars.csv','survey/hybrid/stars.csv.gz','survey/hybrid_v0/stars.csv.gz','survey/controls.csv','survey/prior_visits.csv','survey/prior_to_gj.csv'])
 names.update('PROJECT/'+p for p in ['outer/uves/identities.csv','k2/design/unused19/sample.csv','k2/design/extended19/sample.csv','k2/design/block19/sample.csv','ttv/short/metadata.csv','ttv/short/roster.csv','astra-exoplanets/habitable-zone/revisit/allocation.csv.gz'])
 names.update('PROJECT/'+p for p in ['k2/design/faint19/sample.csv','outer/hires25/priority.csv','outer/gaiaultra/directions.csv.gz','ttv/ffi_footprint.csv','ttv/eclipse/guard.csv','ttv/resolved/roster.csv','ttv/resolved/metadata.csv'])
 names.update('PROJECT/'+p for p in ['ttv/gap/metadata.csv','ttv/gap/proposal.csv','ttv/gap/roster.csv','outer/trappists/stars.csv','astra-exoplanets/habitable-zone/frontier/stars.csv.gz','k2/design/imaged/sample.csv','k2/design/drift/sample.csv'])
 names.update('PROJECT/'+p for p in ['ttv/opal/metadata.csv','outer/ultrafaint/roster.csv','outer/innerhosts/identity.csv','k2/design/relay/sample.csv','k2/design/singlefold/sample.csv','k2/design/blocked/sample.csv'])
 names.update('PROJECT/'+p for p in ['ttv/resonance/metadata.csv','outer/spjoint/stars.csv','outer/joint725/stars.csv','ttv/elongated/metadata.csv','outer/outerrv/local.csv','k2/tmp/fill/ten.csv'])
 names.update('PROJECT/'+p for p in ['ttv/interior/metadata.csv','outer/xm/priority.csv','k2/tmp/serendip/guards64.csv'])
 names.update('PROJECT/'+p for p in ['ttv/companion/identity.csv','outer/yields/stars.csv','k2/tmp/triplet/guard.csv','k2/tmp/knear/directions.csv','k2/tmp/left/directions.csv'])
 names.update('PROJECT/'+p for p in ['ttv/wide/identity.csv','outer/neid4/stars.csv','k2/design/left19/sample.csv'])
 names.update('PROJECT/'+p for p in ['ttv/binary/pairs.csv','ttv/binary/field_guard.csv','outer/sporeshwo/stars.csv','k2/tmp/deep/directions.csv'])
 names.update('PROJECT/'+p for p in ['ttv/relay/identity.csv','ttv/relay/field_guard.csv','outer/novelrv/stars.csv','outer/pairir/stars.csv','k2/design/compacts/footprints/members.csv','k2/tmp/twovisit/member.csv'])
 names.update('PROJECT/'+p for p in ['ttv/remnant/identity.csv','ttv/remnant/field_guard.csv','outer/ohp/stars.csv'])
 names.update('PROJECT/'+n for n in ['ttv/innerguard/identity.csv','ttv/innerguard/field_guard.csv','outer/ropes/stars.csv'])
 names.update('PROJECT/'+n for n in ['ttv/fallback/identity.csv','ttv/fallback/field_guard.csv','outer/outerrv/hosts.csv','k2/tmp/interlock/member.csv'])
 names.update('PROJECT/'+n for n in ['ttv/conservative/identity.csv','ttv/conservative/field_guard.csv','k2/tmp/spectators/nominees.csv','outer/xrayrv/stars.csv'])
 names.add('PROJECT/ttv/cascade/past_apertures_full.csv')
 gal=read(D/'cones3.json')
 ordered=list(csv.DictReader((D/'pairs.csv').open()))
 fields={q['KIC']:q for q in csv.DictReader((D/'identity.csv').open())}
 targets=[fields[z['KIC']]for z in ordered];g=[gal[t['KIC']][0]for t in targets]
 host_kics={t['KIC']for t in targets}
 field=list(csv.DictReader((D/'field_guard.csv').open()))
 other=[t for t in field if t['science']=='0']
 assert [(r['KIC'],r['host'],r['GaiaDR3']) for r in other if r['KIC']in host_kics]==[]
 match={a['source_id']:a for v in gal.values()for a in v}
 initial=len(targets);targets.extend(dict(**r,TIC='')for r in other)
 owner=[v['KIC']for v in ordered]+[s['host']for s in other]
 g.extend(match[r['GaiaDR3']]for r in other)
 x=np.array([[float(t['ra']),float(t['dec']),0.,0.]for t in targets])
 u=np.array([[float(t['ra']),float(t['dec']),float(t['pmra']or 0.),float(t['pmdec']or 0.)]for t in g])
 resolved={}
 tic=[t['TIC']or resolved.get(t['KIC'],{}).get('TIC','')for t in targets];ids=[j['source_id']for j in g];kic=[int(t['KIC']or -1)for t in targets]
 kepler=['/ttv/bonus/','/ttv/side/','/ttv/frontier/','/kepler/','/temper/','/ttv/short/','/ttv/eclipse/','/ttv/resolved/','/ttv/gap/','/ttv/opal/','/ttv/elongated/','/ttv/resonance/','/ttv/interior/','/ttv/companion/','/ttv/wide/','/ttv/binary/','/ttv/relay/','/ttv/remnant/','/ttv/fallback/','/ttv/innerguard/','/ttv/conservative/','/ttv/cascade/past_apertures_full.csv']
 timing=['/ttv/singles/','/ttv/sample.csv']
 tess=['/revisit/','/survey/','/ffi/','/ffi2/','/frontier/stars.csv.gz','/ttv/ridge/','/outer/target_list','/outer/late/','/ttv/horizons/','/ttv/ffi_footprint.csv']
 keys=['kepler','timing','tess','other','adjacent'];limits=dict(zip(keys,[125.,180.,315.,400.,125.]))
 adjacent={f'PROJECT/astra-exoplanets/habitable-zone/{p}/roster.csv.gz'for p in ['kepler','temper']}
 p_arrays=[];donor_ids=set()
 n=len(x);near={k:np.full(n,np.inf)for k in keys};seen=[[]for q in x]
 ref={};prior=set();legacy=[]
 use=['group_clear','tier','ra16','dec16','ra','dec','RA','Dec','DEC','ra_deg','dec_deg','pmra','pmdec','sy_pmra','sy_pmdec','target_name','host','star','TIC ID','TIC','tic','tid','tic_id','source_id','GAIA','Gaia','gaia','GaiaDR3','dr4','gaia3','gaia_dr3_id','KIC','donor']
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
  gids=identifiers(['source_id','GAIA','Gaia','gaia','GaiaDR3','dr4','gaia3','gaia_dr3_id'])
  kids=identifiers(['KIC','donor'])
  if group=='tess':prior.update(map(int,tids))
  vec=coords(df)
  ref[name]=dict(kind=group,rows=len(df),ncoords=len(vec)if vec is not None else 0,sha256=h)
  sep=np.full(n,np.inf)
  if vec is not None and len(vec):
   sep=np.minimum(distance(x,vec),distance(u,vec))
  exact=np.array([str(a)in kids or b in tids or c in gids or s['GaiaDR3']in gids for a,b,c,s in zip(kic,tic,ids,targets)])
  for j in np.where(exact|(sep<=limits[group]))[0]:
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
  if name in adjacent:group='adjacent'
  if p.suffix=='.json':
   vals=read(p);df=pd.DataFrame([r['d']for r in vals]if key=='ttv/side/scenes.json'else vals)
  elif p.suffix=='.parquet':df=pd.read_parquet(p,columns=['tic']).drop_duplicates()
  else:df=pd.read_csv(p,dtype=str,keep_default_na=False,usecols=lambda c:c in use)
  if key=='astra-exoplanets/habitable-zone/frontier/stars.csv.gz':df=df[df.tier!='check'];assert len(df)==14718
  if key=='outer/coralie/grouped.csv':df=df[df.target_name.isin(pd.read_csv(p.parent/'stellar.csv').host)];assert len(df)==5
  if key=='outer/spirou/guard.csv':df=df[df.target_name.isin(pd.read_csv(p.parent/'stars.csv').star)];assert len(df)==7
  if key=='k2/design/compacts/footprints/members.csv':
   df=df[df.group_clear=='True'];assert len(df)==81
  if group=='adjacent':
   p_arrays.append(df[['KIC','ra','dec']])
   # Exact identity is verified separately against the original assignments.
   # Other selected targets are checked separately at all epochs below.
   df=df[~df.KIC.isin(host_kics)]
  if group=='kepler' and 'donor'in df:donor_ids.update([e for e in df.donor if e.isdigit()])
  add(name,df,digest(p),group)
 assert ref['PROJECT/k2/tmp/spectators/nominees.csv']['sha256']=='303c3018c6477a97792f1d5be1b0c350bb678d4f83e4959bb71e55410c09dea4'
 assert ref['PROJECT/outer/xrayrv/stars.csv']['sha256']=='276b698e081e61af5613d00f70c2564319c9d5af84a37fd6f40adf77fc67a803'
 apath=S/'refs/kepler/ks.csv.gz'
 donors=pd.read_csv(apath,dtype=str,keep_default_na=False,usecols=['kepid','ra','dec']).rename(columns={'kepid':'KIC'})
 donors=donors[donors.KIC.isin(donor_ids)]
 assert set(donors.KIC)==donor_ids
 add('PROJECT/refs/kepler/ks.csv.gz',donors,digest(apath),'kepler')
 parent=pd.concat(p_arrays,ignore_index=True)
 pp=coords(parent);assert len(parent)==len(pp)==18913
 assert host_kics<=set(parent.KIC)
 pmin=near['adjacent']
 assert ref['PROJECT/outer/ropes/stars.csv']['sha256']=='5369b12e633ea3f8800a0cb84d84e5a81721e54f7d69f514bcb3975198d49f13'
 assert ref['PROJECT/k2/tmp/interlock/member.csv']['sha256']=='089d7b37122118f4317a416e9e92c095ddf54cca9dbc10781112da336dba0959'
 assert ref['PROJECT/k2/tmp/fill/ten.csv']['sha256']=='9f6a1608f99dd00f7088492d5f0750812aba573b5679df6ccf6a4614482d4c48'
 assert ref['PROJECT/k2/design/faint19/sample.csv']['sha256']=='3c6a6508f0a52bdcf8baec7c669dede46adec6a6f431244a710c53af35f9d9ca'
 assert ref['PROJECT/outer/gaiaultra/directions.csv.gz']['sha256']=='0032a884487f8f77189ee8144beb42c31deaba976e8e85215c0009360259ded9'
 path=OLD/'data/index/coordinates.parquet'
 l=pd.read_parquet(path,columns=['tic','ra','dec']);l=l[l.tic.isin(prior)].drop_duplicates()
 add('OLD/data/index/coordinates.parquet',l,digest(path),'tess')
 extra=pd.DataFrame(dict(ra=[350.40604,130.026779,199.67312,43.2537,133.0417283,132.8199581,132.8434793],dec=[17.29039,19.092878,-10.3674,16.85,11.9246778,11.9442886,12.0048191]))
 add('manual',extra,hashlib.sha256(extra.to_csv(index=False).encode()).hexdigest(),'other')
 assert ref['PROJECT/k2/tmp/serendip/guards64.csv']['sha256']=='3ea8f5cdc841b6f2033928270fde8b31b73c9a2ce00170cc905388bd7520b19a'
 assert ref['PROJECT/k2/tmp/triplet/guard.csv']['sha256']=='9a9c1d8b19e43abbdfa1b161a6906a2d34b60cef8dcc2ebc6f49253a9ff4fd92'
 assert ref['PROJECT/k2/tmp/knear/directions.csv']['sha256']=='47a17157c3c1abe00accad0ee226e0f45c38b30c9bdb3d1f7c356541bf837c83'
 assert ref['PROJECT/k2/tmp/left/directions.csv']['sha256']=='c1ce529d05a9db88e730eb61f6aa1b252e4823ebc044cb944cb0a39b0ff69fdf'
 assert ref['PROJECT/k2/tmp/deep/directions.csv']['sha256']=='2d9ed5be9a9b3e870da6ddb27bdf7fb19674c6a5d59b7189a4cc8147adfe1208'
 out=[]
 peer=np.full(n,np.inf)
 points=np.stack([xyz(x,0.)]+[xyz(u,y)for y in [-17.5,-16.,-8.5,-5.,0.,11.]])
 for a in points:
  for b in points:
   d,j=cKDTree(b).query(a,k=1+max(Counter(owner).values()))
   d[np.asarray(owner)[j]==np.asarray(owner)[:,None]]=np.inf
   peer=np.minimum(peer,2*np.arcsin(d.min(axis=1)/2.)*206264.80625)
 assert ref['PROJECT/k2/design/unused19/sample.csv']['sha256']=='80850e55717f299a398322ace79d752e9213f078d802b215194c25a825cb1215'
 assert ref['PROJECT/k2/design/extended19/sample.csv']['sha256']=='7c9f5e65d3ac8cfa4672c025af84502e1c614884861392adb308edb3bafe4e5d'
 assert ref['PROJECT/k2/design/block19/sample.csv']['sha256']=='e2785f9c7e9481443b2ef2807595e47be538b8294fe5d7ee2b3cbc669c32754f'
 for i,a in enumerate(kic):
  d={k:round(float(near[k][i]),5)for k in keys}
  out.append(dict(KIC=a,host=owner[i],gaia=ids[i],science=int(i<initial),**d,tess_flag=int(d['tess']<=315.),peer=round(peer[i],4),next_kepler=round(pmin[i],4),conflict=int(any(d[k]<=limits[k]for k in ['kepler','timing','other','adjacent'])or peer[i]<=125. or pmin[i]<=125.)))
 with (D/'neighbor_shield.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out[initial:])
 with (D/'shield.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out[:initial])
 (D/'shield.json').write_text(json.dumps(dict(inputs=ref,thresholds=limits,overlaps=dict(zip(kic[:initial],seen[:initial])),others=dict(zip(ids[initial:],seen[initial:]))),indent=1)+'\n')
 print('sets',len(ref),'KIC',len(kic),'minima',{k:np.min(near[k])for k in keys},'min pair',peer.min())
 print('conflicts',[a['KIC']for a in out[:initial]if a['conflict']],'TESS',sum(a['tess_flag']for a in out[:initial]));print('neighbor conflicts',sorted({v['host']for v in out[initial:]if v['conflict']}))
 assert ref['PROJECT/k2/tmp/twovisit/member.csv']['sha256']=='bfd2e018cdc51285e75742790e31be997e0e5979b415f02061c343a72e27481d'
 if any(a['conflict']for a in out):print('detailed conflicts',[(a['KIC'],[t for t in seen[i]if t['guard']!='tess'])for i,a in enumerate(out)if a['conflict']][:10])
if __name__=='__main__':guard()
