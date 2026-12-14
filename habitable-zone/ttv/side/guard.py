"""Position checks for contributors and each potential host, using no individual exposures."""
from stage import *
import numpy as np
from scipy.spatial import cKDTree
EPOCHS=[2000.,2009.4,2011.4,2013.4,2017.5,2026.95]
LIMIT={'kepler':120.,'frontier':120.,'timing':190.,'tess':315.,'tess_only':315.,'other':315.,'bonus':150.}
def xyz(ra,dec):
 a,b=np.radians(ra),np.radians(dec)
 return np.column_stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
def angular(d):return 2*np.arcsin(np.minimum(1.,d*.5))*206264.806247
def catalog(name):
 p=D.parent/name
 if p.suffix=='.json':
  for v in load(p):yield v
 else:
  with (gzip.open(p,'rt') if p.suffix=='.gz'else p.open())as f:
   yield from csv.DictReader(f)
def xydata(name):
 keys=('ra16','dec16')if name.endswith('stars.csv.gz')and 'hybrid'in name or name=='../survey/stars.csv'else ('ra_deg','dec_deg')if 'rv_south'in name else ('ra','dec')
 data=[];ids=set()
 for row in catalog(name):
  for key in ['kic','KIC','source_id','Gaia','gaia','GaiaDR3','dr4']:
   if row.get(key):ids.add(row[key])
  if not all(row.get(v)for v in keys):continue
  try:ra,dec=(float(row[v])for v in keys)
  except ValueError:continue
  if not math.isfinite(ra+dec):continue
  motion=[]
  for key in ['pmra','pmdec']:
   try:u=float(row.get(key,''))
   except ValueError:u=0.
   motion.append(u if math.isfinite(u)else 0.)
  data.append((ra,dec,*motion))
 return np.asarray(data),ids
def supplemental():
 h={str(v)for v in [4472818,5514383,7517261,7747457,7908367]}
 br=list(catalog('bonus/roster.csv'));org={r['donor']for r in br if r['donor']!='-1'}
 k=D.parent.parent/'refs/kepler/ks.csv.gz';needed=org|h
 with gzip.open(k,'rt')as f:
  kp={r['kepid']:r for r in csv.DictReader(f)if r['kepid']in needed}
 assert set(kp)==needed
 rows=[[float(kp[k]['ra']),float(kp[k]['dec']),0.,0.]for k in sorted(needed)]
 # Four prior manually guarded directions are far outside the Kepler field.
 other=[[350.40604,17.29039,0,0],[130.026779,19.092878,0,0],[199.67312,-10.36740,0,0],[43.2537,16.85,0,0]]
 return np.array(rows),np.array(other),needed
def run():
 scenes=load(D/'scenes.json');n=len(scenes)
 # Precompute positions for both locations in every scene through six epochs.
 q={}
 for epoch in EPOCHS:
  coord=[point(s[v],epoch)for s in scenes for v in ['x','d']]
  q[epoch]=xyz(*zip(*coord))
 data=load(B/'guards.json');names={p:v['tag']for p,v in data.items()}
 names.update({'bonus/roster.csv':'bonus','../ffi/frontier_proposal.csv':'tess_only','../survey/stars.csv':'tess'})
 extra,other,xtra=supplemental();records={};summary={};known=set(xtra);bounds=np.zeros((len(names)+2,n))+1e9
 for j,(name,tag) in enumerate([*names.items(),('manual_KIC','bonus'),('manual_extra','other')]):
  if name.startswith('manual'):
   x=extra if name=='manual_KIC'else other;h=sha(x.tobytes())
  else:
   x,ids=xydata(name);known.update(ids);h=digest(D.parent/name)
   if name in data:assert h==data[name]['sha256']
  assert len(x)>0 and np.isfinite(x).all()
  ra,dec,pa,pd=x.T
  result=[]
  for epoch in EPOCHS:
   dt=(epoch-2016.)/3.6e6
   tri=cKDTree(xyz(ra+pa*dt/np.cos(np.radians(dec)),dec+pd*dt))
   result.append(angular(tri.query(q[epoch])[0]).reshape(n,2))
  rr=np.minimum.reduce(result);limit=LIMIT[tag];margin=5. # covers modest epoch offsets in lists with no recorded proper motion
  bounds[j]=rr.min(axis=1)-limit-margin
  records[name]=dict(tag=tag,rows=len(x),sha256=h,limit=limit,margin=margin,separation=rr.round(4).tolist())
 gaps=np.ones((n,n))*1e9
 for epoch in EPOCHS:
  z=q[epoch].reshape(n,2,3)
  cur=np.minimum.reduce([angular(np.linalg.norm(z[:,i,None,:]-z[None,:,j,:],axis=2))for i in [0,1]for j in [0,1]])
  gaps=np.minimum(gaps,cur)
 np.fill_diagonal(gaps,1e9)
 for i,s in enumerate(scenes):
  k=s['KIC'];j=int(np.argmin(bounds[:,i]));g=int(np.argmin(gaps[i]));over=sorted(set([s[t]for t in ['KIC','donor','source_id','dr4','donor4']])&known)
  summary[k]=dict(row=i,min_margin=round(float(bounds[j,i]),3),constraint=list(records.keys())[j],mutual=round(float(gaps[i,g]),3),nearest_kic=scenes[g]['KIC'],reused=over,ok=bool(not over and bounds[j,i]>0 and gaps[i,g]>150.))
  if not summary[k]['ok']:print('blocked',k,summary[k])
 result=dict(rows=summary,epochs=EPOCHS,guards=records,minimum_pair_arcsec=float(np.min(gaps)))
 p=D/'guards.json'
 if p.exists():assert load(p)==result
 else:save(p,result)
 print('Independent guards',len(records),'min pair',result['minimum_pair_arcsec'],'clear',sum(v['ok']for v in summary.values()))
if __name__=='__main__':run()
