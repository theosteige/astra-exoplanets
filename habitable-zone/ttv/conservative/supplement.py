"""Post-roster guards. All fields and donors are compared before registration, including the original rejects."""
from identity import *
from itertools import product
def check():
 assert __debug__
 base=D.parent.parent;neb=D.parent/'innerguard'
 checks=[('K2','k2/tmp/spectators/nominees.csv','303c3018c6477a97792f1d5be1b0c350bb678d4f83e4959bb71e55410c09dea4'),('RV','outer/ropes/stars.csv','5369b12e633ea3f8800a0cb84d84e5a81721e54f7d69f514bcb3975198d49f13')]
 members=[dict(r,source=s)for di,s in [(D,'far'),(neb,'geometry')]for r in read(di/'field_guard.csv')]
 covered={r['GaiaDR3']for r in members};stars={v['TIC']for folder in [D,neb]for v in read(folder/'identity.csv')}
 owners=[v for v in read(neb/'field.csv')if v['KIC']and float(v['sep_min'])<=125. and v['KIC']!=v['host']]
 members.extend(dict(v,source='structural')for v in owners);covered.update(v['GaiaDR3']for v in owners)
 def nodes(x,y,a,b,epoch):
  ra=math.radians(float(x));de=math.radians(float(y));s=math.pi/(180.*3.6e6)
  return [(ra+s*float(a or 0.)*(t-epoch)/math.cos(de),de+s*float(b or 0.)*(t-epoch))for t in [2000.,2009.3,2010.,2011.,2012.,2013.6,2016.,2020.,2027.]]
 def dist(a,b):
  return math.degrees(math.acos(max(-1.,min(1.,math.sin(a[1])*math.sin(b[1])+math.cos(a[1])*math.cos(b[1])*math.cos(a[0]-b[0])))))*3600.
 original={f"{r['host']}.{r['GaiaDR3']}":nodes(r['ra16'],r['dec16'],r['pmra'],r['pmdec'],2016.)for r in members}
 result={}
 for name,path,h in checks:
  assert digest((base/path).read_bytes())==h
  peers=read(base/path);num=9 if name=='K2'else 2;assert len(peers)==num
  mins=[]
  for q in peers:
   dr=q.get('Gaia',q.get('source_id',''));tic=q.get('tid',q.get('tic',''))
   assert dr not in covered and not set(tic.split())&stars
   x=nodes(q['ra'],q['dec'],q['pmra'],q['pmdec'],2000.)if name=='K2'else nodes(q['ra16'],q['dec16'],q['pmra'],q['pmdec'],2016.)
   near=min((min(dist(u,v)for u,v in product(pts,x)),j)for j,pts in original.items())
   assert near[0]>400.
   mins.append(dict(Gaia=dr,tic=tic,minimum_arcsec=near[0],at=near[1]))
  result[path]=dict(n=num,sha256=h,comparisons=mins)
 print(len(members),'field rows',len(original),'unique projected sources',[(k,min(v['minimum_arcsec']for v in z['comparisons']))for k,z in result.items()])
 save(D/'supplement.json',dict(method='Nine epochs from 2000 to 2027, all 81 cross-epoch pairs per source, Gaia and TIC identity held separately. Missing motion set to zero.',covered=len(original),groups=result))
if __name__=='__main__':check()
