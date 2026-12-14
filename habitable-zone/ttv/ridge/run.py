"""Double-signed matched-filter search on the registered early TGLC exposures."""
from calibrate import *
import argparse
def compact(data):return json.dumps(data,allow_nan=False,separators=(',',':'),default=lambda v:v.item()).encode()
def savegz(path,a):
 b=compact(a)
 if path.exists():
  assert b==gzip.decompress(path.read_bytes()),path.name
 else:atomic(path,gzip.compress(b,compresslevel=5,mtime=0))
def loadgz(path):return json.loads(gzip.decompress(path.read_bytes()))
def refine(st,base,cs,peaks):
 o=obj(st);arrays=s.packed(s.data_for(cs));fits=[];compare={}
 for sg in (1,-1):
  chosen=[(j,v)for j,v in enumerate(peaks)if v['sign']==sg and v['rp']<=3.15 and v['rank']>=4.78 and v['drop']>=2.7][:9]
  other=max([v['rank']for v in peaks if v['sign']!=sg]or[0.])
  for ix,v in chosen:
   result=s.summary(o,cs,v,arrays,nphase=256,aliases=15)
   if not result or result['n']<2:continue
   result.update(index=ix,opposite=other)
   if result['adjusted']>5.15 and result['rp']<=2.95 and result['n']>=3:
    for m,kind,cl in [('ap','ap',True),('psf','psf',True),('raw','combo',False)]:
     if m not in compare:compare[m]=s.data_for(curves(st,base,kind=kind,clean=cl))
     result[m]=s.corroborate(result,compare[m])
   fits.append(result)
 return fits
def calculate(st,base,grid):
 g=st['source_id'];meta=validate(st,base)
 cs=curves(st,base);q=obj(st)
 record=dict(rank=int(st['rank']),source_id=g,tic=st['tic'],receipt=digest(base/(g+'.json')),measurement=meta['npz'],metrics=s.stats(cs),grid=grid)
 if len(cs)<2:return dict(**record,insufficient=True,peaks=[],fits=[])
 peaks=s.scored(q,cs,grid=grid)
 fits=refine(st,base,cs,peaks)
 return dict(**record,insufficient=False,peaks=peaks,fits=fits)
def main():
 a=argparse.ArgumentParser();a.add_argument('--base',type=Path,default=D/'discovery');a.add_argument('--out',type=Path,default=D/'searches')
 a.add_argument('--start',type=int,default=1);a.add_argument('--end',type=int,default=200);a.add_argument('--compare',action='store_true');a.add_argument('--pair',action='store_true')
 q=a.parse_args();assert __debug__ and 1<=q.start<=q.end<=200
 auth,stars,rows=permitted();assert auth['remote']=='e34eae535720efb00f794d37eabb585165846d4a'
 q.out.mkdir(exist_ok=True,parents=True)
 t0=time.monotonic()
 for st in stars[q.start-1:q.end]:
  g=st['source_id'];dest=q.out/(g+'.json.gz')
  if dest.exists()and not q.compare:
   a=loadgz(dest);assert a['grid']==(not q.pair)and a['measurement']==validate(st,q.base)['npz'];continue
  if not(q.base/(g+'.json')).exists():continue
  if q.compare:assert dest.exists()
  a=calculate(st,q.base,not q.pair);savegz(dest,a)
  def show(sign):
   p=[f for f in a['fits']if f['sign']==sign and f['rp']<=2.5 and f['n']>=3 and f['nsec']>=2 and float(st['p_venus'])<=f['period']<=float(st['p_mars'])]
   if not p:return None
   z=max(p,key=lambda f:f['adjusted'])
   return [round(float(z[k]),4)for k in ('period','rp','adjusted','adjdrop','adjsec')]+[z['n'],z['seed']['method']]
  print(st['rank'],st['tic'],a['metrics']['nvisit'],round(a['metrics']['hour_ppm']or 0),show(1),show(-1),round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':main()
