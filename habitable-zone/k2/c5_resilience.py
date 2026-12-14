"""Signed C5+C18 discovery robustness. C16 remains sealed for every science target."""
from joint import *
from scan_pdc import measure
import pdc
from everest_prefix import cases,prefix,url,fetch
from depth_stress import save
from astropy.io import fits
from scipy.ndimage import maximum_filter1d

DEST=Path('findings/c5_resilience')
E=211924657
CONTROLS=(212154564,212072539)
def selection():
 a=[dict(epic=q['epic'],sign=q['sign'],kind='signed',name='',trial=q['trial'])for q in cases()]
 for x in csv.DictReader(open('findings/positive.csv')):
  e=int(x['epic'])
  if e not in CONTROLS:continue
  assert x['found']=='True'
  v={k:float(x[k])for k in ('first','last','period','duration','sign','rp','flux')}
  a.append(dict(epic=e,sign=1,kind='known',name=x['name'],trial=v))
 k=DEST/'known_host.json'
 if not k.exists():
  row=next(row for row in csv.DictReader(open('tmp/pdc/joint.csv'))if int(row['epic'])==E and int(row['sign'])>0 and int(row['agree'])==3)
  h=dict(epic=E,sign=1,kind='known-host',name='K2-146 residual',trial=json.load(open('tmp/pdc/trials/'+row['file']))['trial'])
  write(k,(json.dumps(h,indent=2)+'\n').encode())
 a.append(json.loads(k.read_bytes()))
 return a

def everest(e,c):
 if e not in (*CONTROLS,E):return fetch(e,c)
 assert sample()[e].train==(5,18)and c in sample()[e].train
 f=A/f'everest_prefix/{e}_c{c}.fits.gz';u=url(e,c)
 if f.exists():return gzip.decompress(f.read_bytes()),u
 existing=A/f'checks/{e}/ever_{c}.fits'
 if existing.exists():b=prefix(existing.open('rb').read(700000))
 else:
  with session().get(u,stream=True,headers={'Range':'bytes=0-699999'},timeout=(8,50))as req:
   req.raise_for_status()
   if req.status_code==206:assert req.headers['Content-Range'].startswith('bytes 0-')
   b=prefix(req.raw.read(700000))
 write(f,gzip.compress(b,mtime=0));return b,u

def data(e):
 r=sample()[e];assert r.train==(5,18)
 meta=[];f={'K2SFF':[],'PDC':[],'FCOR':[]}
 for c,t,y,m in raw(r):
  f['K2SFF'].append((c,t,y))
  meta.append(dict(epic=e,camp=c,source='K2SFF',sha256=m['sha256'],url=m['url']))
 for c,t,y,m in pdc.products(r):
  f['PDC'].append((c,t,y))
  meta.append(dict(epic=e,camp=c,source='PDC',sha256=m['sha256'],url=m['url']))
 reset={}
 for c in r.train:
  d,q=pdc.load(e,c)
  reset[c]=d['TIME'][np.isfinite(d['TIME'])&((d['SAP_QUALITY']&1572864)!=0)]
  b,u=everest(e,c);meta.append(dict(epic=e,camp=c,source='FCOR',sha256=sha(b),url=u))
  with fits.open(io.BytesIO(b),memmap=False)as h:
   assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
   d=h[1].data;t=d['TIME'].astype(float);y=d['FCOR'].astype(float);u=d['QUALITY'].astype(int)
   k=np.isfinite(t)&np.isfinite(y)&(y>0)&((u&1130799)==0)
   f['FCOR'].append((c,t[k],(y[k]/np.median(y[k])-1.)*1.e6))
 return f,meta,reset

def reduce(star,x,reset,guard=0,usemask=False):
 a=[]
 for c,t,y in x:
  sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*.70710678)
  if usemask:t,y=masked(star,t,y)
  if guard:
   flag=reset[c]
   j=np.searchsorted(flag,t)
   if len(flag):
    g=np.minimum(abs(t-flag[np.maximum(j-1,0)]),abs(t-flag[np.minimum(j,len(flag)-1)]))>(guard+.2)*CAD
    t,y=t[g],y[g]
  a.append((c,t,y,sig))
 return a

def run():
 summary=[];entries=[];detail=[];sources=[];seen=set()
 for a in selection():
  e,v=a['epic'],a['trial'];r=sample()[e]
  if a['kind']!='known':assert r.test==(16,)
  ds,meta,reset=data(e)
  if e not in seen:sources.extend(meta);seen.add(e)
  key=dict(epic=e,sign=a['sign'],kind=a['kind'],name=a['name'],p=v['period'])
  group=[]
  for src,curves in ds.items():
   for guard in [0,1]:
    for usemask in ([False,True]if e==E else [False]):
     z=reduce(r,curves,reset,guard,usemask)
     for deg,bound in [(1,2.85),(2,2.85),(1,5.),(2,5.)]:
      q,ev=measure(z,v,deg,bound)
      out=dict(**key,source=src,guard=guard,masked=usemask,degree=deg,bound=bound)
      if not q:q=dict(n=len(ev),z=0.,depth=0.,drop=0.,chi=999.,rms=999.,worst=-99.,maxz=0.,maxshare=1.,sign_ok=0,cov=0.)
      entries.append(dict(**out,**q))
      if deg==2 and bound==2.85:detail.extend(dict(**out,**b) for b in ev)
      if not usemask:group.append(entries[-1])
  def medx(val,src,guard):
   return np.median([s[val]for s in group if s['source']==src and s['guard']==guard])
  sums={f'{s}_{g}':medx('z',s,g)for s in ds for g in [0,1]}
  floor=min(sums.values());aux={x:np.median([q[x]for q in group])for x in ['z','drop','worst','depth','chi','cov']}
  u=next(q for q in group if q['source']=='PDC' and q['guard']==0 and q['degree']==2 and q['bound']==2.85)
  summary.append(dict(**key,**sums,floor=floor,nominal=u['z'],**aux))
  print(e,key['sign'],key['name'],np.round([*sums.values(),floor,*aux.values()],2),flush=True)
 for n,t in [('tests',entries),('events',detail),('sources',sources),('summary',summary)]:save(DEST/(n+'.csv'),t)
if __name__=='__main__':run()
