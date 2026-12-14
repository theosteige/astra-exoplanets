"""Verify each header boundary and tabulate pair geometry across observed rolls.

HTTP receipts are a separate immutable input. This module performs no archive requests.
"""
from freeze_headers import *
import math
import header_reader as hr
def rect(v):
 p,t,m=[r['keywords']for r in v['headers']]
 assert all(z['KEPLERID']==int(v['row']['KIC'])for z in [p,t,m])
 x=m['CRVAL1P'];y=m['CRVAL2P'];w=m['NAXIS1'];h=m['NAXIS2']
 assert 0<=x<x+w<=1190 and 0<=y<y+h<=1120 and 0<=p['SEASON']<4
 assert p['QUARTER']==int(v['row']['q']) and (p['QUARTER']+2)%4==p['SEASON']
 # Pixel centers are integer detector coordinates. The continuous footprint runs from x-.5 to x+w-.5.
 return dict(channel=p['CHANNEL'],module=p['MODULE'],output=p['OUTPUT'],season=p['SEASON'],col=x,row=y,width=w,height=h,cx=x+.5*(w-1),cy=y+.5*(h-1))
def sky(a,b,year):
 def pos(v):
  dec=float(v['dec']);mult=(year-float(v['ref_epoch']))/1000.
  return float(v['ra'])+mult*float(v['pmra']or 0.)/3600./math.cos(math.radians(dec)),dec+mult*float(v['pmdec']or 0.)/3600.
 ax,ay=pos(a);bx,by=pos(b)
 return (bx-ax)*3600*math.cos(math.radians((ay+by)*.5)),(by-ay)*3600
def wings(d,delta):
 # Coughlin et al. AJ 147:119 equations 9-10. Positive delta is a brighter contaminating neighbor.
 ratio=.5*(math.exp(-(d/6.73)**2)+.406**2/(d*d+.406**2))*10**(.4*delta)
 return 1.e6*ratio/(1.+ratio),1.e6*10.*ratio/(1.+10.*ratio)
def audit(root=D,unpacked=False):
 h=verify(root);rel=load(root/'mask_release.json')
 assert rel['sha256']==h and rel['kind']=='headers_only'and re.fullmatch('[a-f0-9]{40}',rel['commit'])
 assert load(root/'mask_lock.json')['utc']<rel['verified_utc']
 requests=rows(root/'headers.csv');files={};opened=[];info={}
 packed=(root/'ranges.zip').is_file()and not unpacked
 arc=zipfile.ZipFile(root/'ranges.zip')if packed else None
 for r in requests:
  k,q=r['KIC'],int(r['q']);name=f'{k}_{q:02d}.json'
  data=arc.read(name)if packed else (root/'ranges'/name).read_bytes()
  v=json.loads(data)
  assert v['row']==r and v['end']>=v['utc']>rel['verified_utc']
  assert name not in files and (k,q)not in info
  hr.verify(r,v['headers'],v['blocks']);files[name]=sha(data);opened.append(v)
  info[k,q]=rect(v)
 if arc:
  assert set(arc.namelist())==set(files)
  arc.close()
 assert len(opened)==len(files)==29
 nblocks=sum(len(v['blocks'])for v in opened)
 skipped=sum(x['padded_data_stop']-x['stop']for v in opened for x in v['headers'])
 assert nblocks*2880+skipped==sum(int(v['row']['bytes'])for v in opened)
 summary=dict(objects=len(files),new=21,peers=8,blocks=nblocks,header_bytes=nblocks*2880,excluded_data_bytes=skipped,attempts=dict(Counter(str(v['attempt'])for v in opened)),first=min(v['utc']for v in opened),last=max(v['end']for v in opened),payload_read=0)
 return info,dict(summary=summary,files=files)
def physical(root=D):
 info,z=audit(root);f=load(root/'cones.json');meta=keyed(root/'metadata.csv');tally=[];distances=[]
 for (k,q),a in info.items():
  if k not in HOSTS:continue
  j=HOSTS[k]
  base=dict(KIC=k,q=q,peer=j,**a)
  if not j:
   tally.append(base);continue
  b=info[j,q];assert a['season']==b['season']
  same=a['channel']==b['channel'];module=a['module']==b['module']
  assert same==(module and a['output']==b['output'])
  dx=b['cx']-a['cx'];dy=b['cy']-a['cy']
  xgap=max(0.,abs(dx)-.5*(a['width']+b['width']));ygap=max(0.,abs(dy)-.5*(a['height']+b['height']))
  edge=math.hypot(xgap,ygap);year=2009.38+.244*(q-1)
  d=math.hypot(*sky(f[k][0],f[j][0],year))
  nom,stress=wings(d,float(meta[k]['G'])-float(meta[j]['G']))
  cross=module and not same and max(xgap,ygap)<=10.
  tally.append(dict(**base,peer_x=b['cx'],peer_y=b['cy'],peer_width=b['width'],peer_height=b['height'],same=int(same),cross=int(cross),dx=dx,dy=dy,edge=edge,col_gap=xgap,row_gap=ygap,angular=d,wing=nom,stress=stress))
  if same:distances.append(edge)
 assert len(tally)==21 and len({v['KIC']for v in tally})==6
 z['summary'].update(mapped=len(distances),minimum=min(distances)if distances else None,cross=sum(v.get('cross',0)for v in tally),column=sum(v.get('col_gap',999.)<=10. for v in tally))
 columns=list(dict.fromkeys(key for v in tally for key in v))
 return [{k:v.get(k,'')for k in columns}for v in tally],z
def check(root=D):
 tally,z=physical(root)
 assert load(root/'detector.json')==z
 assert rows(root/'geometry.csv')==[{k:str(v)for k,v in r.items()}for r in tally]
 return z
if __name__=='__main__':
 if sys.argv[1:]==['record']:
  a,b=physical()
  with zipfile.ZipFile(D/'ranges.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as ar:
   for n in sorted(b['files']):ar.writestr(n,(D/'ranges'/n).read_bytes())
  save(D/'detector.json',b);table(D/'geometry.csv',a)
  for row in a:
   if row['peer']:print(row['KIC'],row['q'],round(row['edge'],3),row['col_gap'],row['cross'])
 print(check()['summary'])
