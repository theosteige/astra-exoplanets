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
def boundary(root=D,partial=False):
 h=verify(root);u=load(root/'mask_release.json')
 assert h==u['sha256']and u['kind']=='headers_only' and re.fullmatch('[0-9a-f]{40}',u['commit'])
 assert load(root/'mask_lock.json')['utc']<u['verified_utc']
 expected=rows(root/'headers.csv');requests=[json.loads(x)for x in (root/'requests.jsonl').read_text().splitlines()]
 keys={w['key']for w in expected};delta=min((b['monotonic_ns']-a['monotonic_ns'])*1.e-9 for a,b in zip(requests[:-1],requests[1:]))
 assert delta>=1.10 and all(w['key']in keys and w['utc']>u['verified_utc'] for w in requests)
 pairs={};src={};redundant=0
 zipped=zipfile.ZipFile(root/'ranges.zip') if(root/'ranges.zip').is_file()else None
 for r in expected:
  k,q=r['KIC'],int(r['q']);name=f'{k}_{q:02d}.json'
  if partial and not zipped and not(root/'ranges'/name).is_file():break
  b=zipped.read(name)if zipped else(root/'ranges'/name).read_bytes()
  src[name]=sha(b);v=json.loads(b);assert v['row']==r and v['end']>=v['utc']>u['verified_utc']
  hr.verify(r,v['headers'],v['blocks'])
  logs=[w for w in requests if w['key']==r['key']and w['status']==206]
  trace=['bytes=%d-%d'%(w['start'],w['end'])for w in v['blocks']]
  prefix=[w for w in logs if w['utc']<v['utc']]
  logs=logs[len(prefix):]
  if prefix:
   stopped=json.loads((root/'stops.json').read_text())['prefixes']
   h=next(v for v in stopped if v['key']==r['key'])
   assert prefix==h['rows']
   for block in h['segments']:
    assert [v['bounds']for v in block]==trace[:len(block)]
   assert sum(h['segments'],[])==prefix
   redundant+=len(prefix)
  assert [w['bounds']for w in logs]==trace and logs[0]['utc']>=v['utc']and logs[-1]['utc']<=v['end']
  assert(k,q)not in pairs;pairs[k,q]=rect(v)
 if zipped:
  assert set(src)==set(zipped.namelist());zipped.close()
 if not partial:assert len(src)==68 and redundant==(sum(len(v['rows'])for v in load(root/'stops.json')['prefixes'])if (root/'stops.json').exists()else 0) and len(requests)==sum(1 for _ in requests if _['status']==206)
 return pairs,dict(inputs=src,first=requests[0]['utc'],last=requests[-1]['utc'],requests=len(requests),repeated_blocks=redundant,bytes=len(requests)*2880,min_interval=delta,verified_header_objects=len(pairs))
def compare(root=D,partial=False):
 import numpy as np
 from placement import project
 pairs,bound=boundary(root,partial)
 fields0={r['KIC']:r for r in fields(root)}
 sr=load(root/'cones3.json')
 cat={k:next(x for x in sr[r['host']]if x['source_id']==r['GaiaDR3'])for k,r in fields0.items()}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  morph=np.loadtxt(io.BytesIO(z.read('static/corners.txt')),skiprows=4)
 placements=rows(root/'placement.csv')
 out=[]
 for (j,q),b in pairs.items():
  k=fields0[j]['host']
  if k==j:continue
  a=pairs[k,q];year=2009.39+.244*(q-1)
  orientation=(q-1)%4
  A,xy=project(morph,cat[k],orientation)
  tab=next(r for r in placements if r['KIC']==k and int(r['orientation'])==orientation)
  assert max(abs(float(tab[i])-xy[i])for i in ('col','row','plate_error'))<1.e-7
  same=a['channel']==b['channel']
  correct=all(x['module']==xy['module']and x['output']==xy['output']for x in (a,b))
  dx=b['cx']-a['cx'];dy=b['cy']-a['cy']
  col_gap=max(0.,abs(dx)-.5*(a['width']+b['width']))
  row_gap=max(0.,abs(dy)-.5*(a['height']+b['height']))
  edge=math.hypot(col_gap,row_gap)
  cross=(not same and a['module']==b['module']and max(col_gap,row_gap)<=10.)
  d0=sky(cat[k],cat[j],year);d=math.hypot(*d0);cx,cy=np.array(d0)@A
  xerr=abs(dx-cx);yerr=abs(dy-cy)
  mismatch=math.hypot(xerr,yerr);plate_err=math.hypot(a['cx']-xy['col'],a['cy']-xy['row'])
  brightness=float(fields0[k]['G']);faint=float(fields0[j]['G'])
  nom,stress=wings(d,brightness-faint)
  risk=[];bright=[]
  for star in sr[k][1:]:
   G=float(star['phot_g_mean_mag'])
   if G>=12.:continue
   x,y=sky(cat[k],star,year);c,r=np.array([x,y])@A
   if abs(c)<=4.+.5*a['width']:bright.append(star['source_id'])
   if abs(c)<=4.+.5*a['width']and abs(r)<=max(15.,10.**(.4*(12.-G))+4.)+.5*a['height']:risk.append(star['source_id'])
  failures=[]
  if not same or not correct:failures.append('detector')
  if mismatch>3. or plate_err>xy['plate_error']+3.:failures.append('astrometry')
  if edge<8.:failures.append('rectangle')
  if col_gap<=10. or abs(cx)<=10.+(a['width']+b['width'])*.5:failures.append('column')
  if risk:failures.append('saturation')
  if cross:failures.append('cross')
  out.append(dict(KIC=k,peer=j,q=q,season=a['season'],channel=a['channel'],module=a['module'],output=a['output'],orientation=orientation,same=int(same),verified_detector=int(correct),x=a['cx'],y=a['cy'],w=a['width'],h=a['height'],peer_x=b['cx'],peer_y=b['cy'],peer_w=b['width'],peer_h=b['height'],dx=dx,dy=dy,gap=edge,column=col_gap,row=row_gap,cross=int(cross),gaia_sep=d,expected_dx=cx,expected_dy=cy,error=mismatch,corner_error=plate_err,wing_ppm=nom,wing_stress_ppm=stress,bright=' '.join(bright),bleed=' '.join(risk),veto=' '.join(failures)))
 return out,bound
def summary(root=D,partial=False):
 a,b=compare(root,partial);request=rows(root/'headers.csv');info=keyed(root/'screen.csv');z=[]
 for k in WAVE:
  r=info[k];allreq=[t for t in request if t['pair']==k and t['role']=='peer_geometry'];records=[u for u in a if u['KIC']==k]
  v={u['q']for u in records if u['veto']};covered=len(records)==len(allreq)
  available=lambda label:' '.join(str(q)for q in sorted(qs(r[label])-v))if covered else ''
  z.append(dict(KIC=k,planned=len(allreq),received=len(records),drop=' '.join(map(str,sorted(v))),D=available('train'),H=available('test'),reasons=' '.join(sorted({x for u in records for x in u['veto'].split()})),minedge=min((u['gap']for u in records),default=''),error=max((u['error']for u in records),default='')))
 if not partial:assert len(a)==34
 return a,b,z
if __name__=='__main__':
 assert sys.argv[1:]in [['record'],['check'],['partial']]
 a,b,z=summary(partial=sys.argv[1]=='partial')
 print(len(a),b['requests'],b['min_interval'])
 for row in z:print(*row.values())
 if sys.argv[1]=='record':
  with zipfile.ZipFile(D/'ranges.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as arc:
   for n in sorted(b['inputs']):arc.writestr(n,(D/'ranges'/n).read_bytes())
  save(D/'detector.json',b);table(D/'comparison.csv',a);table(D/'surviving.csv',z)
 if sys.argv[1]!='partial':
  assert rows(D/'comparison.csv')==[{k:str(v)for k,v in r.items()} for r in a]
  assert rows(D/'surviving.csv')==[{k:str(v)for k,v in r.items()} for r in z]
  assert load(D/'detector.json')==b
